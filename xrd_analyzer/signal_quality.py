"""Noise-floor estimation, unbiased SNIP background, amorphous-halo detection and crystallinity regime.

Every public result is a small dataclass whose ``to_dict()`` returns only plain Python primitives
(``float`` / ``int`` / ``bool`` / ``str`` / ``list`` / ``dict``) so analysis reports stay
``json.dumps``-able without ``default=str``.

Design notes
------------
* ``sigma`` is estimated from the 2nd-difference MAD, which is scale-equivariant: multiplying the
  pattern by any constant multiplies sigma by the same constant, so raw counts, ``0-100`` and
  ``0-1`` normalized files give identical SNR decisions.
* Poisson statistics are *fitted*, never assumed: ``sigma_local^2 = D_hat * bg``. ``D_hat`` absorbs
  any constant scaling (``D_hat = 1`` for raw counts, ``1/s`` for counts divided by ``s``). The model
  is adopted only when it describes the local MAD consistently.
* SNIP clipping followed by a sigma-clipped rolling-median *debias* removes the ``-2.5 sigma``
  lower-envelope bias that rolling-minimum / clipping baselines leave on noisy patterns.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Any

import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.signal import savgol_filter

from .models import two_theta_to_d_spacing


MAD_TO_SIGMA_2ND_DIFF = 0.67449 * math.sqrt(6.0)
COARSE_STEP_DEG = 0.15
COARSE_MIN_POINTS = 200
NOISELESS_RATIO = 1e-3
SIGMA_CLIP = 2.5
DEBIAS_WINDOW_DEG = 3.0
LOCAL_SIGMA_WINDOW_DEG = 4.0
POISSON_IQR_LIMIT = 0.65
HALO_MIN_SNR = 5.0
HALO_INSTR_W_HALF_DEG = 12.0

REGIME_CRYSTALLINE = "crystalline"
REGIME_LOW = "low_crystallinity"
REGIME_AMORPHOUS = "amorphous"
REGIME_NA = "n/a"


def _f(value: Any, digits: int | None = None) -> float:
    """Plain Python float (never numpy), optional rounding, non-finite -> 0.0."""
    out = float(value)
    if not math.isfinite(out):
        return 0.0
    return round(out, digits) if digits is not None else out


def _arrays(raw_points: list[tuple[float, float]]) -> tuple[np.ndarray, np.ndarray]:
    x = np.asarray([pt[0] for pt in raw_points], dtype=float)
    y = np.asarray([pt[1] for pt in raw_points], dtype=float)
    return x, y


def grid_step(x: np.ndarray) -> float:
    diffs = np.diff(x)
    diffs = diffs[diffs > 0]
    if diffs.size == 0:
        return 0.02
    return float(np.median(diffs))


def is_coarse_grid(step: float, n_points: int) -> bool:
    return bool(step > COARSE_STEP_DEG or n_points < COARSE_MIN_POINTS)


def _odd(value: int) -> int:
    value = max(1, int(value))
    return value if value % 2 == 1 else value + 1


def fwhm_amorph_threshold(
    two_theta: float,
    wavelength: float,
    k_scherrer: float = 0.9,
    l_min_nm: float = 2.0,
) -> float:
    """FWHM (deg 2theta) of a reflection from an ``l_min_nm`` crystallite (Scherrer).

    Broader features correspond to coherent domains of only a few unit cells, i.e. X-ray
    amorphous material. Cu K-alpha: ~4.07 deg at 25 deg, ~4.6 deg at 60 deg.
    """
    cos_theta = math.cos(math.radians(max(1e-6, float(two_theta)) / 2.0))
    if cos_theta <= 1e-9 or l_min_nm <= 0:
        return 180.0
    beta_rad = k_scherrer * (float(wavelength) / 10.0) / (l_min_nm * cos_theta)
    return float(math.degrees(beta_rad))


# ----------------------------------------------------------------------------- dataclasses
@dataclass(slots=True)
class NoiseEstimate:
    sigma_global: float
    sigma_local: list[float] = field(default_factory=list)
    model: str = "mad"  # "noiseless" | "mad" | "scaled_poisson"
    lag: int = 1
    correlated: bool = False
    coarse_grid: bool = False
    is_noiseless: bool = False
    dispersion_d: float | None = None
    step_deg: float = 0.02
    floor: float = 0.0

    def sigma_array(self, n: int) -> np.ndarray:
        if len(self.sigma_local) == n:
            return np.asarray(self.sigma_local, dtype=float)
        return np.full(n, float(self.sigma_global), dtype=float)

    def to_dict(self) -> dict[str, Any]:
        return {
            "sigma_global": _f(self.sigma_global),
            "model": str(self.model),
            "lag": int(self.lag),
            "correlated": bool(self.correlated),
            "coarse_grid": bool(self.coarse_grid),
            "is_noiseless": bool(self.is_noiseless),
            "dispersion_d": None if self.dispersion_d is None else _f(self.dispersion_d),
            "step_deg": _f(self.step_deg, 5),
            "floor": _f(self.floor),
        }


@dataclass(slots=True)
class HaloFeature:
    center_2theta: float
    d_spacing: float
    fwhm_deg: float
    height_snr: float
    area: float
    lo_2theta: float
    hi_2theta: float
    height: float = 0.0
    fit_method: str = "empirical"

    def to_dict(self) -> dict[str, Any]:
        return {
            "center_2theta": _f(self.center_2theta, 3),
            "d_spacing": _f(self.d_spacing, 4),
            "fwhm_deg": _f(self.fwhm_deg, 3),
            "height_snr": _f(self.height_snr, 2),
            "area": _f(self.area, 4),
            "lo_2theta": _f(self.lo_2theta, 3),
            "hi_2theta": _f(self.hi_2theta, 3),
            "height": _f(self.height, 6),
            "fit_method": str(self.fit_method),
        }


@dataclass(slots=True)
class SignalQuality:
    crystallinity_regime: str
    noise_sigma: float = 0.0
    noise_model: str = "n/a"
    max_peak_snr: float = 0.0
    n_bragg: int = 0
    n_candidates_raw: int = 0
    n_rejected_snr: int = 0
    n_rejected_width: int = 0
    n_rejected_halo: int = 0
    rejected_fraction: float = 0.0
    median_fwhm_deg: float | None = None
    ci_apparent: float | None = None
    halo: HaloFeature | None = None
    snr_k: float = 3.0
    bg_w_half_deg: float = 1.25
    coarse_grid: bool = False
    is_noiseless: bool = False
    correlated_noise: bool = False
    dispersion_d: float | None = None
    i_ref: float = 0.0
    noise_sigma_pct_of_ref: float | None = None
    n_suppressed_noise_peaks: int = 0
    reasons: list[str] = field(default_factory=list)

    @property
    def n_rejected(self) -> int:
        return int(self.n_rejected_snr + self.n_rejected_width + self.n_rejected_halo)

    @classmethod
    def not_applicable(cls, snr_k: float = 3.0, bg_w_half_deg: float = 1.25) -> "SignalQuality":
        return cls(crystallinity_regime=REGIME_NA, snr_k=float(snr_k), bg_w_half_deg=float(bg_w_half_deg))

    def to_dict(self) -> dict[str, Any]:
        return {
            "crystallinity_regime": str(self.crystallinity_regime),
            "noise_sigma": _f(self.noise_sigma),
            "noise_model": str(self.noise_model),
            "max_peak_snr": _f(self.max_peak_snr, 2),
            "n_bragg": int(self.n_bragg),
            "n_candidates_raw": int(self.n_candidates_raw),
            "n_rejected": int(self.n_rejected),
            "n_rejected_snr": int(self.n_rejected_snr),
            "n_rejected_width": int(self.n_rejected_width),
            "n_rejected_halo": int(self.n_rejected_halo),
            "rejected_fraction": _f(self.rejected_fraction, 3),
            "median_fwhm_deg": None if self.median_fwhm_deg is None else _f(self.median_fwhm_deg, 4),
            "ci_apparent": None if self.ci_apparent is None else _f(self.ci_apparent, 3),
            "halo": self.halo.to_dict() if self.halo is not None else None,
            "snr_k": _f(self.snr_k, 3),
            "bg_w_half_deg": _f(self.bg_w_half_deg, 3),
            "coarse_grid": bool(self.coarse_grid),
            "is_noiseless": bool(self.is_noiseless),
            "correlated_noise": bool(self.correlated_noise),
            "dispersion_d": None if self.dispersion_d is None else _f(self.dispersion_d),
            "i_ref": _f(self.i_ref),
            "noise_sigma_pct_of_ref": (
                None if self.noise_sigma_pct_of_ref is None else _f(self.noise_sigma_pct_of_ref, 4)
            ),
            "n_suppressed_noise_peaks": int(self.n_suppressed_noise_peaks),
            "reasons": [str(r) for r in self.reasons],
        }


# ----------------------------------------------------------------------------- noise
def _second_diff(y: np.ndarray, lag: int) -> np.ndarray:
    if y.size <= 2 * lag:
        return np.zeros(0, dtype=float)
    return y[: -2 * lag] - 2.0 * y[lag:-lag] + y[2 * lag :]


def _mad_sigma_second_diff(y: np.ndarray, lag: int) -> float:
    d2 = _second_diff(y, lag)
    if d2.size < 3:
        return 0.0
    mad = float(np.median(np.abs(d2 - np.median(d2))))
    return mad / MAD_TO_SIGMA_2ND_DIFF


def _quantization_step(y: np.ndarray) -> float:
    uniq = np.unique(y)
    if uniq.size < 2:
        return 0.0
    diffs = np.diff(uniq)
    diffs = diffs[diffs > 0]
    return float(np.min(diffs)) if diffs.size else 0.0


def _noise_floor(y: np.ndarray) -> float:
    p1, p99 = np.percentile(y, [1.0, 99.0])
    span = float(max(p99 - p1, 0.0))
    quant = _quantization_step(y)
    floor = max(1e-4 * span, quant / math.sqrt(12.0))
    if floor <= 0.0:
        scale = float(np.max(np.abs(y))) if y.size else 0.0
        floor = max(1e-12 * scale, 1e-12)
    return float(floor)


def quick_sigma(y: np.ndarray) -> float:
    """Global lag-1 2nd-difference MAD sigma with the standard floor (used for debias clipping)."""
    y = np.asarray(y, dtype=float)
    if y.size < 5:
        return max(float(np.std(y)) if y.size else 0.0, 1e-12)
    return max(_mad_sigma_second_diff(y, 1), _noise_floor(y))


def _fill_masked(values: np.ndarray, keep: np.ndarray) -> np.ndarray:
    """Linear interpolation across ``~keep`` gaps (constant extrapolation at the edges)."""
    idx = np.arange(values.size)
    if keep.sum() < 2:
        return values.copy()
    return np.interp(idx, idx[keep], values[keep])


def estimate_noise(
    raw_points: list[tuple[float, float]],
    background: list[float] | np.ndarray | None = None,
) -> NoiseEstimate:
    """Robust per-point noise sigma (global + local curve) from the 2nd-difference MAD.

    * lags ``k in (1, 2, 4)`` with ``k * step <= 0.05 deg`` (lag 1 always); the largest allowed lag
      is used when ``sigma_kmax / sigma_1 > 1.3`` (correlated / pre-smoothed exports).
    * floor ``max(1e-4 * (p99 - p1), quantization / sqrt(12))``.
    * rolling local MAD (~4 deg) clipped to ``[0.5, 3] * sigma_global``; replaced by the fitted
      scaled-Poisson curve ``sqrt(D_hat * bg)`` when that model is consistent.
    """
    x, y = _arrays(raw_points)
    n = int(y.size)
    step = grid_step(x) if n >= 2 else 0.02
    coarse = is_coarse_grid(step, n)
    if n < 5:
        sigma = max(float(np.std(y)) if n else 0.0, 1e-12)
        return NoiseEstimate(
            sigma_global=sigma, sigma_local=[float(sigma)] * n, model="mad", coarse_grid=True,
            is_noiseless=False, step_deg=step, floor=sigma,
        )

    floor = _noise_floor(y)
    lags = [k for k in (1, 2, 4) if k == 1 or k * step <= 0.05 + 1e-12]
    sigmas = {k: _mad_sigma_second_diff(y, k) for k in lags}
    lag = 1
    correlated = False
    k_max = max(lags)
    if k_max > 1 and sigmas[1] > 0 and sigmas[k_max] / sigmas[1] > 1.3:
        lag = k_max
        correlated = True
    sigma_global = max(sigmas[lag], floor)
    y_range = max(float(np.max(y) - np.min(y)), 1e-12)
    is_noiseless = bool(sigma_global <= NOISELESS_RATIO * y_range)

    if is_noiseless:
        return NoiseEstimate(
            sigma_global=float(sigma_global), sigma_local=[float(sigma_global)] * n, model="noiseless",
            lag=lag, correlated=correlated, coarse_grid=coarse, is_noiseless=True, step_deg=step,
            floor=floor,
        )

    bg_arr: np.ndarray | None = None
    if background is not None and len(background) == n:
        bg_arr = np.asarray(background, dtype=float)

    # ---- rolling local MAD of the 2nd difference (peak points masked when a background is known)
    d2 = _second_diff(y, lag)
    pad_left = lag
    pad_right = n - d2.size - pad_left
    abs_dev = np.abs(d2 - np.median(d2)) if d2.size else np.zeros(0)
    abs_dev = np.concatenate(
        [np.full(pad_left, abs_dev[0] if abs_dev.size else 0.0), abs_dev,
         np.full(max(pad_right, 0), abs_dev[-1] if abs_dev.size else 0.0)]
    )[:n]
    if bg_arr is not None:
        keep = np.abs(y - bg_arr) <= 4.0 * sigma_global
        # Also drop the lag neighbourhood of every excluded point (its 2nd difference sees the peak).
        excluded = ~keep
        if excluded.any() and lag > 0:
            grown = excluded.copy()
            for shift in range(1, lag + 1):
                grown[shift:] |= excluded[:-shift]
                grown[:-shift] |= excluded[shift:]
            keep = ~grown
        if keep.sum() >= max(10, n // 10):
            abs_dev = _fill_masked(abs_dev, keep)

    if coarse:
        sigma_local = np.full(n, sigma_global, dtype=float)
    else:
        win = _odd(min(n, max(5, int(round(LOCAL_SIGMA_WINDOW_DEG / max(step, 1e-6))))))
        local = median_filter(abs_dev, size=win, mode="nearest") / MAD_TO_SIGMA_2ND_DIFF
        local = gaussian_filter1d(local, sigma=max(1.0, win / 6.0), mode="nearest")
        sigma_local = np.clip(local, 0.5 * sigma_global, 3.0 * sigma_global)
        sigma_local = np.maximum(sigma_local, floor)

    model = "mad"
    dispersion: float | None = None
    if bg_arr is not None and not coarse and float(np.min(bg_arr)) > 0.0:
        d_windows = sigma_local ** 2 / np.maximum(bg_arr, 1e-9)
        d_hat = float(np.median(d_windows))
        q25, q75 = np.percentile(d_windows, [25.0, 75.0])
        if d_hat > 0 and float(q75 - q25) / max(d_hat, 1e-9) < POISSON_IQR_LIMIT:
            sigma_local = np.sqrt(d_hat * np.maximum(bg_arr, 1e-9))
            sigma_local = np.maximum(sigma_local, 0.5 * sigma_global)
            model = "scaled_poisson"
            dispersion = d_hat

    return NoiseEstimate(
        sigma_global=float(sigma_global),
        sigma_local=[float(v) for v in sigma_local],
        model=model,
        lag=int(lag),
        correlated=bool(correlated),
        coarse_grid=bool(coarse),
        is_noiseless=False,
        dispersion_d=None if dispersion is None else float(dispersion),
        step_deg=float(step),
        floor=float(floor),
    )


# ----------------------------------------------------------------------------- background
def _snip_clip(v: np.ndarray, m: int) -> np.ndarray:
    v = v.copy()
    n = v.size
    m = int(min(m, (n - 1) // 2))
    for p in range(1, m + 1):
        mid = v[p : n - p]
        avg = 0.5 * (v[: n - 2 * p] + v[2 * p :])
        v[p : n - p] = np.minimum(mid, avg)
    return v


def snip_background(
    raw_points: list[tuple[float, float]],
    w_half_deg: float = 1.25,
    debias: bool = True,
    sigma_local: list[float] | np.ndarray | None = None,
) -> np.ndarray:
    """SNIP clipping baseline (+ sigma-clipped rolling-median debias). Returns a numpy array.

    * pre-smoothing ``savgol(win = odd(max(5, 0.10 deg / step)), order 2)`` only on fine grids
      (``step <= 0.15 deg`` and ``>= 25`` points) so sparse 0.5-0.8 deg files are not smeared;
    * clipping half-window ``m = max(2, round(w_half_deg / step))`` points, capped below ``n // 2``;
    * debias: 3x ``M = |y - v - delta| < 2.5 sigma``; ``delta`` = Gaussian-smoothed ~3 deg rolling
      median of the masked residual, interpolated across peak gaps. The result is never clamped
      to ``<= y``: on noisy data the net signal must stay zero-mean (negative values allowed).
    """
    x, y = _arrays(raw_points)
    n = int(y.size)
    if n < 5:
        return np.zeros(n, dtype=float) if n == 0 else np.full(n, float(np.min(y)))
    step = max(grid_step(x), 1e-6)

    v = y.copy()
    if step <= COARSE_STEP_DEG and n >= 25:
        win = _odd(max(5, int(round(0.10 / step))))
        if win < n:
            v = savgol_filter(y, window_length=win, polyorder=2, mode="interp")

    m = max(2, int(round(float(w_half_deg) / step)))
    m = min(m, max(1, n // 2 - 1))
    v = _snip_clip(v, m)

    if not debias:
        return v

    if sigma_local is not None and len(sigma_local) == n:
        sig = np.maximum(np.asarray(sigma_local, dtype=float), 1e-12)
    else:
        sig = np.full(n, quick_sigma(y), dtype=float)

    resid = y - v
    delta = np.zeros(n, dtype=float)
    win = _odd(min(n, max(5, int(round(DEBIAS_WINDOW_DEG / step)))))
    smooth_sigma = max(1.0, win / 4.0)
    for _ in range(3):
        inliers = np.abs(resid - delta) < SIGMA_CLIP * sig
        if int(inliers.sum()) < 5:
            break
        filled = _fill_masked(resid, inliers)
        rolled = median_filter(filled, size=win, mode="nearest")
        delta = gaussian_filter1d(rolled, sigma=smooth_sigma, mode="nearest")
    return v + delta


# ----------------------------------------------------------------------------- amorphous halo
def _gaussian(xv: np.ndarray, amp: float, mu: float, sig: float) -> np.ndarray:
    return amp * np.exp(-0.5 * ((xv - mu) / sig) ** 2)


def detect_amorphous_halo(
    raw_points: list[tuple[float, float]],
    bg_total: list[float] | np.ndarray,
    noise: NoiseEstimate,
    wavelength: float,
) -> HaloFeature | None:
    """Broad hump kept inside the Bragg-stripping background (``bg_total``) but removed by a
    12 deg SNIP instrument background. Accepted only when ``FWHM >= fwhm_amorph_threshold``."""
    if noise.coarse_grid or noise.is_noiseless:
        return None
    x, _y = _arrays(raw_points)
    n = int(x.size)
    if n < 50 or bg_total is None or len(bg_total) != n:
        return None
    bg_t = np.asarray(bg_total, dtype=float)
    bg_instr = snip_background(raw_points, w_half_deg=HALO_INSTR_W_HALF_DEG, debias=True)
    h = np.maximum(0.0, bg_t - bg_instr)
    step = max(grid_step(x), 1e-6)
    h_s = gaussian_filter1d(h, sigma=max(1.0, 0.25 / step), mode="nearest")
    sigma_g = max(float(noise.sigma_global), 1e-12)
    h_max = float(np.max(h_s)) if h_s.size else 0.0
    if h_max < HALO_MIN_SNR * sigma_g:
        return None

    i_max = int(np.argmax(h_s))
    half = 0.5 * h_max
    left = i_max
    while left > 0 and h_s[left] > half:
        left -= 1
    right = i_max
    while right < n - 1 and h_s[right] > half:
        right += 1

    def _cross(i_out: int, i_in: int) -> float:
        y0, y1 = float(h_s[i_out]), float(h_s[i_in])
        if y1 == y0:
            return float(x[i_out])
        frac = (half - y0) / (y1 - y0)
        return float(x[i_out] + frac * (x[i_in] - x[i_out]))

    x_left = _cross(left, min(left + 1, n - 1)) if h_s[left] <= half else float(x[0])
    x_right = _cross(right, max(right - 1, 0)) if h_s[right] <= half else float(x[-1])
    fwhm_emp = max(x_right - x_left, step)

    # Lobe bounds (down to 5 % of max) for area / centroid.
    lo = i_max
    while lo > 0 and h_s[lo] > 0.05 * h_max:
        lo -= 1
    hi = i_max
    while hi < n - 1 and h_s[hi] > 0.05 * h_max:
        hi += 1
    lobe = slice(lo, hi + 1)
    weights = h[lobe]
    area = float(np.trapezoid(weights, x[lobe])) if hasattr(np, "trapezoid") else float(np.trapz(weights, x[lobe]))
    center = float(np.sum(x[lobe] * weights) / np.sum(weights)) if float(np.sum(weights)) > 0 else float(x[i_max])
    fwhm = fwhm_emp
    method = "empirical"

    # Gaussian refinement on the upper part of the lobe (tails are distorted by scan edges).
    try:
        from scipy.optimize import curve_fit

        top = (h_s >= 0.3 * h_max)
        top_idx = np.where(top)[0]
        top_idx = top_idx[(top_idx >= lo) & (top_idx <= hi)]
        if top_idx.size >= 8:
            p0 = (h_max, float(x[i_max]), max(fwhm_emp / 2.3548, step))
            popt, _ = curve_fit(_gaussian, x[top_idx], h[top_idx], p0=p0, maxfev=4000)
            amp_f, mu_f, sig_f = float(popt[0]), float(popt[1]), abs(float(popt[2]))
            fwhm_f = 2.3548 * sig_f
            if (
                amp_f > 0
                and float(x[lo]) <= mu_f <= float(x[hi])
                and 0.3 * fwhm_emp <= fwhm_f <= 3.0 * fwhm_emp
            ):
                center, fwhm, method = mu_f, fwhm_f, "gaussian_fit"
    except Exception:  # noqa: BLE001 — fall back to empirical centroid / FWHM
        pass

    if fwhm < fwhm_amorph_threshold(center, wavelength):
        return None
    x_min, x_max = float(x[0]), float(x[-1])
    return HaloFeature(
        center_2theta=float(center),
        d_spacing=float(two_theta_to_d_spacing(center, wavelength)),
        fwhm_deg=float(fwhm),
        height_snr=float(h_max / sigma_g),
        area=float(area),
        lo_2theta=float(max(x_min, center - fwhm / 2.0)),
        hi_2theta=float(min(x_max, center + fwhm / 2.0)),
        height=float(h_max),
        fit_method=method,
    )


# ----------------------------------------------------------------------------- regime
def classify_crystallinity(
    *,
    n_bragg: int,
    max_peak_snr: float,
    bragg_area: float,
    halo: HaloFeature | None,
    median_fwhm: float | None,
    n_candidates_raw: int,
    n_rejected_snr: int,
    n_rejected_width: int,
    n_rejected_halo: int,
    noise: NoiseEstimate | None,
    snr_k: float,
    bg_w_half_deg: float,
    i_ref: float = 0.0,
    rejected_fraction: float | None = None,
    n_suppressed_noise_peaks: int | None = None,
) -> SignalQuality:
    """Regime rules.

    * amorphous: ``n_bragg == 0`` or (``max_snr < 6`` and halo) or
      (``CI < 0.10`` and ``n_bragg <= 2`` and ``max_snr < 12``)
    * low_crystallinity: ``max_snr < 20`` or ``CI < 0.50`` or ``median FWHM > 0.80 deg`` or
      ``rejected fraction > 0.70``
    * crystalline: otherwise. Coarse-grid / noiseless inputs only distinguish
      crystalline (``n_bragg > 0``) from amorphous (no peak at all) because their noise statistics
      are not meaningful.
    """
    n_rejected = int(n_rejected_snr + n_rejected_width + n_rejected_halo)
    if rejected_fraction is None:
        rejected_fraction = (n_rejected / n_candidates_raw) if n_candidates_raw > 0 else 0.0
    if n_suppressed_noise_peaks is None:
        n_suppressed_noise_peaks = n_rejected
    halo_area = float(halo.area) if halo is not None else 0.0
    if bragg_area > 0 or halo_area > 0:
        ci = bragg_area / (bragg_area + halo_area) if (bragg_area + halo_area) > 0 else 0.0
    else:
        ci = 0.0 if halo is not None else (1.0 if n_bragg > 0 else 0.0)

    coarse = bool(noise.coarse_grid) if noise is not None else False
    noiseless = bool(noise.is_noiseless) if noise is not None else False
    reasons: list[str] = []
    if coarse or noiseless:
        regime = REGIME_CRYSTALLINE if n_bragg > 0 else REGIME_AMORPHOUS
        reasons.append("coarse_grid" if coarse else "noiseless")
        if n_bragg == 0:
            reasons.append("no_bragg_peaks")
    else:
        if n_bragg == 0:
            regime = REGIME_AMORPHOUS
            reasons.append("no_bragg_peaks")
        elif max_peak_snr < 6.0 and halo is not None:
            regime = REGIME_AMORPHOUS
            reasons.append("weak_peaks_on_halo")
        elif ci < 0.10 and n_bragg <= 2 and max_peak_snr < 12.0:
            regime = REGIME_AMORPHOUS
            reasons.append("halo_dominated")
        else:
            if max_peak_snr < 20.0:
                reasons.append("max_snr_below_20")
            if ci < 0.50:
                reasons.append("ci_below_0.5")
            if median_fwhm is not None and median_fwhm > 0.80:
                reasons.append("broad_peaks")
            if rejected_fraction > 0.70:
                reasons.append("noise_dominated_candidates")
            regime = REGIME_LOW if reasons else REGIME_CRYSTALLINE

    sigma = float(noise.sigma_global) if noise is not None else 0.0
    return SignalQuality(
        crystallinity_regime=regime,
        noise_sigma=sigma,
        noise_model=str(noise.model) if noise is not None else "n/a",
        max_peak_snr=float(max_peak_snr),
        n_bragg=int(n_bragg),
        n_candidates_raw=int(n_candidates_raw),
        n_rejected_snr=int(n_rejected_snr),
        n_rejected_width=int(n_rejected_width),
        n_rejected_halo=int(n_rejected_halo),
        rejected_fraction=float(rejected_fraction),
        median_fwhm_deg=None if median_fwhm is None else float(median_fwhm),
        ci_apparent=float(ci),
        halo=halo,
        snr_k=float(snr_k),
        bg_w_half_deg=float(bg_w_half_deg),
        coarse_grid=coarse,
        is_noiseless=noiseless,
        correlated_noise=bool(noise.correlated) if noise is not None else False,
        dispersion_d=noise.dispersion_d if noise is not None else None,
        i_ref=float(i_ref),
        noise_sigma_pct_of_ref=(100.0 * sigma / i_ref) if i_ref > 0 else None,
        n_suppressed_noise_peaks=int(n_suppressed_noise_peaks),
        reasons=reasons,
    )
