from __future__ import annotations

from dataclasses import dataclass, field
import math
from statistics import median
from typing import Any
import warnings

import numpy as np
from scipy.ndimage import gaussian_filter1d, minimum_filter1d, uniform_filter1d
from scipy.signal import peak_prominences, peak_widths

from .models import Peak, two_theta_to_d_spacing
from .signal_quality import (
    HaloFeature,
    NoiseEstimate,
    SignalQuality,
    classify_crystallinity,
    detect_amorphous_halo,
    estimate_noise,
    fwhm_amorph_threshold,
    is_coarse_grid,
    snip_background,
)

DEFAULT_SNR_K = 3.0
DEFAULT_BG_W_HALF_DEG = 1.25
MAX_STORED_REJECTED = 200
NOISE_CURVE_MAX_POINTS = 400


def _moving_average(values: list[float], radius: int) -> list[float]:
    if radius <= 0:
        return list(values)

    smoothed: list[float] = []
    for index in range(len(values)):
        start = max(0, index - radius)
        end = min(len(values), index + radius + 1)
        window = values[start:end]
        smoothed.append(sum(window) / len(window))
    return smoothed


def _estimate_step_size(raw_points: list[tuple[float, float]]) -> float:
    step_sizes = [
        raw_points[index + 1][0] - raw_points[index][0]
        for index in range(len(raw_points) - 1)
        if raw_points[index + 1][0] > raw_points[index][0]
    ]
    if not step_sizes:
        return 0.02
    return median(step_sizes)


def _legacy_background(raw_points: list[tuple[float, float]]) -> list[float]:
    """Morphological rolling-minimum baseline (pre-v8 default).

    Kept for sparse / coarse grids (step > 0.15 deg or < 200 points), where SNIP has fewer than a
    handful of points per reflection, and on explicit ``method="legacy"`` request. On dense noisy
    patterns it locks onto the lower noise envelope (~ -2.5 sigma), which is why ``"snip"`` is the
    default for fine grids.
    """
    y = np.asarray([pt[1] for pt in raw_points], dtype=float)
    step_size = max(_estimate_step_size(raw_points), 1e-4)
    # ~4.5 degree baseline window strips sharp Bragg peaks while tracking amorphous humps & low-angle rise
    win_pts = max(15, int(round(4.5 / step_size)))
    if win_pts % 2 == 0:
        win_pts += 1
    win_pts = min(win_pts, max(7, len(y) // 3))

    # Iterative clipped rolling minimum (morphological opening approximation)
    baseline = minimum_filter1d(y, size=win_pts, mode="nearest")
    smooth_sigma = max(4.0, win_pts / 3.5)
    baseline = gaussian_filter1d(baseline, sigma=smooth_sigma, mode="nearest")
    # Never let estimated baseline exceed raw signal by more than small noise floor
    baseline = np.minimum(baseline, y)
    # Also ensure a second gentle pass tracks upward curvature cleanly
    baseline = gaussian_filter1d(baseline, sigma=max(2.0, smooth_sigma * 0.5), mode="nearest")
    baseline = np.minimum(baseline, y)
    return [float(val) for val in baseline]


def _background_array(
    raw_points: list[tuple[float, float]],
    method: str,
    w_half_deg: float,
) -> tuple[np.ndarray, str]:
    """(background, method actually used). ``coarse`` grids always use the legacy baseline."""
    n = len(raw_points)
    step = _estimate_step_size(raw_points)
    if str(method).lower() == "legacy" or is_coarse_grid(step, n):
        return np.asarray(_legacy_background(raw_points), dtype=float), "legacy"
    pre_noise = estimate_noise(raw_points, background=None)
    bg = snip_background(
        raw_points, w_half_deg=w_half_deg, debias=True, sigma_local=pre_noise.sigma_local,
    )
    return np.asarray(bg, dtype=float), "snip"


def estimate_background(
    raw_points: list[tuple[float, float]],
    method: str = "snip",
    w_half_deg: float = DEFAULT_BG_W_HALF_DEG,
) -> list[float]:
    """Estimate the XRD background.

    ``method="snip"`` (default): unbiased SNIP clipping (half-window ``w_half_deg``) plus the
    sigma-clipped rolling-median debias from :func:`signal_quality.snip_background`. The result is
    *not* clamped below the data, so the net signal of flat/amorphous regions stays zero-mean.
    Coarse grids (step > 0.15 deg or < 200 points) fall back to the legacy rolling-minimum baseline.
    ``method="legacy"`` forces the old morphological baseline.
    """
    if len(raw_points) < 30:
        return [0.0 for _ in raw_points]
    bg, _ = _background_array(raw_points, method, w_half_deg)
    return [float(val) for val in bg]


def _merge_candidate_indexes(
    candidate_indexes: list[int],
    scores: dict[int, float],
    minimum_index_separation: int,
) -> list[int]:
    if not candidate_indexes:
        return []

    merged: list[int] = [candidate_indexes[0]]
    for index in candidate_indexes[1:]:
        previous = merged[-1]
        if index - previous > minimum_index_separation:
            merged.append(index)
            continue
        if scores.get(index, 0.0) > scores.get(previous, 0.0):
            merged[-1] = index
    return merged


def _detect_peak_indexes(
    raw_points: list[tuple[float, float]],
    intensities: list[float],
    max_intensity: float,
    minimum_raw_intensity: float,
    smoothing_radius: int,
    neighborhood: int,
    baseline_window: int,
    prominence_threshold: float,
    merge_window: int,
    prominence_out: dict[int, float] | None = None,
) -> list[int]:
    smoothed = _moving_average(intensities, radius=smoothing_radius)
    candidate_indexes: list[int] = []
    candidate_scores: dict[int, float] = {}

    for index in range(baseline_window, len(raw_points) - baseline_window):
        current_raw = intensities[index]
        current_smoothed = smoothed[index]
        if current_raw < minimum_raw_intensity:
            continue

        left = smoothed[index - neighborhood : index]
        right = smoothed[index + 1 : index + neighborhood + 1]
        if current_smoothed < max(left) or current_smoothed < max(right):
            continue

        baseline_left = min(smoothed[index - baseline_window : index])
        baseline_right = min(smoothed[index + 1 : index + 1 + baseline_window])
        prominence = current_smoothed - max(baseline_left, baseline_right)
        if prominence < prominence_threshold:
            continue

        shoulder_threshold = max(baseline_left, baseline_right) + prominence * 0.25
        shoulder_support = sum(1 for value in left + right if value >= shoulder_threshold)
        if shoulder_support < max(2, neighborhood // 3):
            continue

        candidate_indexes.append(index)
        candidate_scores[index] = current_smoothed + prominence
        if prominence_out is not None:
            prominence_out[index] = prominence

    return _merge_candidate_indexes(
        candidate_indexes=candidate_indexes,
        scores=candidate_scores,
        minimum_index_separation=merge_window,
    )


def _indexes_to_peaks(
    candidate_indexes: list[int],
    raw_points: list[tuple[float, float]],
    net_intensities: list[float],
    wavelength: float,
    max_net_intensity: float,
) -> list[Peak]:
    peaks: list[Peak] = []
    for index in candidate_indexes:
        two_theta = raw_points[index][0]
        net_val = net_intensities[index]
        peaks.append(
            Peak(
                two_theta=two_theta,
                intensity=net_val,
                relative_intensity=100.0 * net_val / max_net_intensity if max_net_intensity > 0 else 0.0,
                d_spacing=two_theta_to_d_spacing(two_theta, wavelength),
                source="detected",
            )
        )
    peaks.sort(key=lambda peak: peak.two_theta)
    return peaks


def _should_use_broad_fallback(peaks: list[Peak]) -> bool:
    if len(peaks) < 20:
        return False

    if len(peaks) >= 45:
        all_seps = [
            peaks[index + 1].two_theta - peaks[index].two_theta
            for index in range(len(peaks) - 1)
        ]
        if all_seps and median(all_seps) <= 0.85:
            return True

    low_angle_peaks = [peak for peak in peaks if peak.two_theta <= 30.0]
    if len(low_angle_peaks) < max(10, int(len(peaks) * 0.35)):
        return False

    separations = [
        low_angle_peaks[index + 1].two_theta - low_angle_peaks[index].two_theta
        for index in range(len(low_angle_peaks) - 1)
    ]
    if not separations:
        return False

    return median(separations) <= 0.80


def select_peaks_for_matching(
    peaks: list[Peak],
    min_relative_intensity: float,
    min_prominence: float,
    min_separation: float,
    max_peak_count: int,
) -> list[Peak]:
    ordered_peaks = sorted(peaks, key=lambda peak: peak.two_theta)
    candidates = [
        peak for peak in ordered_peaks if peak.relative_intensity >= min_relative_intensity
    ]
    if not candidates:
        return []

    if len(candidates) > max_peak_count:
        strongest_relative_intensity = max(peak.relative_intensity for peak in candidates)
        dynamic_floor = max(
            min_relative_intensity,
            min(12.0, strongest_relative_intensity * 0.12),
        )
        strong_candidates = [
            peak for peak in candidates if peak.relative_intensity >= dynamic_floor
        ]
        if len(strong_candidates) >= 3:
            candidates = strong_candidates

    if len(candidates) > max_peak_count * 2:
        prominent_candidates: list[Peak] = []
        for index, peak in enumerate(candidates):
            left = candidates[max(0, index - 2) : index]
            right = candidates[index + 1 : index + 3]
            if not left or not right:
                continue
            neighbor_intensities = [neighbor.relative_intensity for neighbor in left + right]
            if peak.relative_intensity < max(neighbor_intensities):
                continue
            local_floor = max(
                min(neighbor.relative_intensity for neighbor in left),
                min(neighbor.relative_intensity for neighbor in right),
            )
            if peak.relative_intensity - local_floor < min_prominence:
                continue
            prominent_candidates.append(peak)

        if prominent_candidates:
            candidates = prominent_candidates

    candidates.sort(key=lambda peak: peak.relative_intensity, reverse=True)

    accepted: list[Peak] = []
    for candidate in candidates:
        if all(abs(candidate.two_theta - peak.two_theta) >= min_separation for peak in accepted):
            accepted.append(candidate)
        if len(accepted) >= max_peak_count:
            break

    accepted.sort(key=lambda peak: peak.two_theta)
    return accepted


# ============================================================================ noise-aware detection
@dataclass(slots=True)
class RejectedPeak:
    """A candidate apex rejected as noise / spike / halo before phase matching."""

    two_theta: float
    intensity: float
    snr: float
    fwhm_deg: float
    reason: str  # "snr" | "width" | "halo"
    prominence_snr: float = 0.0
    area_snr: float = 0.0

    def to_dict(self) -> dict[str, Any]:
        return {
            "two_theta": round(float(self.two_theta), 4),
            "intensity": float(self.intensity),
            "snr": round(float(self.snr), 3),
            "fwhm_deg": round(float(self.fwhm_deg), 4),
            "reason": str(self.reason),
            "prominence_snr": round(float(self.prominence_snr), 3),
            "area_snr": round(float(self.area_snr), 3),
        }


@dataclass(slots=True)
class _Candidate:
    index: int
    two_theta: float
    height: float
    window_prominence: float
    snr: float
    prominence_snr: float
    area_snr: float
    fwhm_deg: float
    continuous_pts: int
    reason: str | None = None
    legacy_height: float = 0.0  # clipped net at the generator apex (pre-v8 relative test)


@dataclass(slots=True)
class PeakDetectionResult:
    peaks: list[Peak]
    rejected: list[RejectedPeak] = field(default_factory=list)
    background: list[float] = field(default_factory=list)
    background_applied: bool = False
    background_method: str = "none"
    noise: NoiseEstimate | None = None
    quality: SignalQuality | None = None
    halo: HaloFeature | None = None
    i_ref: float = 0.0
    noise_threshold_points: list[list[float]] = field(default_factory=list)
    rel_pct_floor_curve: tuple[list[float], list[float]] | None = None
    peak_metrics: list[dict[str, Any]] = field(default_factory=list)
    n_rejected_total: int = 0

    @property
    def gates_active(self) -> bool:
        return bool(self.noise is not None and not self.noise.is_noiseless and not self.noise.coarse_grid)

    def rejected_dicts(self) -> list[dict[str, Any]]:
        return [item.to_dict() for item in self.rejected]


def _safe_prominences(signal: np.ndarray, peaks: np.ndarray, wlen: int | None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return peak_prominences(signal, peaks, wlen=wlen)


def _safe_widths(signal: np.ndarray, peaks: np.ndarray, prominence_data, wlen: int | None) -> np.ndarray:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        widths, *_ = peak_widths(signal, peaks, rel_height=0.5, prominence_data=prominence_data, wlen=wlen)
    return np.asarray(widths, dtype=float)


def _measure_candidates(
    indexes: list[int],
    window_prominence: dict[int, float],
    x: np.ndarray,
    net_signed: np.ndarray,
    net_clip: np.ndarray,
    sigma: np.ndarray,
    step: float,
    wavelength: float,
    snr_k: float,
    instrumental_fwhm_deg: float,
    gates_active: bool,
    coarse: bool,
    baseline_window: int,
) -> list[_Candidate]:
    """Shape / SNR metrics per candidate apex and the physical-validity rejection reason."""
    if not indexes:
        return []
    n = net_signed.size
    step = max(step, 1e-6)
    instr = max(float(instrumental_fwhm_deg), 0.0)
    if coarse:
        smoothed = net_signed.copy()
        r_v = 0
    else:
        r_v = max(1, int(round(0.4 * instr / step)))
        smoothed = uniform_filter1d(net_signed, size=2 * r_v + 1, mode="nearest")

    # The generator's apex comes from a different smoothing of the clipped net; re-centre each
    # candidate on the local maximum of the validation signal (else scipy reports prominence 0).
    pairs: list[tuple[int, int]] = []
    seen: set[int] = set()
    w_ref = r_v + 2
    for orig in indexes:
        ref = int(orig)
        if gates_active:
            lo, hi = max(0, ref - w_ref), min(n, ref + w_ref + 1)
            ref = lo + int(np.argmax(smoothed[lo:hi]))
        if ref in seen:
            continue
        seen.add(ref)
        pairs.append((int(orig), ref))
    origin_of = {ref: orig for orig, ref in pairs}
    indexes = [ref for _, ref in pairs]

    peaks_arr = np.asarray(indexes, dtype=int)
    wlen = 2 * int(baseline_window) + 1
    wlen_arg: int | None = wlen if 3 <= wlen < n else None
    prom, left_bases, right_bases = _safe_prominences(smoothed, peaks_arr, wlen_arg)
    widths = _safe_widths(smoothed, peaks_arr, (prom, left_bases, right_bases), wlen_arg)

    fwhm_min = max(0.5 * instr, 1.8 * step)
    min_cont = max(3, int(round(0.5 * instr / step)))
    spike_check = gates_active and instr / step >= 3.0

    out: list[_Candidate] = []
    for pos, index in enumerate(indexes):
        sig = max(float(sigma[index]), 1e-12)
        height = float(smoothed[index]) if gates_active else float(net_clip[index])
        snr = float(smoothed[index]) / sig
        prom_snr = float(prom[pos]) / sig
        fwhm_deg = float(widths[pos]) * step

        # Contiguous support above 1.5 sigma on the (lightly) smoothed net signal.
        cont = 1 if smoothed[index] >= 1.5 * sig else 0
        if cont:
            j = index - 1
            while j >= 0 and smoothed[j] >= 1.5 * sigma[j]:
                cont += 1
                j -= 1
            j = index + 1
            while j < n and smoothed[j] >= 1.5 * sigma[j]:
                cont += 1
                j += 1

        half = max(fwhm_deg, step)
        window = np.abs(x - x[index]) <= half
        n_w = int(window.sum())
        area_snr = float(np.sum(net_signed[window])) / (sig * math.sqrt(n_w)) if n_w > 0 else 0.0

        reason: str | None = None
        if gates_active:
            if spike_check:
                lo, hi = max(0, index - r_v - 1), min(n, index + r_v + 2)
                j = lo + int(np.argmax(net_signed[lo:hi]))
                if 1 <= j <= n - 2:
                    apex = float(net_signed[j])
                    drop = apex - max(float(net_signed[j - 1]), float(net_signed[j + 1]))
                    if apex > 0 and drop > max(0.5 * apex, 3.0 * float(sigma[j])):
                        reason = "width"
            if reason is None and (
                snr < snr_k or prom_snr < 0.85 * snr_k or area_snr < snr_k + 2.0
            ):
                reason = "snr"
            if reason is None and (fwhm_deg < fwhm_min or cont < min_cont):
                reason = "width"
            if reason is None and fwhm_deg > fwhm_amorph_threshold(float(x[index]), wavelength):
                reason = "halo"

        out.append(
            _Candidate(
                index=int(index),
                two_theta=float(x[index]),
                height=height,
                window_prominence=float(window_prominence.get(origin_of.get(index, index), prom[pos])),
                snr=snr,
                prominence_snr=prom_snr,
                area_snr=area_snr,
                fwhm_deg=fwhm_deg,
                continuous_pts=int(cont),
                reason=reason,
                legacy_height=float(net_clip[origin_of.get(index, index)]),
            )
        )
    return out


def _accept_candidates(
    candidates: list[_Candidate],
    i_ref: float,
    min_relative_intensity: float,
    min_prominence: float,
) -> list[_Candidate]:
    floor_h = i_ref * (min_relative_intensity / 100.0)
    floor_p = i_ref * (min_prominence / 100.0)
    return [
        cand for cand in candidates
        if cand.reason is None and cand.height >= floor_h and cand.window_prominence >= floor_p
    ]


def _candidates_to_peaks(candidates: list[_Candidate], i_ref: float, wavelength: float) -> list[Peak]:
    peaks = [
        Peak(
            two_theta=cand.two_theta,
            intensity=cand.height,
            relative_intensity=100.0 * cand.height / i_ref if i_ref > 0 else 0.0,
            d_spacing=two_theta_to_d_spacing(cand.two_theta, wavelength),
            source="detected",
        )
        for cand in candidates
    ]
    peaks.sort(key=lambda peak: peak.two_theta)
    return peaks


def _downsample_stride(n: int, max_points: int = NOISE_CURVE_MAX_POINTS) -> int:
    return max(1, int(math.ceil(n / float(max_points))))


def detect_peaks_with_diagnostics(
    raw_points: list[tuple[float, float]],
    wavelength: float,
    min_relative_intensity: float = 5.0,
    min_prominence: float = 3.0,
    neighborhood: int = 1,
    smoothing_radius: int = 1,
    subtract_background: bool = True,
    snr_k: float = DEFAULT_SNR_K,
    bg_w_half_deg: float = DEFAULT_BG_W_HALF_DEG,
    instrumental_fwhm_deg: float = 0.08,
    background_method: str = "snip",
) -> PeakDetectionResult:
    """Noise-aware peak detection.

    1. background once (SNIP + debias; legacy on coarse grids), signed and clipped net signal;
    2. robust noise sigma (2nd-difference MAD, local curve, fitted scaled-Poisson when consistent);
    3. candidate apexes from the legacy detector with mild (x0.5) relative floors;
    4. physical validity per candidate (skipped for noiseless / coarse-grid input):
       ``snr``  : height < k*sigma, prominence < 0.85*k*sigma or area SNR < k + 2
       ``width``: isolated single-point spike, FWHM < max(0.5*instr, 1.8*step) or
                  < max(3, 0.5*instr/step) contiguous points above 1.5 sigma
       ``halo`` : FWHM > Scherrer FWHM of a 2 nm domain (``fwhm_amorph_threshold``);
    5. ``I_ref`` = strongest valid candidate; relative floors ``min_rel`` / ``min_prom`` vs ``I_ref``;
    6. amorphous-halo search and crystallinity regime.
    """
    if len(raw_points) < 3:
        raise ValueError("At least three profile points are needed to detect peaks.")

    snr_k = float(snr_k)
    x = np.asarray([pt[0] for pt in raw_points], dtype=float)
    y = np.asarray([pt[1] for pt in raw_points], dtype=float)
    n = int(y.size)
    step_size = _estimate_step_size(raw_points)
    step = max(step_size, 1e-6)

    use_bg = bool(subtract_background and n >= 30)
    if use_bg:
        bg, bg_method = _background_array(raw_points, background_method, bg_w_half_deg)
    else:
        bg, bg_method = np.zeros(n, dtype=float), "none"

    noise = estimate_noise(raw_points, background=bg if use_bg else None)
    sigma = noise.sigma_array(n)

    net_signed = y - bg
    net_clip = np.maximum(0.0, net_signed)
    if float(np.max(net_clip)) <= 0.0:
        net_signed = y.copy()
        net_clip = y.copy()

    gates_active = not noise.is_noiseless and not noise.coarse_grid
    mild = 0.5 if gates_active else 1.0

    adaptive_smoothing_radius = max(smoothing_radius, int(round(0.06 / step)))
    adaptive_neighborhood = max(neighborhood, int(round(0.16 / step)))
    baseline_window = max(adaptive_neighborhood * 2, int(round(0.70 / step)))
    merge_window = max(1, int(round(0.30 / step)))

    max_intensity = float(np.max(net_clip))
    minimum_raw_intensity = max_intensity * (min_relative_intensity / 100.0) * mild
    prominence_threshold = max_intensity * (min_prominence / 100.0) * mild
    net_list = [float(v) for v in net_clip]

    prom_map: dict[int, float] = {}
    candidate_indexes = _detect_peak_indexes(
        raw_points=raw_points,
        intensities=net_list,
        max_intensity=max_intensity,
        minimum_raw_intensity=minimum_raw_intensity,
        smoothing_radius=adaptive_smoothing_radius,
        neighborhood=adaptive_neighborhood,
        baseline_window=baseline_window,
        prominence_threshold=prominence_threshold,
        merge_window=merge_window,
        prominence_out=prom_map,
    )
    measure_kwargs = dict(
        x=x, net_signed=net_signed, net_clip=net_clip, sigma=sigma, step=step, wavelength=wavelength,
        snr_k=snr_k, instrumental_fwhm_deg=instrumental_fwhm_deg, gates_active=gates_active,
        coarse=noise.coarse_grid,
    )
    candidates = _measure_candidates(
        candidate_indexes, prom_map, baseline_window=baseline_window, **measure_kwargs,
    )
    valid = [cand for cand in candidates if cand.reason is None]
    i_ref = max((cand.height for cand in valid), default=0.0)
    if i_ref <= 0.0:
        i_ref = max_intensity if max_intensity > 0 else 1.0

    accepted = _accept_candidates(valid, i_ref, min_relative_intensity, min_prominence)
    peaks = _candidates_to_peaks(accepted, i_ref, wavelength)

    if _should_use_broad_fallback(peaks):
        broad_prom: dict[int, float] = {}
        broad_baseline = max(baseline_window, int(round(1.00 / step)))
        broad_indexes = _detect_peak_indexes(
            raw_points=raw_points,
            intensities=net_list,
            max_intensity=max_intensity,
            minimum_raw_intensity=minimum_raw_intensity,
            smoothing_radius=max(adaptive_smoothing_radius, int(round(0.16 / step))),
            neighborhood=max(adaptive_neighborhood, int(round(0.20 / step))),
            baseline_window=broad_baseline,
            prominence_threshold=max(prominence_threshold, max_intensity * 0.03 * mild),
            merge_window=max(merge_window, int(round(0.90 / step))),
            prominence_out=broad_prom,
        )
        broad_candidates = _measure_candidates(
            broad_indexes, broad_prom, baseline_window=broad_baseline, **measure_kwargs,
        )
        broad_accepted = _accept_candidates(
            [cand for cand in broad_candidates if cand.reason is None],
            i_ref, min_relative_intensity, min_prominence,
        )
        broad_peaks = _candidates_to_peaks(broad_accepted, i_ref, wavelength)
        if 2 <= len(broad_peaks) < len(peaks):
            peaks = broad_peaks
            accepted = broad_accepted

    # ---- rejected noise candidates (strongest first, capped for storage) ----
    rejected_all = [cand for cand in candidates if cand.reason is not None]
    rejected_all.sort(key=lambda cand: cand.snr, reverse=True)
    rejected = [
        RejectedPeak(
            two_theta=cand.two_theta,
            intensity=float(cand.height),
            snr=float(cand.snr),
            fwhm_deg=float(cand.fwhm_deg),
            reason=str(cand.reason),
            prominence_snr=float(cand.prominence_snr),
            area_snr=float(cand.area_snr),
        )
        for cand in rejected_all[:MAX_STORED_REJECTED]
    ]
    n_snr = sum(1 for cand in rejected_all if cand.reason == "snr")
    n_width = sum(1 for cand in rejected_all if cand.reason == "width")
    n_halo = sum(1 for cand in rejected_all if cand.reason == "halo")
    # "Would-have-been peaks": candidates that clear the pre-v8 relative test against max(net)
    # (the noise forest users used to see). Their rejected share drives the regime rule.
    legacy_floor_h = max_intensity * (min_relative_intensity / 100.0)
    legacy_floor_p = max_intensity * (min_prominence / 100.0)
    legacy_like = [
        cand for cand in candidates
        if cand.legacy_height >= legacy_floor_h and cand.window_prominence >= legacy_floor_p
    ]
    n_suppressed = sum(1 for cand in legacy_like if cand.reason is not None)
    rejected_fraction = (n_suppressed / len(legacy_like)) if legacy_like else 0.0

    # ---- halo + regime ----
    halo = detect_amorphous_halo(raw_points, bg, noise, wavelength) if use_bg and gates_active else None
    snrs = [min(float(cand.snr), 1e6) for cand in accepted]
    fwhms = [float(cand.fwhm_deg) for cand in accepted if cand.fwhm_deg > 0]
    bragg_area = float(
        sum(1.0645 * max(cand.height, 0.0) * cand.fwhm_deg for cand in accepted if cand.fwhm_deg > 0)
    )
    quality = classify_crystallinity(
        n_bragg=len(peaks),
        max_peak_snr=max(snrs) if snrs else 0.0,
        bragg_area=bragg_area,
        halo=halo,
        median_fwhm=float(median(fwhms)) if fwhms else None,
        n_candidates_raw=len(candidate_indexes),
        n_rejected_snr=n_snr,
        n_rejected_width=n_width,
        n_rejected_halo=n_halo,
        noise=noise,
        snr_k=snr_k,
        bg_w_half_deg=float(bg_w_half_deg),
        i_ref=float(i_ref),
        rejected_fraction=rejected_fraction,
        n_suppressed_noise_peaks=n_suppressed,
    )

    # ---- downsampled noise-threshold curve (plain floats) ----
    stride = _downsample_stride(n)
    idx = list(range(0, n, stride))
    if idx and idx[-1] != n - 1:
        idx.append(n - 1)
    noise_points = [
        [round(float(x[i]), 4), float(bg[i]), float(snr_k * sigma[i])] for i in idx
    ]
    rel_curve: tuple[list[float], list[float]] | None = None
    if gates_active and i_ref > 0:
        rel_curve = (
            [round(float(x[i]), 4) for i in idx],
            [float(100.0 * snr_k * sigma[i] / i_ref) for i in idx],
        )

    peak_metrics = [
        {
            "two_theta": round(float(cand.two_theta), 4),
            "snr": round(min(float(cand.snr), 1e6), 3),
            "fwhm_deg": round(float(cand.fwhm_deg), 4),
            "area_snr": round(min(float(cand.area_snr), 1e6), 3),
        }
        for cand in sorted(accepted, key=lambda c: c.two_theta)
    ]

    return PeakDetectionResult(
        peaks=peaks,
        rejected=rejected,
        background=[float(v) for v in bg] if use_bg else [],
        background_applied=use_bg,
        background_method=bg_method,
        noise=noise,
        quality=quality,
        halo=halo,
        i_ref=float(i_ref),
        noise_threshold_points=noise_points,
        rel_pct_floor_curve=rel_curve,
        peak_metrics=peak_metrics,
        n_rejected_total=len(rejected_all),
    )


def detect_peaks(
    raw_points: list[tuple[float, float]],
    wavelength: float,
    min_relative_intensity: float = 5.0,
    min_prominence: float = 3.0,
    neighborhood: int = 1,
    smoothing_radius: int = 1,
    subtract_background: bool = True,
    snr_k: float = DEFAULT_SNR_K,
    bg_w_half_deg: float = DEFAULT_BG_W_HALF_DEG,
    instrumental_fwhm_deg: float = 0.08,
    background_method: str = "snip",
) -> list[Peak]:
    """Backward-compatible wrapper: only the accepted peaks of :func:`detect_peaks_with_diagnostics`."""
    return detect_peaks_with_diagnostics(
        raw_points=raw_points,
        wavelength=wavelength,
        min_relative_intensity=min_relative_intensity,
        min_prominence=min_prominence,
        neighborhood=neighborhood,
        smoothing_radius=smoothing_radius,
        subtract_background=subtract_background,
        snr_k=snr_k,
        bg_w_half_deg=bg_w_half_deg,
        instrumental_fwhm_deg=instrumental_fwhm_deg,
        background_method=background_method,
    ).peaks


def compute_peak_fwhm_and_scherrer(
    raw_points: list[tuple[float, float]],
    peaks: list[Peak],
    wavelength: float,
    background: list[float] | None = None,
    scherrer_k: float = 0.9,
    instrumental_fwhm_deg: float = 0.08,
) -> list[dict[str, Any]]:
    """Compute local FWHM (deg) and Scherrer crystallite size (nm) for each peak."""
    if len(raw_points) < 10 or not peaks:
        return []

    x = np.asarray([pt[0] for pt in raw_points], dtype=float)
    y = np.asarray([pt[1] for pt in raw_points], dtype=float)
    if background is not None and len(background) == len(raw_points):
        net_y = np.maximum(0.0, y - np.asarray(background, dtype=float))
    else:
        net_y = np.maximum(0.0, y - np.min(y))

    results: list[dict[str, Any]] = []
    for peak in peaks:
        center_idx = int(np.argmin(np.abs(x - peak.two_theta)))
        window_mask = np.abs(x - peak.two_theta) <= 1.5
        if np.sum(window_mask) < 5:
            continue

        # Refine local maximum within +-0.20 deg around peak
        local_mask = np.abs(x - peak.two_theta) <= 0.20
        if np.any(local_mask):
            local_indices = np.where(local_mask)[0]
            center_idx = int(local_indices[int(np.argmax(net_y[local_indices]))])

        peak_val = float(net_y[center_idx])
        if peak_val <= 0:
            continue

        # Estimate local pedestal as minimum in +-1.2 deg wings
        left_wing = net_y[max(0, center_idx - 35) : center_idx]
        right_wing = net_y[center_idx + 1 : min(len(net_y), center_idx + 36)]
        local_base = 0.0
        if len(left_wing) > 0 and len(right_wing) > 0:
            local_base = 0.5 * (float(np.min(left_wing)) + float(np.min(right_wing)))
        half_height = local_base + 0.5 * (peak_val - local_base)
        if peak_val - local_base <= 0:
            continue

        # Search left half-max crossing, stopping at an adjacent peak valley
        left_x = None
        min_seen = peak_val
        for idx in range(center_idx - 1, max(0, center_idx - 60), -1):
            val = float(net_y[idx])
            if val <= half_height:
                y0, y1 = val, float(net_y[idx + 1])
                frac = (half_height - y0) / (y1 - y0) if y1 != y0 else 0.5
                left_x = float(x[idx] + frac * (x[idx + 1] - x[idx]))
                break
            if val > min_seen * 1.08 and idx < center_idx - 2:
                # Reached rising flank of a neighboring peak; mirror right side if available
                break
            if val < min_seen:
                min_seen = val

        # Search right half-max crossing, stopping at an adjacent peak valley
        right_x = None
        min_seen_r = peak_val
        for idx in range(center_idx + 1, min(len(net_y), center_idx + 60)):
            val = float(net_y[idx])
            if val <= half_height:
                y0, y1 = float(net_y[idx - 1]), val
                frac = (half_height - y0) / (y1 - y0) if y1 != y0 else 0.5
                right_x = float(x[idx - 1] + frac * (x[idx] - x[idx - 1]))
                break
            if val > min_seen_r * 1.08 and idx > center_idx + 2:
                break
            if val < min_seen_r:
                min_seen_r = val

        center_x = float(x[center_idx])
        if left_x is None and right_x is not None and right_x > center_x:
            left_x = center_x - (right_x - center_x)
        elif right_x is None and left_x is not None and center_x > left_x:
            right_x = center_x + (center_x - left_x)

        if left_x is None or right_x is None or right_x <= left_x:
            continue

        fwhm_deg = round(right_x - left_x, 4)
        net_fwhm_sq = max(0.0, fwhm_deg**2 - instrumental_fwhm_deg**2)
        net_fwhm_deg = round(math.sqrt(net_fwhm_sq), 4)

        crystallite_nm: float | None = None
        if net_fwhm_deg > 0.015:
            beta_rad = math.radians(net_fwhm_deg)
            cos_theta = math.cos(math.radians(peak.two_theta / 2.0))
            if beta_rad > 0 and cos_theta > 0:
                # wavelength is in Angstrom; divide by 10 to convert to nm
                crystallite_nm = round((scherrer_k * wavelength) / (beta_rad * cos_theta) / 10.0, 1)

        results.append(
            {
                "two_theta": round(peak.two_theta, 3),
                "fwhm_deg": fwhm_deg,
                "net_fwhm_deg": net_fwhm_deg,
                "crystallite_size_nm": crystallite_nm,
            }
        )

    return results
