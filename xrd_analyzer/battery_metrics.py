from __future__ import annotations

import math
import re
from typing import Any

import numpy as np

from .models import AnalysisReport, Peak, PeakAlignment, PhaseMatch, two_theta_to_d_spacing


HKL_INT_RE = re.compile(r"[-+]?\d+")
CU_KALPHA1 = 1.5406

# Honeycomb (LiMn6) superlattice window in Cu Kalpha-equivalent 2theta.
SUPERLATTICE_CU_RANGE = (20.0, 25.5)
SUPERLATTICE_PROFILE_CU_RANGE = (20.2, 24.8)
# R-3m hexagonal hosts have no reflection between (003) and (101); anything indexed in this d-range on a
# mixed LMR card is a C2/m superlattice reflection and must not enter the hexagonal lattice fit.
_SUPERLATTICE_D_RANGE = (2.63, 4.55)

_LMR_SUBSTRING_TOKENS = ("li2mno3", "li2 mn o3")
_LMR_WORD_RE = re.compile(r"\b(lmr|olo)\b")

_OLIVINE_TOKENS = (
    "lifepo4", "fepo4-heterosite", "fepo4 (pnma)", "triphylite", "heterosite", "lithiophilite",
    "sicklerite", "ferrisicklerite", "limnpo4", "lmfp",
)
_OLIVINE_EXCLUDE_TOKENS = ("rodolicoite", "cmcm", "p2_1/c", "p3_121", "p6_422", "pbca")
_LMFP_TOKENS = ("lithiophilite", "sicklerite", "limnpo4", "lmfp")
_FP_TOKENS = ("heterosite", "fepo4-heterosite", "fepo4 (pnma)")

# Cu Kalpha1 positions from the curated cards (Pnma: LFP a=10.332, b=6.010, c=4.692; FP a=9.814, b=5.789,
# c=4.782 A). (hkl, Cu 2theta, half window).
_FP_MARKERS = (((2, 0, 0), 18.063, 0.25), ((0, 2, 0), 30.868, 0.25), ((3, 1, 1), 36.698, 0.30))
_LFP_MARKERS = (((2, 0, 0), 17.151, 0.25), ((0, 2, 0), 29.706, 0.25), ((3, 1, 1), 35.591, 0.30))
_OLIVINE_D_WINDOWS = {
    # phase family -> {(hkl): Cu 2theta}
    "lfp": {(0, 2, 0): 29.706, (2, 0, 0): 17.151},
    "fp": {(0, 2, 0): 30.868, (2, 0, 0): 18.063},
}
_OLIVINE_BOUNDS = {"a": (9.3, 10.8), "b": (5.5, 6.4), "c": (4.4, 5.1), "v": (240.0, 335.0)}


# ----------------------------------------------------------------------------- wavelength helpers
def _cu_equiv(two_theta: float, wavelength: float) -> float:
    """Convert an observed 2theta at ``wavelength`` to its Cu Kalpha1-equivalent 2theta (via d)."""
    if abs(wavelength - CU_KALPHA1) < 1e-4:
        return float(two_theta)
    d_val = two_theta_to_d_spacing(two_theta, wavelength)
    if d_val <= 0 or math.isinf(d_val):
        return float(two_theta)
    s = CU_KALPHA1 / (2.0 * d_val)
    if s >= 1.0:
        return 180.0
    return 2.0 * math.degrees(math.asin(s))


def _from_cu(cu_two_theta: float, wavelength: float) -> float:
    """Convert a Cu Kalpha1 2theta to the measurement wavelength (via d)."""
    if abs(wavelength - CU_KALPHA1) < 1e-4:
        return float(cu_two_theta)
    d_val = two_theta_to_d_spacing(cu_two_theta, CU_KALPHA1)
    s = wavelength / (2.0 * d_val)
    if s >= 1.0:
        return 180.0
    return 2.0 * math.degrees(math.asin(s))


def _cu_window(cu_center: float, cu_half: float, wavelength: float) -> tuple[float, float]:
    return _from_cu(cu_center - cu_half, wavelength), _from_cu(cu_center + cu_half, wavelength)


def _find_peak_in_cu_window(
    peaks: list[Peak], cu_center: float, cu_half: float, wavelength: float
) -> Peak | None:
    low, high = _cu_window(cu_center, cu_half, wavelength)
    candidates = [p for p in peaks if low <= p.two_theta <= high]
    if not candidates:
        return None
    return max(candidates, key=lambda p: p.relative_intensity)


def _phase_text(phase_match: PhaseMatch | None) -> str:
    if phase_match is None:
        return ""
    phase = phase_match.phase
    return " ".join(
        part.lower() for part in (phase.name, phase.formula or "", phase.phase_id, phase.category or "")
    )


def _is_lmr_text(text: str) -> bool:
    if any(tok in text for tok in _LMR_SUBSTRING_TOKENS):
        return True
    if _LMR_WORD_RE.search(text):
        return True
    # Li-rich formula (Li1.2...) only counts when it is a Mn-containing layered oxide.
    return "li1.2" in text and "mn" in text and "o2" in text


def _parse_hex_hkl(hkl_text: str | None) -> tuple[int, int, int] | None:
    if not hkl_text:
        return None
    stripped = hkl_text.strip()
    if re.fullmatch(r"\d{3}", stripped):
        return int(stripped[0]), int(stripped[1]), int(stripped[2])
    if re.fullmatch(r"\d{4}", stripped):
        return int(stripped[0]), int(stripped[1]), int(stripped[3])
    nums = [int(tok) for tok in HKL_INT_RE.findall(stripped)]
    if len(nums) == 3:
        return nums[0], nums[1], nums[2]
    if len(nums) == 4:
        # 4-index Bravais-Miller (h k i l) -> (h, k, l)
        return nums[0], nums[1], nums[3]
    return None


def _find_peak_in_window(
    peaks: list[Peak],
    center: float,
    half_width: float,
) -> Peak | None:
    candidates = [p for p in peaks if abs(p.two_theta - center) <= half_width]
    if not candidates:
        return None
    return max(candidates, key=lambda p: p.relative_intensity)


def _find_doublet(
    peaks: list[Peak],
    low_theta: float,
    high_theta: float,
    min_split: float = 0.18,
    max_split: float = 1.4,
) -> tuple[Peak, Peak, float] | None:
    window = sorted(
        [p for p in peaks if low_theta <= p.two_theta <= high_theta],
        key=lambda p: p.two_theta,
    )
    if len(window) < 2:
        return None
    # Pick the two strongest separated peaks in the doublet window
    strongest_two = sorted(window, key=lambda p: p.relative_intensity, reverse=True)[:2]
    p1, p2 = sorted(strongest_two, key=lambda p: p.two_theta)
    split = p2.two_theta - p1.two_theta
    if min_split <= split <= max_split:
        return p1, p2, round(split, 3)
    return None


def _estimate_hexagonal_lattice(
    alignments: list[PeakAlignment],
    skip_superlattice: bool = False,
) -> dict[str, float] | None:
    rows = []
    targets = []
    for aln in alignments:
        parsed = _parse_hex_hkl(aln.hkl)
        if parsed is None or aln.observed_d_spacing <= 0:
            continue
        if skip_superlattice and parsed not in ((0, 0, 3), (0, 0, 1)):
            ref_d = aln.reference_d_spacing or aln.observed_d_spacing
            if _SUPERLATTICE_D_RANGE[0] <= ref_d <= _SUPERLATTICE_D_RANGE[1]:
                # C2/m honeycomb reflection (monoclinic hkl), not part of the R-3m host lattice
                continue
        h, k, l = parsed
        hk_term = (4.0 / 3.0) * (h * h + h * k + k * k)
        l_term = float(l * l)
        if hk_term == 0.0 and l_term == 0.0:
            continue
        rows.append([hk_term, l_term])
        targets.append(1.0 / (aln.observed_d_spacing ** 2))

    if len(rows) < 3:
        return None

    mat = np.asarray(rows, dtype=float)
    vec = np.asarray(targets, dtype=float)
    if np.linalg.matrix_rank(mat) < 2:
        return None

    coeffs, _, _, _ = np.linalg.lstsq(mat, vec, rcond=None)
    inv_a2, inv_c2 = float(coeffs[0]), float(coeffs[1])
    if inv_a2 <= 0 or inv_c2 <= 0:
        return None

    a_val = math.sqrt(1.0 / inv_a2)
    c_val = math.sqrt(1.0 / inv_c2)
    if not (2.0 <= a_val <= 6.0 and 8.0 <= c_val <= 25.0):
        return None

    return {
        "a_angstrom": round(a_val, 4),
        "c_angstrom": round(c_val, 4),
        "c_over_a": round(c_val / a_val, 4),
        "reflections_used": len(rows),
    }


# ----------------------------------------------------------------------------- shared helpers
def _aligned_observed_positions(matches: list[PhaseMatch]) -> list[float]:
    positions: list[float] = []
    for match in matches:
        positions.extend(float(aln.observed_two_theta) for aln in match.matched_peaks)
    return positions


def _near_any(value: float, positions: list[float], tol: float) -> bool:
    return any(abs(value - pos) <= tol for pos in positions)


def _interp_column(points: list[Any], xs: np.ndarray, col: int) -> np.ndarray | None:
    rows = [row for row in points if row is not None and len(row) > col]
    if len(rows) < 2:
        return None
    arr = np.asarray(rows, dtype=float)
    order = np.argsort(arr[:, 0])
    return np.interp(xs, arr[order, 0], arr[order, col])


def _local_noise_sigma(report: AnalysisReport, two_theta_values: np.ndarray) -> float | None:
    """Median 1-sigma noise over the given 2theta grid (noise_threshold_points / snr_k, then noise_sigma)."""
    meta = report.metadata or {}
    quality = meta.get("signal_quality") or {}
    snr_k = float(quality.get("snr_k") or 0.0)
    noise_points = meta.get("noise_threshold_points") or []
    if noise_points and snr_k > 0 and len(two_theta_values):
        k_sigma = _interp_column(noise_points, two_theta_values, 2)
        if k_sigma is not None:
            sigma = float(np.median(k_sigma)) / snr_k
            if sigma > 0:
                return sigma
    sigma = float(quality.get("noise_sigma") or 0.0)
    return sigma if sigma > 0 else None


def _r(value: float | None, digits: int) -> float | None:
    return None if value is None else round(float(value), digits)


# ----------------------------------------------------------------------------- LMR superlattice
def _empty_superlattice(note: str) -> dict[str, Any]:
    return {
        "detected": False,
        "peak_two_theta": None,
        "d_spacing": None,
        "i_super_over_003_pct": None,
        "snr": None,
        "peaks_two_theta": [],
        "source": None,
        "note": note,
    }


def _superlattice_blocked_positions(report: AnalysisReport) -> list[float]:
    """Observed positions explained by non-LMR impurities or masked by the user (not superlattice evidence)."""
    impurities = [
        match for match in report.impurity_phase_matches
        if not _is_lmr_text(_phase_text(match))
    ]
    blocked = _aligned_observed_positions(impurities)
    for peak in (report.metadata or {}).get("excluded_peaks") or []:
        tt = getattr(peak, "two_theta", None)
        if tt is None and isinstance(peak, dict):
            tt = peak.get("two_theta")
        if tt is not None:
            blocked.append(float(tt))
    return blocked


def _profile_window_superlattice(
    report: AnalysisReport,
    p003: Peak | None,
    wavelength: float,
    blocked: list[float],
) -> dict[str, Any] | None:
    """Weak broad 20-25 deg hump search on the raw profile (below the peak-picking threshold)."""
    points = report.raw_profile_points
    if not points or len(points) < 20:
        return None
    meta = report.metadata or {}
    arr = np.asarray(points, dtype=float)
    order = np.argsort(arr[:, 0])
    x = arr[order, 0]
    y = arr[order, 1]
    low, high = (_from_cu(v, wavelength) for v in SUPERLATTICE_PROFILE_CU_RANGE)
    mask = (x >= low) & (x <= high)
    for pos in blocked:
        mask &= np.abs(x - pos) > 0.3
    if int(mask.sum()) < 9:
        return None

    bg = None
    bg_points = meta.get("background_points") or []
    if bg_points:
        candidate = _interp_column(bg_points, x, 1)
        if candidate is not None and np.any(candidate != 0.0):
            bg = candidate
    if bg is None:
        bg = _interp_column(meta.get("noise_threshold_points") or [], x, 1)
    if bg is None:
        return None
    sigma = _local_noise_sigma(report, x[mask])
    if sigma is None:
        return None

    net = y - bg
    step = float(np.median(np.diff(x))) if len(x) > 1 else 0.02
    width = max(3, int(round(0.08 / step))) if step > 0 else 3
    if width % 2 == 0:
        width += 1
    smooth = np.convolve(net, np.ones(width) / width, mode="same")

    idx = np.nonzero(mask)[0]
    win = smooth[idx]
    k_rel = int(np.argmax(win))
    apex = int(idx[k_rel])
    max_net = float(win[k_rel])

    i003 = None
    if p003 is not None:
        near_003 = np.abs(x - p003.two_theta) <= max(0.12, 3.0 * step)
        if near_003.any():
            i003 = float(np.max(net[near_003]))
    threshold = 3.0 * sigma
    if i003 is not None and i003 > 0:
        threshold = max(threshold, 0.015 * i003)

    center_two_theta = float(x[apex])
    center_cu = _cu_equiv(center_two_theta, wavelength)
    result = {
        "max_net": max_net,
        "sigma": sigma,
        "i003": i003,
        "two_theta": center_two_theta,
        "accepted": False,
    }
    if max_net < threshold:
        return result

    # A genuine local maximum, not a window edge (e.g. the falling tail of (003)).
    margin = max(2, width // 2)
    if k_rel < margin or k_rel > len(idx) - 1 - margin:
        return result

    # >= 3 contiguous raw points >= 1.5 sigma around the apex (rejects single-channel spikes).
    lo_i = max(int(idx[0]), apex - width // 2)
    hi_i = min(int(idx[-1]), apex + width // 2)
    raw_apex = lo_i + int(np.argmax(net[lo_i:hi_i + 1]))
    level = 1.5 * sigma
    left = raw_apex
    while left - 1 >= idx[0] and net[left - 1] >= level:
        left -= 1
    right = raw_apex
    while right + 1 <= idx[-1] and net[right + 1] >= level:
        right += 1
    if net[raw_apex] < level or (right - left + 1) < 3:
        return result

    # Close to (003): require a valley between (003) and the apex so a monotonic tail is not counted.
    if center_cu < 20.5:
        valley = float(np.min(smooth[int(idx[0]):apex + 1]))
        if max_net - valley < max(sigma, 0.2 * max_net):
            return result

    result["accepted"] = True
    return result


def _detect_superlattice_feature(
    report: AnalysisReport,
    peaks: list[Peak],
    p003: Peak | None,
    is_layered_match: bool,
    is_sodium_layered: bool,
    is_lmr_match: bool,
) -> dict[str, Any]:
    """Li2MnO3-type honeycomb (C2/m) superlattice reflections at 20-25.5 deg (Cu Kalpha-equivalent)."""
    if not is_layered_match or is_sodium_layered:
        return _empty_superlattice("Not evaluated (requires a Li layered-oxide primary candidate).")
    if report.measurement_kind == "n/a":
        return _empty_superlattice("Not evaluated (no measurement).")

    wavelength = float(report.wavelength or CU_KALPHA1)
    blocked = _superlattice_blocked_positions(report)
    cu_low, cu_high = SUPERLATTICE_CU_RANGE

    # ---- Stage 1: genuinely detected peaks (detected list first so sub-matching peaks still count) ----
    candidates = report.detected_peaks or report.matching_peaks or peaks
    in_window = [
        peak for peak in candidates
        if cu_low <= _cu_equiv(peak.two_theta, wavelength) <= cu_high
        and not _near_any(peak.two_theta, blocked, 0.15)
    ]
    if in_window:
        in_window.sort(key=lambda p: p.intensity, reverse=True)
        strongest = in_window[0]
        ratio = None
        if p003 is not None and p003.intensity > 0 and strongest.intensity > 0:
            ratio = 100.0 * strongest.intensity / p003.intensity
        elif p003 is not None and p003.relative_intensity > 0:
            ratio = 100.0 * strongest.relative_intensity / p003.relative_intensity
        sigma = _local_noise_sigma(report, np.asarray([strongest.two_theta], dtype=float))
        snr = strongest.intensity / sigma if sigma else None
        d_val = two_theta_to_d_spacing(strongest.two_theta, wavelength)
        return {
            "detected": True,
            "peak_two_theta": _r(strongest.two_theta, 3),
            "d_spacing": _r(d_val, 4),
            "i_super_over_003_pct": _r(ratio, 2),
            "snr": _r(snr, 1),
            "peaks_two_theta": [round(float(p.two_theta), 3) for p in in_window],
            "source": "detected_peak",
            "note": (
                f"Honeycomb (C2/m Li2MnO3-type) superlattice reflection detected at "
                f"{strongest.two_theta:.2f} deg (d = {d_val:.3f} A"
                + (f", I/I(003) = {ratio:.1f} %" if ratio is not None else "")
                + ")."
            ),
        }

    # ---- Stage 2: weak profile hump below the peak-picking threshold ----
    profile = _profile_window_superlattice(report, p003, wavelength, blocked)
    if profile is not None and profile["accepted"]:
        i003 = profile["i003"]
        ratio = 100.0 * profile["max_net"] / i003 if i003 and i003 > 0 else None
        snr = profile["max_net"] / profile["sigma"]
        d_val = two_theta_to_d_spacing(profile["two_theta"], wavelength)
        return {
            "detected": True,
            "peak_two_theta": _r(profile["two_theta"], 3),
            "d_spacing": _r(d_val, 4),
            "i_super_over_003_pct": _r(ratio, 2),
            "snr": _r(snr, 1),
            "peaks_two_theta": [round(float(profile["two_theta"]), 3)],
            "source": "profile_window",
            "note": (
                f"Weak 20-25 deg superlattice hump at {profile['two_theta']:.2f} deg (SNR {snr:.1f}"
                + (f", I/I(003) = {ratio:.1f} %" if ratio is not None else "")
                + ") found on the profile below the peak-picking threshold."
            ),
        }

    if is_lmr_match:
        note = (
            "No clear 20-25 deg honeycomb superlattice resolved: stacking faults may broaden it below the "
            "noise floor, or Li2MnO3-type ordering is weak."
        )
    else:
        note = "No 20-25 deg honeycomb superlattice feature above the noise floor."
    return _empty_superlattice(note)


# ----------------------------------------------------------------------------- olivine LFP
def _is_olivine_text(text: str) -> bool:
    if any(tok in text for tok in _OLIVINE_EXCLUDE_TOKENS):
        return False
    return any(tok in text for tok in _OLIVINE_TOKENS)


def _olivine_text(match: PhaseMatch) -> str:
    phase = match.phase
    return " ".join(part.lower() for part in (phase.name, phase.formula or "", phase.phase_id))


def _olivine_family(text: str) -> str:
    return "fp" if any(tok in text for tok in _FP_TOKENS) else "lfp"


def _is_lmfp_text(text: str) -> bool:
    if any(tok in text for tok in _LMFP_TOKENS):
        return True
    return "mn" in text and "fe" in text and "po4" in text


def _parse_orth_hkl(hkl_text: str | None) -> tuple[int, int, int] | None:
    if not hkl_text:
        return None
    nums = [int(tok) for tok in HKL_INT_RE.findall(hkl_text)]
    if len(nums) != 3:
        stripped = hkl_text.strip()
        if re.fullmatch(r"\d{3}", stripped):
            return int(stripped[0]), int(stripped[1]), int(stripped[2])
        return None
    return nums[0], nums[1], nums[2]


def _solve_orth(rows: list[list[float]], targets: list[float]) -> tuple[float, float, float] | None:
    mat = np.asarray(rows, dtype=float)
    vec = np.asarray(targets, dtype=float)
    if len(rows) < 4 or np.linalg.matrix_rank(mat) < 3:
        return None
    coeffs, _, _, _ = np.linalg.lstsq(mat, vec, rcond=None)
    if any(float(c) <= 0 for c in coeffs):
        return None
    return tuple(math.sqrt(1.0 / float(c)) for c in coeffs)  # type: ignore[return-value]


def _estimate_orthorhombic_lattice(alignments: list[PeakAlignment]) -> dict[str, Any] | None:
    """Pnma least squares on 1/d^2 = h^2/a^2 + k^2/b^2 + l^2/c^2 (one outlier-rejection pass)."""
    best_by_obs: dict[float, tuple[PeakAlignment, tuple[int, int, int]]] = {}
    for aln in alignments:
        parsed = _parse_orth_hkl(aln.hkl)
        if parsed is None or parsed == (0, 0, 0) or aln.observed_d_spacing <= 0:
            continue
        key = round(float(aln.observed_two_theta), 3)
        prev = best_by_obs.get(key)
        # Overlapped reflections share one observed peak: keep the strongest reference reflection.
        if prev is None or aln.reference_relative_intensity > prev[0].reference_relative_intensity:
            best_by_obs[key] = (aln, parsed)

    entries = list(best_by_obs.values())
    rows = [[float(h * h), float(k * k), float(l * l)] for _, (h, k, l) in entries]
    targets = [1.0 / (aln.observed_d_spacing ** 2) for aln, _ in entries]
    solved = _solve_orth(rows, targets)
    if solved is None:
        return None

    a_val, b_val, c_val = solved
    keep = []
    for i, (aln, (h, k, l)) in enumerate(entries):
        d_calc = 1.0 / math.sqrt((h / a_val) ** 2 + (k / b_val) ** 2 + (l / c_val) ** 2)
        if abs(aln.observed_d_spacing - d_calc) / d_calc <= 0.004:
            keep.append(i)
    if 4 <= len(keep) < len(entries):
        refit = _solve_orth([rows[i] for i in keep], [targets[i] for i in keep])
        if refit is not None:
            a_val, b_val, c_val = refit
            rows = [rows[i] for i in keep]

    volume = a_val * b_val * c_val
    bounds = _OLIVINE_BOUNDS
    if not (
        bounds["a"][0] <= a_val <= bounds["a"][1]
        and bounds["b"][0] <= b_val <= bounds["b"][1]
        and bounds["c"][0] <= c_val <= bounds["c"][1]
        and bounds["v"][0] <= volume <= bounds["v"][1]
    ):
        return None
    return {
        "a_angstrom": round(float(a_val), 4),
        "b_angstrom": round(float(b_val), 4),
        "c_angstrom": round(float(c_val), 4),
        "volume_a3": round(float(volume), 2),
        "reflections_used": int(len(rows)),
    }


def _empty_lfp(note: str) -> dict[str, Any]:
    return {
        "detected": False,
        "phase_state": None,
        "is_lmfp": False,
        "two_phase_fp_detected": False,
        "i020_i200_ratio": None,
        "peak_020_two_theta": None,
        "peak_200_two_theta": None,
        "lattice": None,
        "fp_marker_peaks": [],
        "lfp_marker_peaks": [],
        "impurity_hints": [],
        "olivine_phase": None,
        "source": None,
        "note": note,
    }


def _marker_hits(
    peaks: list[Peak],
    markers: tuple[tuple[tuple[int, int, int], float, float], ...],
    wavelength: float,
    host_reference_positions: list[float],
) -> list[float]:
    hits: list[float] = []
    for _, cu_center, cu_half in markers:
        low, high = _cu_window(cu_center, cu_half, wavelength)
        window = [
            p for p in peaks
            if low <= p.two_theta <= high and not _near_any(p.two_theta, host_reference_positions, 0.10)
        ]
        if window:
            hits.append(round(float(max(window, key=lambda p: p.relative_intensity).two_theta), 3))
    return hits


def analyze_olivine_lfp(report: AnalysisReport) -> dict[str, Any]:
    """Olivine LiFePO4 / FePO4 / LMFP diagnostics: Pnma lattice, I(020)/I(200), two-phase state, impurities."""
    meta = report.metadata or {}
    if meta.get("matching_skipped_reason"):
        return _empty_lfp("Matching skipped; olivine diagnostics unavailable.")
    peaks = report.matching_peaks or report.detected_peaks
    if not peaks or not report.phase_matches:
        return _empty_lfp("No olivine (LiFePO4 / FePO4 / LMFP) candidate.")

    primary = report.phase_matches[0]
    primary_text = _olivine_text(primary)
    impurities = list(report.impurity_phase_matches)
    olivine_impurities = [m for m in impurities if _is_olivine_text(_olivine_text(m))]
    if _is_olivine_text(primary_text):
        olivine_match, source = primary, "primary"
    elif olivine_impurities:
        olivine_match, source = olivine_impurities[0], "impurity"
    else:
        return _empty_lfp("No olivine (LiFePO4 / FePO4 / LMFP) candidate.")

    wavelength = float(report.wavelength or CU_KALPHA1)
    text = _olivine_text(olivine_match)
    family = _olivine_family(text)
    is_lmfp = _is_lmfp_text(text)
    all_peaks = report.detected_peaks or report.matching_peaks

    lattice = _estimate_orthorhombic_lattice(olivine_match.matched_peaks)

    # ---- I(020)/I(200) orientation ratio ----
    p020 = None
    p200 = None
    for aln in olivine_match.matched_peaks:
        parsed = _parse_orth_hkl(aln.hkl)
        if parsed == (0, 2, 0) and p020 is None:
            p020 = _find_peak_in_window(peaks, aln.observed_two_theta, 0.15)
        elif parsed == (2, 0, 0) and p200 is None:
            p200 = _find_peak_in_window(peaks, aln.observed_two_theta, 0.15)
    windows = _OLIVINE_D_WINDOWS[family]
    if p020 is None:
        p020 = _find_peak_in_cu_window(peaks, windows[(0, 2, 0)], 0.25, wavelength)
    if p200 is None:
        p200 = _find_peak_in_cu_window(peaks, windows[(2, 0, 0)], 0.25, wavelength)
    ratio = None
    if p020 is not None and p200 is not None and p200.relative_intensity > 0:
        ratio = round(float(p020.relative_intensity / p200.relative_intensity), 3)

    # ---- two-phase LiFePO4 / FePO4 state ----
    host_refs = [float(ref.two_theta) for ref in olivine_match.phase.peaks]
    imp_texts = [_olivine_text(m) for m in olivine_impurities if m is not olivine_match]
    fp_markers: list[float] = []
    lfp_markers: list[float] = []
    two_phase = False
    if family == "lfp":
        fp_in_impurities = any(_olivine_family(t) == "fp" for t in imp_texts)
        fp_markers = _marker_hits(all_peaks, _FP_MARKERS, wavelength, host_refs)
        two_phase = fp_in_impurities or len(fp_markers) >= 2
        if two_phase:
            state = "two_phase_lfp_fp"
        elif is_lmfp:
            state = "olivine_lmfp"
        else:
            state = "pure_lfp"
    else:
        lfp_in_impurities = any(_olivine_family(t) == "lfp" for t in imp_texts)
        lfp_markers = _marker_hits(all_peaks, _LFP_MARKERS, wavelength, host_refs)
        two_phase = lfp_in_impurities or len(lfp_markers) >= 2
        state = "two_phase_lfp_fp" if two_phase else ("olivine_lmfp" if is_lmfp else "delithiated_fp")
    if source != "primary":
        state = "other_olivine"

    # ---- common synthesis impurities ----
    olivine_matches = [olivine_match] + [m for m in olivine_impurities if m is not olivine_match]
    if source == "impurity":
        olivine_matches.append(primary)
    params = meta.get("analysis_params") or {}
    tol = min(float(params.get("tolerance") or 0.25), 0.2)
    explained = _aligned_observed_positions(olivine_matches)
    free_peaks = [p for p in all_peaks if not _near_any(p.two_theta, explained, tol)]

    def _free_in(cu_low: float, cu_high: float, pool: list[Peak]) -> bool:
        low, high = _from_cu(cu_low, wavelength), _from_cu(cu_high, wavelength)
        return any(low <= p.two_theta <= high for p in pool)

    other_texts = [
        " ".join(part.lower() for part in (m.phase.name, m.phase.formula or "", m.phase.phase_id))
        for m in impurities if not _is_olivine_text(_olivine_text(m))
    ]
    hints: list[str] = []
    if any("fe2p" in t or "barringerite" in t for t in other_texts) or (
        _free_in(40.25, 41.0, free_peaks) and _free_in(43.9, 45.1, all_peaks)
    ):
        hints.append("Fe2P")
    if any("li3po4" in t or "lithiophosphate" in t for t in other_texts) or _free_in(22.3, 23.6, free_peaks):
        hints.append("Li3PO4")
    if any(
        tok in t for t in other_texts for tok in ("magnetite", "hematite", "maghemite", "fe3o4", "fe2o3")
    ):
        hints.append("Fe3O4 / Fe2O3")

    vol_txt = f", V = {lattice['volume_a3']:.1f} A^3" if lattice else ""
    ratio_txt = f", I(020)/I(200) = {ratio:.2f}" if ratio is not None else ""
    note = f"Olivine {olivine_match.phase.name} ({state}{vol_txt}{ratio_txt})."
    if two_phase:
        note += " LiFePO4/FePO4 two-phase coexistence (partial (de)lithiation)."
    if hints:
        note += f" Possible synthesis impurities: {', '.join(hints)}."

    return {
        "detected": True,
        "phase_state": state,
        "is_lmfp": bool(is_lmfp),
        "two_phase_fp_detected": bool(two_phase),
        "i020_i200_ratio": ratio,
        "peak_020_two_theta": _r(p020.two_theta, 3) if p020 else None,
        "peak_200_two_theta": _r(p200.two_theta, 3) if p200 else None,
        "lattice": lattice,
        "fp_marker_peaks": fp_markers,
        "lfp_marker_peaks": lfp_markers,
        "impurity_hints": hints,
        "olivine_phase": olivine_match.phase.name,
        "source": source,
        "note": note,
    }


# ----------------------------------------------------------------------------- layered oxide
def analyze_layered_oxide(report: AnalysisReport) -> dict[str, Any]:
    """Battery-specific diagnostics: layered oxide (I(003)/I(104), doublets, c/a, LMR superlattice) and
    olivine LFP (stored under ``"lfp"``)."""
    primary = report.phase_matches[0] if report.phase_matches else None
    wavelength = float(report.wavelength or CU_KALPHA1)
    is_layered_match = False
    is_sodium_layered = False
    is_lmr_match = False
    is_li2mno3 = False
    if primary is not None:
        name_l = primary.phase.name.lower()
        cat_l = (primary.phase.category or "").lower()
        formula_l = (primary.phase.formula or "").lower()
        text = _phase_text(primary)
        is_lmr_match = _is_lmr_text(text)
        is_li2mno3 = any(tok in text for tok in _LMR_SUBSTRING_TOKENS)
        is_layered_match = is_lmr_match or any(
            tok in name_l or tok in cat_l or tok in formula_l
            for tok in ("layered", "ncm", "nca", "licoo2", "linio2", "nacro2")
        )
        is_sodium_layered = "nacro2" in name_l or "nacro2" in formula_l

    lfp = analyze_olivine_lfp(report)
    peaks = report.matching_peaks or report.detected_peaks
    if not peaks:
        return {
            "detected": False,
            "reason": "No peaks available for diagnostics.",
            "superlattice": _empty_superlattice("No peaks available."),
            "lfp": lfp,
        }

    # Try reflection-based lookup from primary alignment first
    p003 = None
    p104 = None
    if primary is not None and is_layered_match:
        p104_candidates: list[Peak] = []
        for aln in primary.matched_peaks:
            parsed = _parse_hex_hkl(aln.hkl)
            if parsed == (0, 0, 3) or (is_li2mno3 and parsed == (0, 0, 1)):
                p003 = _find_peak_in_window(peaks, aln.observed_two_theta, 0.15) or p003
            elif parsed == (1, 0, 4) or (is_li2mno3 and parsed in ((1, 3, 1), (2, 0, -2))):
                found = _find_peak_in_window(peaks, aln.observed_two_theta, 0.15)
                if found is not None:
                    p104_candidates.append(found)
        if p104_candidates:
            p104 = max(p104_candidates, key=lambda p: p.relative_intensity)

    # Geometric window fallback (Cu Kalpha windows converted to the measurement wavelength via d-spacing)
    if p003 is None:
        if is_sodium_layered:
            p003 = _find_peak_in_cu_window(peaks, 16.6, 0.8, wavelength)
        else:
            p003 = _find_peak_in_cu_window(peaks, 18.7, 0.9, wavelength)
    if p104 is None:
        if is_sodium_layered:
            p104 = _find_peak_in_cu_window(peaks, 41.7, 0.9, wavelength)
        else:
            p104 = _find_peak_in_cu_window(peaks, 44.5, 0.9, wavelength)

    i003_i104_ratio = None
    cation_mixing_note = "Unavailable (both (003) and (104) reflections required)."
    if p003 is not None and p104 is not None and p104.relative_intensity > 0:
        i003_i104_ratio = round(float(p003.relative_intensity / p104.relative_intensity), 3)
        if is_sodium_layered:
            cation_mixing_note = (
                f"O3-NaCrO2 (003)/(104) intensity ratio = {i003_i104_ratio:.2f} "
                "(tracks c-axis texture / interlayer stacking)."
            )
        elif i003_i104_ratio >= 1.2:
            cation_mixing_note = (
                f"I(003)/I(104) = {i003_i104_ratio:.2f} (>= 1.20): Low Li+/Ni2+ cation mixing, "
                "well-ordered layered R-3m structure."
            )
        else:
            cation_mixing_note = (
                f"I(003)/I(104) = {i003_i104_ratio:.2f} (< 1.20): Elevated Li+/Ni2+ cation mixing "
                "or preferred orientation risk."
            )

    def _doublet(cu_low: float, cu_high: float) -> tuple[Peak, Peak, float] | None:
        return _find_doublet(peaks, _from_cu(cu_low, wavelength), _from_cu(cu_high, wavelength))

    doublet_006_102 = _doublet(37.2, 39.6) if not is_sodium_layered else None
    doublet_108_110 = _doublet(63.5, 66.2) if not is_sodium_layered else _doublet(61.5, 63.8)

    lattice = None
    if primary is not None and is_layered_match and not is_li2mno3:
        # Pure monoclinic Li2MnO3 cards are not fitted in the hexagonal setting; mixed LMR cards drop
        # their C2/m superlattice reflections and fit the R-3m host only.
        lattice = _estimate_hexagonal_lattice(primary.matched_peaks, skip_superlattice=is_lmr_match)

    # An olivine primary can place FePO4 (200) / LFP (321) inside the generic (003)/(104) windows.
    olivine_primary = bool(lfp.get("detected")) and lfp.get("source") == "primary"
    detected = bool(is_layered_match or (p003 is not None and p104 is not None and not olivine_primary))
    superlattice = _detect_superlattice_feature(
        report, peaks, p003, is_layered_match, is_sodium_layered, is_lmr_match
    )
    return {
        "detected": detected,
        "is_layered_match": is_layered_match,
        "is_sodium_layered": is_sodium_layered,
        "is_lmr_match": bool(is_lmr_match),
        "is_li2mno3": bool(is_li2mno3),
        "peak_003_two_theta": _r(p003.two_theta, 3) if p003 else None,
        "peak_104_two_theta": _r(p104.two_theta, 3) if p104 else None,
        "i003_i104_ratio": i003_i104_ratio,
        "cation_mixing_note": cation_mixing_note,
        "doublet_006_102_split_deg": _r(doublet_006_102[2], 3) if doublet_006_102 else None,
        "doublet_108_110_split_deg": _r(doublet_108_110[2], 3) if doublet_108_110 else None,
        "lattice": lattice,
        "superlattice": superlattice,
        "lfp": lfp,
    }


def compare_reports(
    reports: list[AnalysisReport],
    labels: list[str],
    match_tolerance: float = 0.65,
) -> dict[str, Any]:
    """Compare peak shifts and layered-oxide metrics across 2+ XRD measurements."""
    if len(reports) < 2:
        return {"shift_rows": [], "metric_rows": []}

    ref_report = reports[0]
    ref_label = labels[0]
    ref_primary = ref_report.phase_matches[0] if ref_report.phase_matches else None
    hkl_by_theta: dict[float, str] = {}
    if ref_primary is not None:
        for aln in ref_primary.matched_peaks:
            if aln.hkl:
                hkl_by_theta[round(aln.observed_two_theta, 2)] = aln.hkl

    shift_rows: list[dict[str, Any]] = []
    for ref_peak in ref_report.matching_peaks:
        ref_hkl = hkl_by_theta.get(round(ref_peak.two_theta, 2), "-")
        for comp_report, comp_label in zip(reports[1:], labels[1:]):
            candidates = [
                p for p in comp_report.matching_peaks
                if abs(p.two_theta - ref_peak.two_theta) <= match_tolerance
            ]
            if not candidates:
                shift_rows.append(
                    {
                        "Sample": comp_label,
                        "Ref 2theta (deg)": round(ref_peak.two_theta, 3),
                        "hkl": ref_hkl,
                        "Sample 2theta (deg)": None,
                        "Delta 2theta (deg)": None,
                        "Delta d (A)": None,
                        "Rel.I Change (%)": None,
                        "Status": f"Not matched vs {ref_label}",
                    }
                )
                continue

            best = min(candidates, key=lambda p: abs(p.two_theta - ref_peak.two_theta))
            delta_2theta = round(best.two_theta - ref_peak.two_theta, 4)
            delta_d = round(best.d_spacing - ref_peak.d_spacing, 5)
            rel_i_delta = round(best.relative_intensity - ref_peak.relative_intensity, 1)
            shift_rows.append(
                {
                    "Sample": comp_label,
                    "Ref 2theta (deg)": round(ref_peak.two_theta, 3),
                    "hkl": ref_hkl,
                    "Sample 2theta (deg)": round(best.two_theta, 3),
                    "Delta 2theta (deg)": delta_2theta,
                    "Delta d (A)": delta_d,
                    "Rel.I Change (%)": rel_i_delta,
                    "Status": "Shifted" if abs(delta_2theta) >= 0.04 else "Aligned",
                }
            )

    metric_rows: list[dict[str, Any]] = []
    for rep, lbl in zip(reports, labels):
        diag = rep.metadata.get("battery_diagnostics") or analyze_layered_oxide(rep)
        lat = diag.get("lattice") or {}
        fwhm_rows = rep.metadata.get("peak_fwhm_metrics") or []
        avg_fwhm = (
            round(sum(r["fwhm_deg"] for r in fwhm_rows) / len(fwhm_rows), 4)
            if fwhm_rows
            else None
        )
        sizes = [r["crystallite_size_nm"] for r in fwhm_rows if r.get("crystallite_size_nm") is not None]
        avg_size = round(sum(sizes) / len(sizes), 1) if sizes else None
        primary_name = rep.phase_matches[0].phase.name if rep.phase_matches else "No Match"
        metric_rows.append(
            {
                "Sample": lbl,
                "Primary Candidate": primary_name,
                "I(003)/I(104)": diag.get("i003_i104_ratio"),
                "a (A)": lat.get("a_angstrom"),
                "c (A)": lat.get("c_angstrom"),
                "c/a": lat.get("c_over_a"),
                "Mean FWHM (deg)": avg_fwhm,
                "Mean Scherrer D (nm)": avg_size,
            }
        )

    return {"shift_rows": shift_rows, "metric_rows": metric_rows}
