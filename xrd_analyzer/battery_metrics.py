from __future__ import annotations

import math
import re
from typing import Any

import numpy as np

from .models import AnalysisReport, Peak, PeakAlignment


HKL_INT_RE = re.compile(r"[-+]?\d+")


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


def _estimate_hexagonal_lattice(alignments: list[PeakAlignment]) -> dict[str, float] | None:
    rows = []
    targets = []
    for aln in alignments:
        parsed = _parse_hex_hkl(aln.hkl)
        if parsed is None or aln.observed_d_spacing <= 0:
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


def analyze_layered_oxide(report: AnalysisReport) -> dict[str, Any]:
    """Compute battery-specific layered oxide diagnostics (I(003)/I(104), doublets, c/a)."""
    primary = report.phase_matches[0] if report.phase_matches else None
    is_layered_match = False
    is_sodium_layered = False
    if primary is not None:
        name_l = primary.phase.name.lower()
        cat_l = (primary.phase.category or "").lower()
        formula_l = (primary.phase.formula or "").lower()
        is_layered_match = any(
            tok in name_l or tok in cat_l or tok in formula_l
            for tok in ("layered", "ncm", "nca", "licoo2", "linio2", "nacro2")
        )
        is_sodium_layered = "nacro2" in name_l or "nacro2" in formula_l

    peaks = report.matching_peaks or report.detected_peaks
    if not peaks:
        return {"detected": False, "reason": "No peaks available for diagnostics."}

    # Try reflection-based lookup from primary alignment first
    p003 = None
    p104 = None
    if primary is not None and is_layered_match:
        for aln in primary.matched_peaks:
            parsed = _parse_hex_hkl(aln.hkl)
            if parsed == (0, 0, 3):
                p003 = _find_peak_in_window(peaks, aln.observed_two_theta, 0.15)
            elif parsed == (1, 0, 4):
                p104 = _find_peak_in_window(peaks, aln.observed_two_theta, 0.15)

    # Geometric window fallback for Cu Kalpha (or converted wavelength via d-spacing)
    if p003 is None:
        if is_sodium_layered:
            p003 = _find_peak_in_window(peaks, 16.6, 0.8)
        else:
            p003 = _find_peak_in_window(peaks, 18.7, 0.9)
    if p104 is None:
        if is_sodium_layered:
            p104 = _find_peak_in_window(peaks, 41.7, 0.9)
        else:
            p104 = _find_peak_in_window(peaks, 44.5, 0.9)

    i003_i104_ratio = None
    cation_mixing_note = "Unavailable (both (003) and (104) reflections required)."
    if p003 is not None and p104 is not None and p104.relative_intensity > 0:
        i003_i104_ratio = round(p003.relative_intensity / p104.relative_intensity, 3)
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

    doublet_006_102 = _find_doublet(peaks, 37.2, 39.6) if not is_sodium_layered else None
    doublet_108_110 = _find_doublet(peaks, 63.5, 66.2) if not is_sodium_layered else _find_doublet(peaks, 61.5, 63.8)

    lattice = None
    if primary is not None and is_layered_match:
        lattice = _estimate_hexagonal_lattice(primary.matched_peaks)

    detected = bool(is_layered_match or (p003 is not None and p104 is not None))
    return {
        "detected": detected,
        "is_layered_match": is_layered_match,
        "is_sodium_layered": is_sodium_layered,
        "peak_003_two_theta": round(p003.two_theta, 3) if p003 else None,
        "peak_104_two_theta": round(p104.two_theta, 3) if p104 else None,
        "i003_i104_ratio": i003_i104_ratio,
        "cation_mixing_note": cation_mixing_note,
        "doublet_006_102_split_deg": doublet_006_102[2] if doublet_006_102 else None,
        "doublet_108_110_split_deg": doublet_108_110[2] if doublet_108_110 else None,
        "lattice": lattice,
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
