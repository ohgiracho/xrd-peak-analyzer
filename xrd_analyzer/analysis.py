from __future__ import annotations

from datetime import datetime, timezone
import inspect
from pathlib import Path
from typing import Any, Callable, Iterable

from .battery_metrics import analyze_layered_oxide
from .matching import build_peak_interpretations, rank_impurity_phases, rank_phases
from .models import AnalysisReport, Measurement, Peak, PeakAlignment, Phase, PhaseMatch
from .parser import parse_txt_content, parse_txt_file
from .peak_detection import (
    compute_peak_fwhm_and_scherrer,
    detect_peaks_with_diagnostics,
    select_peaks_for_matching,
)
from .reference_db import (
    extract_elements,
    is_exotic_ambient_unlikely,
    load_reference_library,
)
from .signal_quality import REGIME_AMORPHOUS, REGIME_LOW, SignalQuality


COMPLETENESS_MODES = ("strict", "balanced", "relaxed")
DEFAULT_COMPLETENESS_MODE = "strict"
MAJOR_REFERENCE_INTENSITY = 20.0
MAX_IMPURITY_CANDIDATES = 5
DEFAULT_SNR_K = 3.0
DEFAULT_BG_W_HALF_DEG = 1.25

MATCHING_SKIPPED_AMORPHOUS = "amorphous"
MATCHING_SKIPPED_NO_PEAKS = "no_peaks_above_noise"

NoiseCurve = tuple[list[float], list[float]]


def _accepts_kwarg(func: Callable[..., Any], name: str) -> bool:
    try:
        return name in inspect.signature(func).parameters
    except (TypeError, ValueError):
        return False


def _noise_curve_kwargs(func: Callable[..., Any], curve: NoiseCurve | None) -> dict[str, Any]:
    """``{"noise_threshold_curve": curve}`` only when ``func`` supports SNR-aware completeness."""
    if curve is None or not _accepts_kwarg(func, "noise_threshold_curve"):
        return {}
    return {"noise_threshold_curve": curve}


def _rescale_noise_curve(curve: NoiseCurve | None, factor: float) -> NoiseCurve | None:
    """Re-express a %-of-strongest-peak noise floor after the peaks were re-normalized.

    ``factor`` = 100 / (old relative intensity of the new 100 % peak).
    """
    if curve is None or factor <= 0 or abs(factor - 1.0) < 1e-12:
        return curve
    grid, floor = curve
    return (list(grid), [float(v) * factor for v in floor])


def _normalize_completeness_mode(mode: str | None) -> str:
    if mode is None:
        return DEFAULT_COMPLETENESS_MODE
    normalized = str(mode).strip().lower()
    if normalized not in COMPLETENESS_MODES:
        raise ValueError(
            f"Unsupported completeness_mode '{mode}'. Choose one of: {', '.join(COMPLETENESS_MODES)}."
        )
    return normalized


def _passes_completeness_gate(phase_match: PhaseMatch, mode: str, experimental_peak_count: int) -> bool:
    """Reference-first gate: major in-range reference peaks of a candidate must be present.

    ``matched_peaks`` + ``overlapped_primary_peaks`` both count as "present" (the latter only exists
    for Stage-2 impurity matches whose peak hides under an already-assigned primary peak).
    ``experimental_peak_count`` is reserved for count-aware rules; single-peak noise for Stage 2 is
    handled by ``_is_reliable_impurity_match``.
    """
    if mode == "relaxed":
        return True
    if phase_match.in_range_ref_count == 0:
        return False

    covered_ref_count = len(phase_match.matched_peaks) + len(phase_match.overlapped_primary_peaks)
    covered_ratio = covered_ref_count / phase_match.in_range_ref_count
    total = phase_match.major_ref_total
    matched = phase_match.major_ref_matched

    if mode == "strict":
        if not phase_match.strongest_ref_matched:
            return False
        if phase_match.coverage < 0.60:
            return False
        if total >= 4 and matched / total < 0.75:
            return False
        if total == 3 and matched < 2:
            return False
        if total == 2 and not (matched == 2 or (matched == 1 and phase_match.coverage >= 0.70)):
            return False
        if total == 1 and matched != 1:
            return False
        if phase_match.in_range_ref_count >= 8 and covered_ratio < 0.35:
            return False
        return True

    # balanced
    if not phase_match.strongest_ref_matched:
        return False
    if phase_match.coverage < 0.45:
        return False
    if total >= 3 and matched / total < 0.55:
        return False
    if phase_match.in_range_ref_count >= 10 and covered_ratio < 0.25:
        return False
    return True


def _phase_identity(phase: Phase) -> tuple[str, str]:
    return (phase.name.strip().lower(), (phase.formula or "").strip().lower())


def _deduplicate_phase_matches(matches: list[PhaseMatch]) -> list[PhaseMatch]:
    """Keep the best-scoring card per (name, formula) so duplicate DB cards don't eat top-N slots."""
    best: dict[tuple[str, str], PhaseMatch] = {}
    order: list[tuple[str, str]] = []
    for match in matches:
        key = _phase_identity(match.phase)
        if key not in best:
            best[key] = match
            order.append(key)
        elif match.score > best[key].score:
            best[key] = match
    return [best[key] for key in order]


def _compute_obs_range(
    measurement: Measurement,
    matching_peaks: list[Peak],
    tolerance: float,
) -> tuple[float, float]:
    """Measured 2theta window: full profile span, or listed peaks padded by max(2 deg, tolerance)."""
    if measurement.kind == "profile" and measurement.raw_points:
        xs = [pt[0] for pt in measurement.raw_points]
        return (min(xs), max(xs))
    positions = [peak.two_theta for peak in (measurement.peaks or matching_peaks)]
    if not positions:
        positions = [peak.two_theta for peak in matching_peaks]
    pad = max(2.0, tolerance)
    return (min(positions) - pad, max(positions) + pad)


def _renormalize_peaks(peaks: list[Peak]) -> list[Peak]:
    """Copies of ``peaks`` with the strongest one re-normalized to 100 % (raw intensity kept)."""
    if not peaks:
        return []
    max_i = max(peak.intensity for peak in peaks)
    if max_i <= 0:
        return list(peaks)
    return [
        Peak(
            two_theta=peak.two_theta,
            intensity=peak.intensity,
            relative_intensity=round(peak.intensity / max_i * 100.0, 2),
            d_spacing=peak.d_spacing,
            source=peak.source,
        )
        for peak in peaks
    ]


def _is_reliable_impurity_match(phase_match: PhaseMatch, residual_count: int) -> bool:
    residual_hits = len(phase_match.matched_peaks)
    if residual_hits < 1 or phase_match.score < 0.25:
        return False
    if residual_count >= 2:
        if residual_hits >= 2:
            return True
        return (
            phase_match.major_ref_total <= 2
            and phase_match.strongest_ref_matched
            and phase_match.coverage >= 0.65
            and len(phase_match.overlapped_primary_peaks) >= 1
        )
    # Exactly one residual peak: only an otherwise-complete phase may claim it.
    return (
        phase_match.strongest_ref_matched
        and phase_match.coverage >= 0.65
        and phase_match.major_ref_matched >= max(1, phase_match.major_ref_total - 1)
    )


def _unique_by_phase_id(matches: Iterable[PhaseMatch]) -> list[PhaseMatch]:
    seen: set[str] = set()
    unique: list[PhaseMatch] = []
    for match in matches:
        if match.phase.phase_id in seen:
            continue
        seen.add(match.phase.phase_id)
        unique.append(match)
    return unique


def _is_reliable_phase_match(phase_match: PhaseMatch, experimental_peak_count: int) -> bool:
    matched_peak_count = len(phase_match.matched_peaks)
    if matched_peak_count == 0:
        return False

    if experimental_peak_count <= 2:
        return phase_match.score >= 0.70 and phase_match.coverage >= 0.55

    if matched_peak_count < 2:
        return False
    if matched_peak_count == 2 and phase_match.score < 0.30:
        return False
    if phase_match.score < 0.18:
        return False
    return True


def _alignment_positions(phase_match: PhaseMatch) -> list[float]:
    return [alignment.observed_two_theta for alignment in phase_match.matched_peaks]


def _is_close_to_any(two_theta: float, values: list[float], tolerance: float) -> bool:
    return any(abs(two_theta - value) <= tolerance for value in values)


def _unique_alignments_against_primary(
    candidate: PhaseMatch,
    primary: PhaseMatch | None,
    tolerance: float,
) -> list[PeakAlignment]:
    if primary is None:
        return list(candidate.matched_peaks)

    primary_positions = _alignment_positions(primary)
    return [
        alignment
        for alignment in candidate.matched_peaks
        if not _is_close_to_any(alignment.observed_two_theta, primary_positions, tolerance)
    ]


def _select_impurity_matches(
    phase_matches: list[PhaseMatch],
    primary: PhaseMatch | None,
    tolerance: float,
    max_impurity_count: int = 4,
) -> list[PhaseMatch]:
    impurities: list[PhaseMatch] = []

    for candidate in phase_matches[1:]:
        unique_alignments = _unique_alignments_against_primary(candidate, primary, tolerance)
        if len(unique_alignments) >= 2 or (
            len(unique_alignments) >= 1 and candidate.coverage >= 0.45
        ):
            impurities.append(candidate)
        if len(impurities) >= max_impurity_count:
            break

    return impurities


def _collect_supported_positions(
    primary: PhaseMatch | None,
    impurity_matches: list[PhaseMatch],
) -> list[float]:
    supported_positions: list[float] = []
    if primary is not None:
        supported_positions.extend(_alignment_positions(primary))
    for impurity_match in impurity_matches:
        supported_positions.extend(_alignment_positions(impurity_match))
    return supported_positions


def _select_unexplained_peaks(
    matching_peaks: list[Peak],
    supported_positions: list[float],
    tolerance: float,
    limit: int = 8,
) -> list[Peak]:
    unexplained = [
        peak
        for peak in matching_peaks
        if not _is_close_to_any(peak.two_theta, supported_positions, tolerance)
    ]
    unexplained.sort(key=lambda peak: peak.relative_intensity, reverse=True)
    return unexplained[:limit]


def _normalize_elements(elements: Iterable[str] | None) -> set[str]:
    if not elements:
        return set()
    return {el.strip() for el in elements if el and el.strip()}


def _filter_phases(
    phases: list[Phase],
    required_elements: set[str],
    allowed_elements: set[str],
    excluded_elements: set[str],
    exclude_exotic_high_pressure: bool,
) -> list[Phase]:
    filtered: list[Phase] = []
    for phase in phases:
        if exclude_exotic_high_pressure and is_exotic_ambient_unlikely(phase):
            continue

        if required_elements or allowed_elements or excluded_elements:
            els = getattr(phase, "elements", None) or extract_elements(phase.formula, phase.name)
            if not els:
                continue
            if required_elements and not required_elements.issubset(els):
                continue
            # Required elements are implicitly allowed: Required={Li} + Allowed={Ni,Co,Mn,O}
            # must keep LiNiO2 even if the user never ticked Li into the allowed list.
            effective_allowed = allowed_elements | required_elements
            if allowed_elements and not els.issubset(effective_allowed):
                continue
            if excluded_elements and (els & excluded_elements):
                continue

        filtered.append(phase)
    return filtered


DEFAULT_MASK_TOLERANCE_FLOOR = 0.30


def _normalize_excluded_positions(positions: Iterable[float] | None) -> list[float]:
    return sorted({round(float(value), 4) for value in (positions or ())})


def _mask_peaks(
    peaks: list[Peak],
    excluded_positions: list[float],
    mask_tolerance: float,
) -> tuple[list[Peak], list[Peak]]:
    """Split ``peaks`` into (active, excluded) and re-normalize the active ones to 100 %.

    A peak is excluded when it lies within ``mask_tolerance`` degrees of any masked position.
    The strongest remaining peak becomes 100 % so downstream thresholds and intensity-weighted
    scores behave as if the known substrate/carbon reflections were never in the pattern.
    """
    if not excluded_positions:
        return list(peaks), []

    excluded: list[Peak] = []
    active: list[Peak] = []
    for peak in peaks:
        if any(abs(peak.two_theta - pos) <= mask_tolerance for pos in excluded_positions):
            excluded.append(peak)
        else:
            active.append(peak)

    return _renormalize_peaks(active), excluded


def _execute_analysis_pipeline(
    measurement: Measurement,
    input_label: str,
    reference_path: Path,
    wavelength: float,
    min_relative_intensity: float,
    min_separation: float,
    tolerance: float,
    top_phase_count: int,
    min_prominence: float,
    max_peak_count: int,
    library_scope: str,
    required_elements: Iterable[str] | None,
    allowed_elements: Iterable[str] | None,
    excluded_elements: Iterable[str] | None,
    subtract_background: bool,
    exclude_exotic_high_pressure: bool,
    exclude_jade_exports: bool,
    scherrer_k: float,
    instrumental_fwhm_deg: float,
    excluded_peak_positions: Iterable[float] | None = None,
    excluded_peak_tolerance: float | None = None,
    completeness_mode: str = DEFAULT_COMPLETENESS_MODE,
    selected_primary_phase_id: str | None = None,
    snr_k: float = DEFAULT_SNR_K,
    bg_w_half_deg: float = DEFAULT_BG_W_HALF_DEG,
    force_match_amorphous: bool = False,
) -> AnalysisReport:
    completeness_mode = _normalize_completeness_mode(completeness_mode)
    snr_k = float(snr_k)
    bg_w_half_deg = float(bg_w_half_deg)
    force_match_amorphous = bool(force_match_amorphous)
    is_profile = measurement.kind == "profile"

    background_values: list[float] = []
    noise_curve: NoiseCurve | None = None
    if is_profile:
        diag = detect_peaks_with_diagnostics(
            raw_points=measurement.raw_points,
            wavelength=wavelength,
            min_relative_intensity=min_relative_intensity,
            min_prominence=min_prominence,
            subtract_background=subtract_background,
            snr_k=snr_k,
            bg_w_half_deg=bg_w_half_deg,
            instrumental_fwhm_deg=instrumental_fwhm_deg,
        )
        background_values = list(diag.background)
        detected_peaks = list(diag.peaks)
        quality = diag.quality or SignalQuality.not_applicable(snr_k=snr_k, bg_w_half_deg=bg_w_half_deg)
        quality_dict = quality.to_dict()
        rejected_noise = diag.rejected_dicts()
        noise_points = [[float(v) for v in row] for row in diag.noise_threshold_points]
        noise_curve = diag.rel_pct_floor_curve
    else:
        detected_peaks = [
            peak for peak in measurement.peaks if peak.relative_intensity >= min_relative_intensity
        ]
        quality_dict = SignalQuality.not_applicable(snr_k=snr_k, bg_w_half_deg=bg_w_half_deg).to_dict()
        rejected_noise = []
        noise_points = []
    regime = str(quality_dict.get("crystallinity_regime"))

    # ---- Peak masking: drop known substrate / carbon reflections before phase matching ----
    excl_positions = _normalize_excluded_positions(excluded_peak_positions)
    mask_tol = (
        float(excluded_peak_tolerance)
        if excluded_peak_tolerance is not None
        else max(tolerance, DEFAULT_MASK_TOLERANCE_FLOOR)
    )
    active_peaks, excluded_peaks = _mask_peaks(detected_peaks, excl_positions, mask_tol)
    if excluded_peaks and not active_peaks:
        raise ValueError(
            "All detected peaks were excluded by peak masking. "
            "Restore one or more peaks to run phase matching."
        )

    matching_peaks = select_peaks_for_matching(
        peaks=active_peaks,
        min_relative_intensity=min_relative_intensity,
        min_prominence=min_prominence,
        min_separation=min_separation,
        max_peak_count=max_peak_count,
    )

    # Masking re-normalizes the strongest remaining peak to 100 %; keep the noise floor in that scale.
    if excluded_peaks and active_peaks and noise_curve is not None:
        top_active = max(active_peaks, key=lambda peak: peak.intensity)
        original_rel = next(
            (peak.relative_intensity for peak in detected_peaks if peak.two_theta == top_active.two_theta),
            0.0,
        )
        if original_rel > 0:
            noise_curve = _rescale_noise_curve(noise_curve, 100.0 / original_rel)

    req_set = _normalize_elements(required_elements)
    allow_set = _normalize_elements(allowed_elements)
    excl_set = _normalize_elements(excluded_elements)
    analysis_params = {
        "wavelength": wavelength,
        "min_relative_intensity": min_relative_intensity,
        "min_prominence": min_prominence,
        "min_separation": min_separation,
        "tolerance": tolerance,
        "top_phase_count": top_phase_count,
        "max_peak_count": max_peak_count,
        "library_scope": library_scope,
        "subtract_background": subtract_background,
        "exclude_exotic_high_pressure": exclude_exotic_high_pressure,
        "required_elements": sorted(req_set),
        "allowed_elements": sorted(allow_set),
        "excluded_elements": sorted(excl_set),
        "scherrer_k": scherrer_k,
        "instrumental_fwhm_deg": instrumental_fwhm_deg,
        "excluded_peak_positions": excl_positions,
        "excluded_peak_tolerance": mask_tol,
        "completeness_mode": completeness_mode,
        "major_reference_intensity": MAJOR_REFERENCE_INTENSITY,
        "selected_primary_phase_id": selected_primary_phase_id,
        "snr_k": snr_k,
        "bg_w_half_deg": bg_w_half_deg,
        "force_match_amorphous": force_match_amorphous,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    warnings = _input_warnings(measurement, detected_peaks, excluded_peaks, excl_positions)
    signal_metadata = {
        "signal_quality": quality_dict,
        "rejected_noise_peaks": rejected_noise,
        "noise_threshold_points": noise_points,
    }

    # ---- Amorphous / noise-only profile: report diagnostics, never force mineral hits ----
    skip_amorphous = regime == REGIME_AMORPHOUS and not force_match_amorphous
    if is_profile and (skip_amorphous or not matching_peaks):
        skipped_reason = MATCHING_SKIPPED_NO_PEAKS if not matching_peaks else MATCHING_SKIPPED_AMORPHOUS
        warnings.append(_skipped_matching_warning(skipped_reason, quality_dict, snr_k))
        if len(matching_peaks) < len(active_peaks) and matching_peaks:
            warnings.append(
                f"Only the {len(matching_peaks)} strongest separated peaks were used for matching."
            )
        fwhm_metrics = (
            compute_peak_fwhm_and_scherrer(
                raw_points=measurement.raw_points,
                peaks=matching_peaks,
                wavelength=wavelength,
                background=background_values if background_values else None,
                scherrer_k=scherrer_k,
                instrumental_fwhm_deg=instrumental_fwhm_deg,
            )
            if matching_peaks
            else []
        )
        obs_range = _compute_obs_range(measurement, matching_peaks, tolerance)
        return _build_report(
            measurement=measurement,
            input_label=input_label,
            wavelength=wavelength,
            detected_peaks=detected_peaks,
            matching_peaks=matching_peaks,
            phase_matches=[],
            peak_interpretations=[],
            impurity_phase_matches=[],
            unexplained_peaks=[],
            metadata={
                "reference_library_path": str(reference_path),
                "reference_source_files": [],
                "reference_phase_count_total": None,
                "reference_phase_count": None,
                "matching_peak_count": len(matching_peaks),
                "analysis_params": analysis_params,
                "background_points": _background_points(measurement, background_values),
                "peak_fwhm_metrics": fwhm_metrics,
                "excluded_peaks": excluded_peaks,
                "warnings": warnings,
                "obs_range": [round(obs_range[0], 3), round(obs_range[1], 3)],
                "completeness_mode": completeness_mode,
                "completeness_rejected_count": 0,
                "impurity_completeness_rejected_count": 0,
                "selected_primary_phase_id": None,
                "residual_peaks": [],
                **signal_metadata,
                "matching_skipped_reason": skipped_reason,
            },
            battery_diagnostics={"detected": False},
        )

    if not matching_peaks:
        raise ValueError("No peaks satisfied the matching threshold.")

    all_phases, source_paths = load_reference_library(
        path=reference_path,
        wavelength=wavelength,
        scope=library_scope,
        exclude_jade_exports=exclude_jade_exports,
    )

    phases = _filter_phases(
        phases=all_phases,
        required_elements=req_set,
        allowed_elements=allow_set,
        excluded_elements=excl_set,
        exclude_exotic_high_pressure=exclude_exotic_high_pressure,
    )
    if not phases:
        raise ValueError(
            "No reference phases remained after applying element/scope filters. "
            "Try relaxing the element filter or switching to Full DB."
        )

    obs_range = _compute_obs_range(measurement, matching_peaks, tolerance)

    # ---- Stage 1: primary candidates (reference-first completeness gate) ----
    raw_phase_matches = rank_phases(
        experimental_peaks=matching_peaks,
        phases=phases,
        tolerance=tolerance,
        min_relative_intensity=min_relative_intensity,
        obs_range=obs_range,
        major_reference_intensity=MAJOR_REFERENCE_INTENSITY,
        **_noise_curve_kwargs(rank_phases, noise_curve),
    )
    reliable_raw = [
        phase_match
        for phase_match in raw_phase_matches
        if _is_reliable_phase_match(phase_match, experimental_peak_count=len(matching_peaks))
    ]
    gated_matches = [
        phase_match
        for phase_match in reliable_raw
        if _passes_completeness_gate(
            phase_match, mode=completeness_mode, experimental_peak_count=len(matching_peaks)
        )
    ]
    completeness_rejected_count = len(reliable_raw) - len(gated_matches)
    phase_matches = _deduplicate_phase_matches(gated_matches)
    shown_phase_matches = phase_matches[:top_phase_count]

    active_primary: PhaseMatch | None = None
    if selected_primary_phase_id:
        active_primary = next(
            (pm for pm in shown_phase_matches if pm.phase.phase_id == selected_primary_phase_id),
            None,
        )
    if active_primary is None and phase_matches:
        active_primary = phase_matches[0]
    active_primary_id = active_primary.phase.phase_id if active_primary else None

    # ---- Stage 2: impurity search on the residual (primary-subtracted) peaks only ----
    primary_obs_positions = _alignment_positions(active_primary) if active_primary else []
    if active_primary is not None:
        residual_peaks = [
            peak
            for peak in matching_peaks
            if not _is_close_to_any(peak.two_theta, primary_obs_positions, tolerance)
        ]
    else:
        residual_peaks = list(matching_peaks)

    impurity_phase_matches: list[PhaseMatch] = []
    impurity_completeness_rejected_count = 0
    if active_primary is not None and residual_peaks:
        norm_residual_peaks = _renormalize_peaks(residual_peaks)
        # Residual peaks are re-normalized to their own strongest = 100 %; rescale the floor too.
        max_residual_rel = max(peak.relative_intensity for peak in residual_peaks)
        residual_noise_curve = (
            _rescale_noise_curve(noise_curve, 100.0 / max_residual_rel) if max_residual_rel > 0 else None
        )
        primary_identity = _phase_identity(active_primary.phase)
        impurity_pool = [
            phase
            for phase in phases
            if phase.phase_id != active_primary_id and _phase_identity(phase) != primary_identity
        ]
        raw_impurity_matches = rank_impurity_phases(
            residual_peaks=norm_residual_peaks,
            all_observed_peaks=matching_peaks,
            primary_positions=primary_obs_positions,
            phases=impurity_pool,
            tolerance=tolerance,
            min_relative_intensity=min_relative_intensity,
            obs_range=obs_range,
            major_reference_intensity=MAJOR_REFERENCE_INTENSITY,
            **_noise_curve_kwargs(rank_impurity_phases, residual_noise_curve),
        )
        reliable_impurities = [
            match
            for match in raw_impurity_matches
            if _is_reliable_impurity_match(match, residual_count=len(norm_residual_peaks))
        ]
        gated_impurities = [
            match
            for match in reliable_impurities
            if _passes_completeness_gate(
                match, mode=completeness_mode, experimental_peak_count=len(norm_residual_peaks)
            )
        ]
        impurity_completeness_rejected_count = len(reliable_impurities) - len(gated_impurities)
        impurity_phase_matches = _deduplicate_phase_matches(gated_impurities)[:MAX_IMPURITY_CANDIDATES]

    supported_positions = _collect_supported_positions(
        primary=active_primary,
        impurity_matches=impurity_phase_matches,
    )
    unexplained_peaks = _select_unexplained_peaks(
        matching_peaks=matching_peaks,
        supported_positions=supported_positions,
        tolerance=tolerance,
    )

    # Peak hints: gate-passing primary + impurity candidates first, then raw nearest candidates.
    priority_matches = _unique_by_phase_id(
        ([active_primary] if active_primary else []) + shown_phase_matches + impurity_phase_matches
    )
    interpretation_pool = _unique_by_phase_id(priority_matches + raw_phase_matches)
    interpretation_phase_count = min(
        max(top_phase_count, 25, len(priority_matches)), len(interpretation_pool)
    )
    peak_interpretations = build_peak_interpretations(
        experimental_peaks=matching_peaks,
        phase_matches=interpretation_pool,
        top_phase_count=interpretation_phase_count,
        interpretation_tolerance=min(max(tolerance + 0.15, tolerance), 0.45),
        priority_phase_ids=[pm.phase.phase_id for pm in priority_matches],
    )
    primary_phase_match = active_primary

    fwhm_metrics = (
        compute_peak_fwhm_and_scherrer(
            raw_points=measurement.raw_points,
            peaks=matching_peaks,
            wavelength=wavelength,
            background=background_values if background_values else None,
            scherrer_k=scherrer_k,
            instrumental_fwhm_deg=instrumental_fwhm_deg,
        )
        if measurement.kind == "profile"
        else []
    )
    background_points = _background_points(measurement, background_values)

    if regime == REGIME_LOW:
        warnings.append(
            f"Low-crystallinity or noisy XRD pattern (max SNR {float(quality_dict.get('max_peak_snr') or 0.0):.1f}). "
            "Candidate matches should be treated cautiously against SNR-limited observability."
        )
    if len(matching_peaks) < len(active_peaks):
        warnings.append(
            f"Only the {len(matching_peaks)} strongest separated peaks were used for matching."
        )
    if primary_phase_match and primary_phase_match.observed_support < 0.25:
        warnings.append(
            f"Only {primary_phase_match.observed_support:.1%} of matching-peak intensity is explained by the best library match. This usually means the current reference library is still incomplete, the sample is multiphase, or both."
        )
    if primary_phase_match and primary_phase_match.score >= 0.45 and primary_phase_match.observed_support < 0.25:
        warnings.append(
            "Top phase names should be treated as nearest library candidates, not as confirmed phase IDs."
        )
    if not phase_matches and completeness_rejected_count > 0:
        warnings.append(
            f"All {completeness_rejected_count} partial match(es) were excluded by the "
            f"'{completeness_mode}' completeness check because key reference peaks were missing in "
            f"{obs_range[0]:.1f}–{obs_range[1]:.1f} deg. Try switching Candidate Completeness to "
            "Balanced/Relaxed or widening tolerance."
        )
    if not phase_matches and raw_phase_matches:
        fallback_phase_match = raw_phase_matches[0]
        warnings.append(
            "No reliable phase candidate cleared the confidence gate. "
            f"Nearest low-confidence match was {fallback_phase_match.phase.name} "
            f"(score {fallback_phase_match.score:.3f}, matched peaks {len(fallback_phase_match.matched_peaks)})."
        )

    return _build_report(
        measurement=measurement,
        input_label=input_label,
        wavelength=wavelength,
        detected_peaks=detected_peaks,
        matching_peaks=matching_peaks,
        phase_matches=shown_phase_matches,
        peak_interpretations=peak_interpretations,
        impurity_phase_matches=impurity_phase_matches,
        unexplained_peaks=unexplained_peaks,
        metadata={
            "reference_library_path": str(reference_path),
            "reference_source_files": [str(source_path) for source_path in source_paths],
            "reference_phase_count_total": len(all_phases),
            "reference_phase_count": len(phases),
            "matching_peak_count": len(matching_peaks),
            "analysis_params": analysis_params,
            "background_points": background_points,
            "peak_fwhm_metrics": fwhm_metrics,
            "excluded_peaks": excluded_peaks,
            "warnings": warnings,
            "obs_range": [round(obs_range[0], 3), round(obs_range[1], 3)],
            "completeness_mode": completeness_mode,
            "completeness_rejected_count": completeness_rejected_count,
            "impurity_completeness_rejected_count": impurity_completeness_rejected_count,
            "selected_primary_phase_id": active_primary_id,
            "residual_peaks": residual_peaks,
            **signal_metadata,
            "matching_skipped_reason": None,
        },
    )


def _background_points(measurement: Measurement, background_values: list[float]) -> list[tuple[float, float]]:
    if not background_values:
        return []
    return [(pt[0], bg) for pt, bg in zip(measurement.raw_points, background_values)]


def _input_warnings(
    measurement: Measurement,
    detected_peaks: list[Peak],
    excluded_peaks: list[Peak],
    excl_positions: list[float],
) -> list[str]:
    """Warnings shared by the matching and the matching-skipped (amorphous) paths."""
    warnings: list[str] = []
    dropped_rows = int(measurement.metadata.get("dropped_out_of_range_rows") or 0)
    if dropped_rows > 0:
        warnings.append(
            f"Ignored {dropped_rows} out-of-range row(s) outside 0.5–179.5 deg 2theta during parsing."
        )
    if len(detected_peaks) >= 50:
        warnings.append(
            f"{len(detected_peaks)} peaks were initially detected. This is unusually high for phase matching and usually means noise or background ripples are also being counted as peaks."
        )
    if excluded_peaks:
        warnings.append(
            f"Excluded {len(excluded_peaks)} peak(s) near masked 2theta position(s) "
            f"{', '.join(f'{pos:.2f}' for pos in excl_positions)} deg before phase matching."
        )
    return warnings


def _skipped_matching_warning(reason: str, quality_dict: dict[str, Any], snr_k: float) -> str:
    n_suppressed = int(quality_dict.get("n_suppressed_noise_peaks") or 0)
    if reason == MATCHING_SKIPPED_NO_PEAKS:
        return (
            f"No peaks cleared the SNR threshold ({snr_k:.1f} sigma; {n_suppressed} noise fluctuation(s) "
            "suppressed). Lower SNR threshold or enable force-match to inspect weak features."
        )
    max_snr = float(quality_dict.get("max_peak_snr") or 0.0)
    halo = quality_dict.get("halo") or None
    if halo:
        halo_2t = float(halo.get("center_2theta") or 0.0)
        return (
            f"Amorphous or noise-dominated XRD pattern detected (max SNR {max_snr:.1f}, halo ~{halo_2t:.1f} deg, "
            f"{n_suppressed} noise fluctuation(s) suppressed). Phase matching skipped to avoid false mineral hits."
        )
    return (
        f"Amorphous or noise-dominated XRD pattern detected (max SNR {max_snr:.1f}, "
        f"{n_suppressed} noise fluctuation(s) suppressed). Phase matching skipped to avoid false mineral hits."
    )


def _build_report(
    *,
    measurement: Measurement,
    input_label: str,
    wavelength: float,
    detected_peaks: list[Peak],
    matching_peaks: list[Peak],
    phase_matches: list[PhaseMatch],
    peak_interpretations: list[Any],
    impurity_phase_matches: list[PhaseMatch],
    unexplained_peaks: list[Peak],
    metadata: dict[str, Any],
    battery_diagnostics: dict[str, Any] | None = None,
) -> AnalysisReport:
    """Single construction point for ``AnalysisReport`` (matching and matching-skipped paths)."""
    report = AnalysisReport(
        input_path=input_label,
        measurement_kind=measurement.kind,
        wavelength=wavelength,
        detected_peaks=detected_peaks,
        phase_matches=phase_matches,
        peak_interpretations=peak_interpretations,
        raw_profile_points=list(measurement.raw_points),
        matching_peaks=matching_peaks,
        impurity_phase_matches=impurity_phase_matches,
        unexplained_peaks=unexplained_peaks,
        metadata={**measurement.metadata, **metadata},
    )
    report.metadata["battery_diagnostics"] = (
        battery_diagnostics if battery_diagnostics is not None else analyze_layered_oxide(report)
    )
    return report


def run_analysis(
    input_path: Path,
    reference_path: Path,
    input_kind: str,
    wavelength: float,
    min_relative_intensity: float,
    min_separation: float,
    tolerance: float,
    top_phase_count: int,
    min_prominence: float = 3.0,
    max_peak_count: int = 30,
    library_scope: str = "all",
    required_elements: Iterable[str] | None = None,
    allowed_elements: Iterable[str] | None = None,
    excluded_elements: Iterable[str] | None = None,
    subtract_background: bool = True,
    exclude_exotic_high_pressure: bool = True,
    exclude_jade_exports: bool = False,
    scherrer_k: float = 0.9,
    instrumental_fwhm_deg: float = 0.08,
    excluded_peak_positions: Iterable[float] | None = None,
    excluded_peak_tolerance: float | None = None,
    completeness_mode: str = DEFAULT_COMPLETENESS_MODE,
    selected_primary_phase_id: str | None = None,
    snr_k: float = DEFAULT_SNR_K,
    bg_w_half_deg: float = DEFAULT_BG_W_HALF_DEG,
    force_match_amorphous: bool = False,
) -> AnalysisReport:
    measurement = parse_txt_file(
        path=input_path,
        input_kind=input_kind,
        wavelength=wavelength,
    )
    return _execute_analysis_pipeline(
        measurement=measurement,
        input_label=str(input_path),
        reference_path=reference_path,
        wavelength=wavelength,
        min_relative_intensity=min_relative_intensity,
        min_separation=min_separation,
        tolerance=tolerance,
        top_phase_count=top_phase_count,
        min_prominence=min_prominence,
        max_peak_count=max_peak_count,
        library_scope=library_scope,
        required_elements=required_elements,
        allowed_elements=allowed_elements,
        excluded_elements=excluded_elements,
        subtract_background=subtract_background,
        exclude_exotic_high_pressure=exclude_exotic_high_pressure,
        exclude_jade_exports=exclude_jade_exports,
        scherrer_k=scherrer_k,
        instrumental_fwhm_deg=instrumental_fwhm_deg,
        excluded_peak_positions=excluded_peak_positions,
        excluded_peak_tolerance=excluded_peak_tolerance,
        completeness_mode=completeness_mode,
        selected_primary_phase_id=selected_primary_phase_id,
        snr_k=snr_k,
        bg_w_half_deg=bg_w_half_deg,
        force_match_amorphous=force_match_amorphous,
    )


def run_analysis_from_text(
    text: str,
    source_name: str,
    reference_path: Path,
    input_kind: str = "auto",
    wavelength: float = 1.5406,
    min_relative_intensity: float = 5.0,
    min_separation: float = 0.25,
    tolerance: float = 0.25,
    top_phase_count: int = 5,
    min_prominence: float = 3.0,
    max_peak_count: int = 30,
    library_scope: str = "battery_curated",
    required_elements: Iterable[str] | None = None,
    allowed_elements: Iterable[str] | None = None,
    excluded_elements: Iterable[str] | None = None,
    subtract_background: bool = True,
    exclude_exotic_high_pressure: bool = True,
    exclude_jade_exports: bool = True,
    scherrer_k: float = 0.9,
    instrumental_fwhm_deg: float = 0.08,
    excluded_peak_positions: Iterable[float] | None = None,
    excluded_peak_tolerance: float | None = None,
    completeness_mode: str = DEFAULT_COMPLETENESS_MODE,
    selected_primary_phase_id: str | None = None,
    snr_k: float = DEFAULT_SNR_K,
    bg_w_half_deg: float = DEFAULT_BG_W_HALF_DEG,
    force_match_amorphous: bool = False,
) -> AnalysisReport:
    measurement = parse_txt_content(
        text=text,
        source_name=source_name,
        input_kind=input_kind,
        wavelength=wavelength,
    )
    return _execute_analysis_pipeline(
        measurement=measurement,
        input_label=source_name,
        reference_path=reference_path,
        wavelength=wavelength,
        min_relative_intensity=min_relative_intensity,
        min_separation=min_separation,
        tolerance=tolerance,
        top_phase_count=top_phase_count,
        min_prominence=min_prominence,
        max_peak_count=max_peak_count,
        library_scope=library_scope,
        required_elements=required_elements,
        allowed_elements=allowed_elements,
        excluded_elements=excluded_elements,
        subtract_background=subtract_background,
        exclude_exotic_high_pressure=exclude_exotic_high_pressure,
        exclude_jade_exports=exclude_jade_exports,
        scherrer_k=scherrer_k,
        instrumental_fwhm_deg=instrumental_fwhm_deg,
        excluded_peak_positions=excluded_peak_positions,
        excluded_peak_tolerance=excluded_peak_tolerance,
        completeness_mode=completeness_mode,
        selected_primary_phase_id=selected_primary_phase_id,
        snr_k=snr_k,
        bg_w_half_deg=bg_w_half_deg,
        force_match_amorphous=force_match_amorphous,
    )
