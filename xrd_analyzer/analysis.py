from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

from .battery_metrics import analyze_layered_oxide
from .matching import build_peak_interpretations, rank_phases
from .models import AnalysisReport, Measurement, Peak, PeakAlignment, Phase, PhaseMatch
from .parser import parse_txt_content, parse_txt_file
from .peak_detection import (
    compute_peak_fwhm_and_scherrer,
    detect_peaks,
    estimate_background,
    select_peaks_for_matching,
)
from .reference_db import (
    extract_elements,
    is_exotic_ambient_unlikely,
    load_reference_library,
)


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
            els = extract_elements(phase.formula, phase.name)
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

    if active:
        max_i = max(peak.intensity for peak in active)
        if max_i > 0:
            active = [
                Peak(
                    two_theta=peak.two_theta,
                    intensity=peak.intensity,
                    relative_intensity=round(peak.intensity / max_i * 100.0, 2),
                    d_spacing=peak.d_spacing,
                    source=peak.source,
                )
                for peak in active
            ]
    return active, excluded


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
) -> AnalysisReport:
    background_values: list[float] = []
    if measurement.kind == "profile":
        if subtract_background and len(measurement.raw_points) >= 30:
            background_values = estimate_background(measurement.raw_points)
        detected_peaks = detect_peaks(
            raw_points=measurement.raw_points,
            wavelength=wavelength,
            min_relative_intensity=min_relative_intensity,
            min_prominence=min_prominence,
            subtract_background=subtract_background,
        )
    else:
        detected_peaks = [
            peak for peak in measurement.peaks if peak.relative_intensity >= min_relative_intensity
        ]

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
    if not matching_peaks:
        raise ValueError("No peaks satisfied the matching threshold.")

    all_phases, source_paths = load_reference_library(
        path=reference_path,
        wavelength=wavelength,
        scope=library_scope,
        exclude_jade_exports=exclude_jade_exports,
    )
    req_set = _normalize_elements(required_elements)
    allow_set = _normalize_elements(allowed_elements)
    excl_set = _normalize_elements(excluded_elements)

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

    raw_phase_matches = rank_phases(
        experimental_peaks=matching_peaks,
        phases=phases,
        tolerance=tolerance,
        min_relative_intensity=min_relative_intensity,
    )
    phase_matches = [
        phase_match
        for phase_match in raw_phase_matches
        if _is_reliable_phase_match(phase_match, experimental_peak_count=len(matching_peaks))
    ]
    interpretation_phase_count = min(max(top_phase_count, 25), len(raw_phase_matches))
    peak_interpretations = build_peak_interpretations(
        experimental_peaks=matching_peaks,
        phase_matches=raw_phase_matches,
        top_phase_count=interpretation_phase_count,
        interpretation_tolerance=min(max(tolerance + 0.15, tolerance), 0.45),
    )

    primary_phase_match = phase_matches[0] if phase_matches else None
    impurity_phase_matches = _select_impurity_matches(
        phase_matches=phase_matches,
        primary=primary_phase_match,
        tolerance=tolerance,
    )
    supported_positions = _collect_supported_positions(
        primary=primary_phase_match,
        impurity_matches=impurity_phase_matches,
    )
    unexplained_peaks = _select_unexplained_peaks(
        matching_peaks=matching_peaks,
        supported_positions=supported_positions,
        tolerance=tolerance,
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
        if measurement.kind == "profile"
        else []
    )
    background_points = (
        [(pt[0], bg) for pt, bg in zip(measurement.raw_points, background_values)]
        if background_values
        else []
    )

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
    if not phase_matches and raw_phase_matches:
        fallback_phase_match = raw_phase_matches[0]
        warnings.append(
            "No reliable phase candidate cleared the confidence gate. "
            f"Nearest low-confidence match was {fallback_phase_match.phase.name} "
            f"(score {fallback_phase_match.score:.3f}, matched peaks {len(fallback_phase_match.matched_peaks)})."
        )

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
        "timestamp_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }

    report = AnalysisReport(
        input_path=input_label,
        measurement_kind=measurement.kind,
        wavelength=wavelength,
        detected_peaks=detected_peaks,
        phase_matches=phase_matches[:top_phase_count],
        peak_interpretations=peak_interpretations,
        raw_profile_points=list(measurement.raw_points),
        matching_peaks=matching_peaks,
        impurity_phase_matches=impurity_phase_matches,
        unexplained_peaks=unexplained_peaks,
        metadata={
            **measurement.metadata,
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
        },
    )
    report.metadata["battery_diagnostics"] = analyze_layered_oxide(report)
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
    )
