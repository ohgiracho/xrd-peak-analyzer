from __future__ import annotations

from .models import AnalysisReport, PhaseMatch
from .view_model import format_peak_hints, resolve_active_primary


def _format_formula(formula: str | None) -> str:
    return f" [{formula}]" if formula else ""


def _format_peak_hint_summary(report: AnalysisReport, limit: int = 4) -> list[str]:
    lines: list[str] = []
    for peak in report.matching_peaks:
        summary = format_peak_hints(report, peak.two_theta, limit=limit)
        if summary == "No library assignment":
            summary = "no nearby library peak"
        lines.append(
            f"- {peak.two_theta:6.2f} deg | rel.I {peak.relative_intensity:6.1f} | {summary}"
        )
    return lines


def _format_alignment_lines(phase_match: PhaseMatch, limit: int = 6) -> list[str]:
    lines: list[str] = []
    for alignment in phase_match.matched_peaks[:limit]:
        hkl_text = f" ({alignment.hkl})" if alignment.hkl else ""
        meaning_text = alignment.meaning or "No meaning text provided."
        lines.append(
            f"  - {alignment.observed_two_theta:.2f} -> {alignment.reference_two_theta:.2f}"
            f"{hkl_text}, delta {alignment.delta_two_theta:.3f}: {meaning_text}"
        )
    return lines


def _format_major(phase_match: PhaseMatch) -> str:
    if not phase_match.major_ref_total:
        return "major peaks n/a"
    return f"major peaks {phase_match.major_ref_matched}/{phase_match.major_ref_total}"


def _format_missing_major(phase_match: PhaseMatch, limit: int = 5) -> str:
    return ", ".join(
        f"{peak.two_theta:.2f} ({peak.relative_intensity:.0f}%)"
        for peak in phase_match.missing_major_peaks[:limit]
    )


def _format_phase_header(title: str, phase_match: PhaseMatch) -> list[str]:
    phase = phase_match.phase
    lines = [
        title,
        f"- {phase.name}{_format_formula(phase.formula)} | "
        f"score {phase_match.score:.3f} | "
        f"coverage {phase_match.coverage:.3f} | "
        f"observed support {phase_match.observed_support:.3f} | "
        f"{_format_major(phase_match)}",
    ]
    if phase_match.missing_major_peaks:
        lines.append(f"- missing major reference peaks in range: {_format_missing_major(phase_match)}")
    if phase.notes:
        lines.append(f"- note: {phase.notes}")
    return lines


def format_report(report: AnalysisReport) -> str:
    params = report.metadata.get("analysis_params") or {}
    tolerance = float(params.get("tolerance", 0.25))

    lines: list[str] = []
    lines.append(f"Input file: {report.input_path}")
    lines.append(f"Input kind: {report.measurement_kind}")
    lines.append(f"Wavelength: {report.wavelength:.4f} A")
    if report.metadata.get("reference_library_path"):
        lines.append(f"Reference path: {report.metadata['reference_library_path']}")
    if report.metadata.get("reference_phase_count") is not None:
        lines.append(f"Reference phases loaded: {report.metadata['reference_phase_count']}")
    source_files = report.metadata.get("reference_source_files") or []
    if source_files:
        lines.append(f"Reference files: {len(source_files)}")
    if params:
        lines.append(
            "Parameters: "
            f"scope={params.get('library_scope', 'all')}, "
            f"tol={tolerance:.2f} deg, "
            f"min_rel_I={params.get('min_relative_intensity', 5.0):.1f}%, "
            f"bg_subtract={params.get('subtract_background', True)}"
        )
        if params.get("required_elements") or params.get("allowed_elements") or params.get("excluded_elements"):
            lines.append(
                "Element filter: "
                f"req={params.get('required_elements') or []}, "
                f"allow={params.get('allowed_elements') or []}, "
                f"excl={params.get('excluded_elements') or []}"
            )

    warnings = report.metadata.get("warnings") or []
    if warnings:
        lines.append("")
        lines.append("Warnings:")
        for warning in warnings:
            lines.append(f"- {warning}")

    lines.append("")
    lines.append(
        f"Peaks detected: {len(report.detected_peaks)} total, "
        f"{len(report.matching_peaks)} used for matching"
    )
    lines.append("Major peaks used for matching:")
    for peak in report.matching_peaks:
        lines.append(
            f"- {peak.two_theta:6.2f} deg | rel.I {peak.relative_intensity:6.1f} | "
            f"d {peak.d_spacing:7.4f} A"
        )
    lines.append("Observed peak hints:")
    lines.extend(_format_peak_hint_summary(report))

    mode = report.metadata.get("completeness_mode", params.get("completeness_mode", "strict"))
    obs_range = report.metadata.get("obs_range")
    lines.append("")
    range_text = f" | measured range {obs_range[0]:.2f}-{obs_range[1]:.2f} deg" if obs_range else ""
    lines.append(
        f"Candidate completeness: {mode}{range_text} | "
        f"rejected primary {int(report.metadata.get('completeness_rejected_count') or 0)}, "
        f"rejected impurity {int(report.metadata.get('impurity_completeness_rejected_count') or 0)}"
    )

    lines.append("")
    primary_match = resolve_active_primary(report)
    if primary_match is not None:
        lines.extend(_format_phase_header("Primary phase candidate (Stage 1):", primary_match))
        lines.extend(_format_alignment_lines(primary_match))
    else:
        lines.append("Primary phase candidate (Stage 1):")
        lines.append("- No candidate phases were found.")

    residual_peaks = report.metadata.get("residual_peaks")
    if residual_peaks is None:
        primary_positions = (
            [alignment.observed_two_theta for alignment in primary_match.matched_peaks]
            if primary_match
            else []
        )
        residual_peaks = [
            peak for peak in report.matching_peaks
            if all(abs(peak.two_theta - value) > tolerance for value in primary_positions)
        ]
    lines.append("")
    lines.append(
        f"Residual peaks after primary subtraction: {len(residual_peaks)}"
        + (
            " (" + ", ".join(f"{peak.two_theta:.2f}" for peak in residual_peaks[:10]) + ")"
            if residual_peaks
            else ""
        )
    )

    lines.append("")
    lines.append("Impurity phase candidates (Stage 2, residual-only search):")
    if report.impurity_phase_matches:
        for phase_match in report.impurity_phase_matches:
            phase = phase_match.phase
            residual_text = ", ".join(
                f"{alignment.observed_two_theta:.2f}" for alignment in phase_match.matched_peaks[:6]
            )
            lines.append(
                f"- {phase.name}{_format_formula(phase.formula)} | "
                f"score {phase_match.score:.3f} | "
                f"coverage {phase_match.coverage:.3f} | "
                f"{_format_major(phase_match)} | "
                f"residual hits {len(phase_match.matched_peaks)} | "
                f"overlapped with primary {len(phase_match.overlapped_primary_peaks)}"
            )
            if residual_text:
                lines.append(f"  residual supporting peaks: {residual_text}")
            if phase_match.missing_major_peaks:
                lines.append(f"  missing major reference peaks: {_format_missing_major(phase_match)}")
    elif not residual_peaks:
        lines.append("- No residual peaks remain after subtracting the primary phase.")
    else:
        lines.append("- No impurity phase explains the residual peaks while passing the completeness check.")

    lines.append("")
    lines.append("Unexplained strong peaks:")
    if report.unexplained_peaks:
        for peak in report.unexplained_peaks:
            lines.append(
                f"- {peak.two_theta:.2f} deg | rel.I {peak.relative_intensity:.1f} | "
                f"d {peak.d_spacing:.4f} A"
            )
    else:
        lines.append("- None among the major matching peaks.")

    lines.append("")
    lines.append("Primary phase candidates (Stage 1, completeness-gated):")
    for index, phase_match in enumerate(report.phase_matches, start=1):
        phase = phase_match.phase
        lines.append(
            f"{index}. {phase.name}{_format_formula(phase.formula)} | "
            f"score {phase_match.score:.3f} | "
            f"coverage {phase_match.coverage:.3f} | "
            f"observed support {phase_match.observed_support:.3f} | "
            f"{_format_major(phase_match)}"
        )

    return "\n".join(lines)
