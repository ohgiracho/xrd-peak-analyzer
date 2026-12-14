from __future__ import annotations

import csv
import html
import io
from typing import Any

from .battery_metrics import analyze_layered_oxide
from .models import AnalysisReport, Peak, PhaseMatch


def _peak_key(two_theta: float) -> float:
    return round(two_theta, 3)


def match_quality_tier(phase_match: PhaseMatch | None) -> tuple[str, str]:
    """Return honest screening label and semantic badge key (strong / moderate / tentative / none)."""
    if phase_match is None:
        return "No Match", "none"
    score = phase_match.score
    support = phase_match.observed_support
    if score >= 0.72 and support >= 0.55:
        return "Strong Library Match", "strong"
    if score >= 0.45 and support >= 0.25:
        return "Moderate Match (Review)", "moderate"
    return "Tentative / Low Match", "tentative"


def format_peak_hints(report: AnalysisReport, two_theta: float, limit: int = 3) -> str:
    lookup = {
        _peak_key(interp.observed_peak.two_theta): interp
        for interp in report.peak_interpretations
    }
    interp = lookup.get(_peak_key(two_theta))
    if interp is None or not interp.candidate_matches:
        return "No library assignment"

    hints: list[str] = []
    seen: set[tuple[str, str]] = set()
    for aln in interp.candidate_matches:
        key = (aln.phase_id, aln.hkl or "")
        if key in seen:
            continue
        seen.add(key)
        hint = f"{aln.phase_name} ({aln.hkl})" if aln.hkl else aln.phase_name
        hints.append(hint)
        if len(hints) >= limit:
            break
    return "; ".join(hints) if hints else "No library assignment"


def resolve_active_primary(report: AnalysisReport) -> PhaseMatch | None:
    """Primary used for Stage-2 subtraction: the user-selected candidate, else rank 1."""
    selected_id = report.metadata.get("selected_primary_phase_id")
    if selected_id:
        for pm in report.phase_matches:
            if pm.phase.phase_id == selected_id:
                return pm
    return report.phase_matches[0] if report.phase_matches else None


def _major_text(pm: PhaseMatch) -> str:
    return f"{pm.major_ref_matched}/{pm.major_ref_total}" if pm.major_ref_total else "—"


def _residual_peaks(report: AnalysisReport, primary_positions: list[float], tolerance: float) -> list[Peak]:
    stored = report.metadata.get("residual_peaks")
    if stored is not None:
        return list(stored)
    return [
        peak for peak in report.matching_peaks
        if all(abs(peak.two_theta - pos) > tolerance for pos in primary_positions)
    ]


def _build_residual_peak_rows(
    report: AnalysisReport,
    primary_positions: list[float],
    tolerance: float,
) -> list[dict[str, Any]]:
    """Residual (primary-subtracted) peaks, re-normalized to 100 %, with their Stage-2 assignment."""
    residual = sorted(_residual_peaks(report, primary_positions, tolerance), key=lambda p: p.two_theta)
    if not residual:
        return []
    max_res_i = max(peak.intensity for peak in residual)
    assignments: dict[float, str] = {}
    for pm in report.impurity_phase_matches:
        for aln in pm.matched_peaks:
            key = _peak_key(aln.observed_two_theta)
            if key in assignments:
                continue
            hkl = format_hkl_text(aln.hkl)
            assignments[key] = f"{pm.phase.name} ({hkl})" if hkl else pm.phase.name

    rows: list[dict[str, Any]] = []
    for peak in residual:
        assigned = assignments.get(_peak_key(peak.two_theta))
        rows.append(
            {
                "2theta (deg)": round(peak.two_theta, 3),
                "d (A)": round(peak.d_spacing, 4),
                "Orig Rel.I (%)": round(peak.relative_intensity, 1),
                "Residual Rel.I (%)": round(peak.intensity / max_res_i * 100.0, 1) if max_res_i > 0 else 0.0,
                "Status": "Impurity" if assigned else "Unexplained",
                "Assigned Impurity": assigned or "-",
            }
        )
    return rows


def format_hkl_text(hkl: str | None) -> str:
    text = (hkl or "").strip()
    return "" if text in ("", "-") else text


def build_dashboard_view_model(report: AnalysisReport) -> dict[str, Any]:
    """Build UI-agnostic structured view model for Streamlit, Tkinter, and HTML/CSV exports."""
    params = report.metadata.get("analysis_params") or {}
    tolerance = float(params.get("tolerance", 0.25))

    primary = resolve_active_primary(report)
    quality_label, quality_tier = match_quality_tier(primary)

    primary_map = (
        {_peak_key(aln.observed_two_theta): aln for aln in primary.matched_peaks}
        if primary
        else {}
    )
    impurity_map: dict[float, list[Any]] = {}
    for pm in report.impurity_phase_matches:
        for aln in pm.matched_peaks:
            k = _peak_key(aln.observed_two_theta)
            if k not in primary_map:
                impurity_map.setdefault(k, []).append(aln)
    unexplained_keys = {_peak_key(p.two_theta) for p in report.unexplained_peaks}
    primary_positions = [aln.observed_two_theta for aln in primary.matched_peaks] if primary else []

    fwhm_lookup = {
        round(float(item["two_theta"]), 2): item
        for item in (report.metadata.get("peak_fwhm_metrics") or [])
    }

    candidate_rows: list[dict[str, Any]] = []
    for idx, pm in enumerate(report.phase_matches, start=1):
        tier_label, _ = match_quality_tier(pm)
        candidate_rows.append(
            {
                "Rank": idx,
                "Phase ID": pm.phase.phase_id,
                "Phase": pm.phase.name,
                "Formula": pm.phase.formula or "-",
                "Category": pm.phase.category or "-",
                "Score": round(pm.score, 3),
                "Coverage": round(pm.coverage, 3),
                "Obs. Support": round(pm.observed_support, 3),
                "Matched Peaks": len(pm.matched_peaks),
                "Major Peaks": _major_text(pm),
                "Missing Major": len(pm.missing_major_peaks),
                "Tier": tier_label,
            }
        )

    peak_rows: list[dict[str, Any]] = []
    for peak in report.matching_peaks:
        k = _peak_key(peak.two_theta)
        if k in primary_map:
            role = "Primary"
            hkl_val = primary_map[k].hkl or "-"
        elif k in impurity_map:
            role = "Impurity"
            hkl_val = impurity_map[k][0].hkl or "-"
        elif k in unexplained_keys:
            role = "Unexplained"
            hkl_val = "-"
        else:
            role = "Candidate"
            hkl_val = "-"

        fwhm_info = fwhm_lookup.get(round(peak.two_theta, 2), {})
        peak_rows.append(
            {
                "2theta (deg)": round(peak.two_theta, 3),
                "d (A)": round(peak.d_spacing, 4),
                "Rel.I (%)": round(peak.relative_intensity, 1),
                "FWHM (deg)": fwhm_info.get("fwhm_deg"),
                "Scherrer D (nm)": fwhm_info.get("crystallite_size_nm"),
                "Role": role,
                "Primary/Impurity (hkl)": hkl_val,
                "Candidate Assignments": format_peak_hints(report, peak.two_theta, limit=3),
            }
        )

    impurity_rows: list[dict[str, Any]] = []
    for idx, pm in enumerate(report.impurity_phase_matches, start=1):
        residual_hits = sorted(round(aln.observed_two_theta, 2) for aln in pm.matched_peaks)
        impurity_rows.append(
            {
                "Rank": idx,
                "Phase ID": pm.phase.phase_id,
                "Phase": pm.phase.name,
                "Formula": pm.phase.formula or "-",
                "Score": round(pm.score, 3),
                "Coverage": round(pm.coverage, 3),
                "Major Peaks": _major_text(pm),
                "Missing Major": len(pm.missing_major_peaks),
                "Residual Peaks": ", ".join(f"{v:.2f}" for v in residual_hits[:6]) or "-",
                "Overlapped": len(pm.overlapped_primary_peaks),
            }
        )

    residual_peak_rows = _build_residual_peak_rows(report, primary_positions, tolerance)

    battery_diag = report.metadata.get("battery_diagnostics") or analyze_layered_oxide(report)

    return {
        "input_label": report.input_path,
        "measurement_kind": report.measurement_kind,
        "wavelength": report.wavelength,
        "primary": primary,
        "quality_label": quality_label,
        "quality_tier": quality_tier,
        "candidate_rows": candidate_rows,
        "peak_rows": peak_rows,
        "impurity_rows": impurity_rows,
        "residual_peak_rows": residual_peak_rows,
        "completeness_mode": report.metadata.get("completeness_mode", "strict"),
        "completeness_rejected_count": int(report.metadata.get("completeness_rejected_count") or 0),
        "unexplained_peaks": report.unexplained_peaks,
        "warnings": list(report.metadata.get("warnings") or []),
        "analysis_params": params,
        "battery_diagnostics": battery_diag,
        "signal_quality": report.metadata.get("signal_quality") or {},
        "matching_skipped_reason": report.metadata.get("matching_skipped_reason"),
        "rejected_noise_peaks": list(report.metadata.get("rejected_noise_peaks") or []),
        "disclaimer": (
            "First-pass search-match screening only. Confirm final phase identity with full CIF "
            "Rietveld refinement and domain constraints (no K-alpha2 stripping or quantitative phase fraction)."
        ),
    }


def export_peaks_csv(report: AnalysisReport) -> str:
    """Export peak table with FWHM, Scherrer size, role, and phase hints as CSV."""
    vm = build_dashboard_view_model(report)
    buf = io.StringIO()
    fieldnames = [
        "2theta (deg)",
        "d (A)",
        "Rel.I (%)",
        "FWHM (deg)",
        "Scherrer D (nm)",
        "Role",
        "Primary/Impurity (hkl)",
        "Candidate Assignments",
    ]
    writer = csv.DictWriter(buf, fieldnames=fieldnames)
    writer.writeheader()
    for row in vm["peak_rows"]:
        writer.writerow(row)
    return buf.getvalue()


def _inline_svg_spectrum(report: AnalysisReport, width: int = 860, height: int = 230) -> str:
    left, right, top, bottom = 52, width - 20, 16, height - 30
    pts = report.raw_profile_points
    if pts:
        x_vals = [p[0] for p in pts]
        y_vals = [p[1] for p in pts]
    elif report.matching_peaks:
        x_vals = [p.two_theta for p in report.matching_peaks]
        y_vals = [p.relative_intensity for p in report.matching_peaks]
    else:
        return ""

    x_min, x_max = min(x_vals), max(x_vals)
    if x_max <= x_min:
        x_max = x_min + 1.0
    y_max = max(y_vals) or 1.0

    def tx(val: float) -> float:
        return left + (val - x_min) / (x_max - x_min) * (right - left)

    def ty(val: float) -> float:
        return bottom - (val / y_max) * (bottom - top)

    svg_parts = [
        f'<svg viewBox="0 0 {width} {height}" width="100%" style="background:#ffffff;border:1px solid #e2e8f0;border-radius:8px;">',
        f'<line x1="{left}" y1="{bottom}" x2="{right}" y2="{bottom}" stroke="#94a3b8" stroke-width="1"/>',
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{bottom}" stroke="#94a3b8" stroke-width="1"/>',
    ]
    if pts:
        step = max(1, len(pts) // 900)
        sampled = pts[::step]
        poly = " ".join(f"{tx(x):.1f},{ty(y):.1f}" for x, y in sampled)
        svg_parts.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="1.5" points="{poly}"/>')
    else:
        for p in report.matching_peaks:
            px = tx(p.two_theta)
            py = ty(p.relative_intensity)
            svg_parts.append(f'<line x1="{px:.1f}" y1="{bottom}" x2="{px:.1f}" y2="{py:.1f}" stroke="#2563eb" stroke-width="2"/>')

    svg_parts.append(f'<text x="{(left+right)/2:.1f}" y="{height-6}" text-anchor="middle" font-size="11" fill="#475569">2theta (deg)</text>')
    svg_parts.append("</svg>")
    return "\n".join(svg_parts)


def _signal_quality_html(vm: dict[str, Any]) -> str:
    sq = vm.get("signal_quality") or {}
    regime = sq.get("crystallinity_regime")
    if not regime or regime == "n/a":
        return ""
    parts = [
        f"Regime: <b>{html.escape(str(regime))}</b>",
        f"Max SNR {float(sq.get('max_peak_snr') or 0.0):.1f}",
        f"Noise sigma {float(sq.get('noise_sigma') or 0.0):.4g} ({html.escape(str(sq.get('noise_model', '-')))})",
        f"Suppressed noise peaks {int(sq.get('n_suppressed_noise_peaks') or 0)}",
    ]
    halo = sq.get("halo") or None
    if halo:
        parts.append(
            f"Amorphous halo ~{float(halo.get('center_2theta') or 0.0):.1f}&deg; "
            f"(d {float(halo.get('d_spacing') or 0.0):.2f} &Aring;, FWHM {float(halo.get('fwhm_deg') or 0.0):.1f}&deg;)"
        )
    if sq.get("ci_apparent") is not None:
        parts.append(f"Apparent CI {float(sq['ci_apparent']):.2f}")
    skipped = vm.get("matching_skipped_reason")
    if skipped:
        parts.append(f"Phase matching skipped: {html.escape(str(skipped))}")
    return f'<div class="card"><h2>Signal Quality</h2><p class="meta">{" &middot; ".join(parts)}</p></div>'


def _html_num(value: Any, digits: int) -> str:
    try:
        return f"{float(value):.{digits}f}"
    except (TypeError, ValueError):
        return "-"


def _battery_kpi(diag: dict[str, Any]) -> tuple[str, str]:
    """4th KPI card: layered I(003)/I(104), or the olivine cell volume / state when no layered oxide."""
    ratio = diag.get("i003_i104_ratio")
    lfp = diag.get("lfp") or {}
    if not diag.get("detected") and lfp.get("detected"):
        lfp_lat = lfp.get("lattice") or {}
        if lfp_lat.get("volume_a3") is not None:
            return "Olivine LFP V (&Aring;&sup3;)", _html_num(lfp_lat["volume_a3"], 1)
        return "Olivine LFP State", html.escape(str(lfp.get("phase_state") or "-"))
    return "Layered I(003)/I(104)", html.escape(str(ratio)) if ratio is not None else "-"


def _superlattice_html(diag: dict[str, Any]) -> str:
    sl = diag.get("superlattice") or {}
    if sl.get("detected"):
        pct = sl.get("i_super_over_003_pct")
        parts = [
            f"detected at {_html_num(sl.get('peak_two_theta'), 2)}&deg; "
            f"(d = {_html_num(sl.get('d_spacing'), 3)} &Aring;)",
        ]
        if pct is not None:
            parts.append(f"I/I(003) = {_html_num(pct, 1)} %")
        if sl.get("snr") is not None:
            parts.append(f"SNR {_html_num(sl.get('snr'), 1)}")
        parts.append(f"source: {html.escape(str(sl.get('source') or '-'))}")
        return (
            '<p class="meta"><b>LMR honeycomb superlattice (C2/m, 20&ndash;25&deg;):</b> '
            + " &middot; ".join(parts) + "</p>"
        )
    if diag.get("is_lmr_match"):
        return (
            '<p class="meta"><b>LMR honeycomb superlattice (C2/m, 20&ndash;25&deg;):</b> not resolved. '
            f"{html.escape(str(sl.get('note') or ''))}</p>"
        )
    return ""


def _lfp_html(diag: dict[str, Any]) -> str:
    lfp = diag.get("lfp") or {}
    if not lfp.get("detected"):
        return ""
    lfp_lat = lfp.get("lattice") or {}
    lattice_text = (
        f"a = {_html_num(lfp_lat.get('a_angstrom'), 4)} &Aring;, b = {_html_num(lfp_lat.get('b_angstrom'), 4)} &Aring;, "
        f"c = {_html_num(lfp_lat.get('c_angstrom'), 4)} &Aring;, V = {_html_num(lfp_lat.get('volume_a3'), 2)} &Aring;&sup3; "
        f"({int(lfp_lat.get('reflections_used') or 0)} reflections)"
        if lfp_lat
        else "Orthorhombic lattice fit unavailable"
    )
    markers = list(lfp.get("fp_marker_peaks") or []) + list(lfp.get("lfp_marker_peaks") or [])
    extra = []
    if lfp.get("two_phase_fp_detected"):
        marker_text = ", ".join(f"{_html_num(p, 2)}&deg;" for p in markers) if markers else "impurity match"
        extra.append(f"<p>LiFePO<sub>4</sub>/FePO<sub>4</sub> two-phase coexistence (markers: {marker_text}).</p>")
    hints = lfp.get("impurity_hints") or []
    if hints:
        extra.append(
            "<p>Possible synthesis impurities: " + html.escape(", ".join(str(h) for h in hints)) + "</p>"
        )
    return (
        '<div class="card">\n'
        "    <h2>Olivine LFP / LMFP Structural Diagnostics (Pnma)</h2>\n"
        f"    <p>{html.escape(str(lfp.get('note') or ''))}</p>\n"
        f"    <p class=\"meta\">Phase: <b>{html.escape(str(lfp.get('olivine_phase') or '-'))}</b> "
        f"({html.escape(str(lfp.get('source') or '-'))}) &middot; State: {html.escape(str(lfp.get('phase_state') or '-'))} "
        f"&middot; I(020)/I(200) = {_html_num(lfp.get('i020_i200_ratio'), 2)} &middot; {lattice_text}</p>\n"
        + "".join(f"    {block}\n" for block in extra)
        + "  </div>"
    )


def export_html_report(report: AnalysisReport) -> str:
    """Render a clean self-contained 1-page printable HTML report."""
    vm = build_dashboard_view_model(report)
    primary = vm["primary"]
    primary_title = (
        f"{html.escape(primary.phase.name)} [{html.escape(primary.phase.formula or '-')}]"
        if primary
        else "No reliable candidate"
    )
    signal_quality_block = _signal_quality_html(vm)
    diag = vm["battery_diagnostics"] or {}
    lat = diag.get("lattice") or {}
    superlattice_block = _superlattice_html(diag)
    lfp_block = _lfp_html(diag)
    kpi4_label, kpi4_value = _battery_kpi(diag)

    cand_rows_html = "\n".join(
        f"<tr><td>{r['Rank']}</td><td>{html.escape(str(r['Phase']))}</td>"
        f"<td>{html.escape(str(r['Formula']))}</td><td>{r['Score']:.3f}</td>"
        f"<td>{r['Coverage']:.3f}</td><td>{r['Obs. Support']:.3f}</td>"
        f"<td>{r['Matched Peaks']}</td></tr>"
        for r in vm["candidate_rows"]
    )
    peak_rows_html = "\n".join(
        f"<tr><td>{r['2theta (deg)']:.2f}</td><td>{r['d (A)']:.4f}</td>"
        f"<td>{r['Rel.I (%)']:.1f}</td><td>{r['FWHM (deg)'] if r['FWHM (deg)'] is not None else '-'}</td>"
        f"<td>{r['Scherrer D (nm)'] if r['Scherrer D (nm)'] is not None else '-'}</td>"
        f"<td>{html.escape(r['Role'])}</td><td>{html.escape(r['Candidate Assignments'])}</td></tr>"
        for r in vm["peak_rows"][:25]
    )

    svg_block = _inline_svg_spectrum(report)
    ts = html.escape(str(vm["analysis_params"].get("timestamp_utc", "")))

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>XRD Screening Report — {html.escape(report.input_path)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; color: #0f172a; margin: 28px; line-height: 1.5; background: #f8fafc; }}
  .card {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 10px; padding: 18px; margin-bottom: 18px; }}
  h1 {{ margin: 0 0 4px 0; font-size: 22px; }}
  h2 {{ margin: 0 0 10px 0; font-size: 16px; color: #1e293b; }}
  .meta {{ color: #475569; font-size: 13px; }}
  .grid {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 12px; margin-bottom: 18px; }}
  .kpi {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 8px; padding: 12px; }}
  .kpi .lbl {{ font-size: 12px; color: #64748b; }}
  .kpi .val {{ font-size: 18px; font-weight: 700; margin-top: 4px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 13px; }}
  th, td {{ border-bottom: 1px solid #e2e8f0; padding: 7px 8px; text-align: left; }}
  th {{ background: #f1f5f9; font-weight: 600; }}
  .note {{ font-size: 12px; color: #64748b; }}
</style>
</head>
<body>
  <div class="card">
    <h1>XRD Peak Analyzer — Screening Report</h1>
    <div class="meta">Sample: <b>{html.escape(report.input_path)}</b> &middot; Kind: {html.escape(report.measurement_kind)} &middot; Wavelength: {report.wavelength:.4f} &Aring; &middot; Generated: {ts}</div>
  </div>
  <div class="grid">
    <div class="kpi"><div class="lbl">Primary Candidate</div><div class="val">{primary_title}</div></div>
    <div class="kpi"><div class="lbl">Match Quality</div><div class="val">{html.escape(vm['quality_label'])}</div></div>
    <div class="kpi"><div class="lbl">Peaks Used</div><div class="val">{len(report.matching_peaks)} / {len(report.detected_peaks)}</div></div>
    <div class="kpi"><div class="lbl">{kpi4_label}</div><div class="val">{kpi4_value}</div></div>
  </div>
  <div class="card"><h2>Diffraction Pattern</h2>{svg_block}</div>
  {signal_quality_block}
  <div class="card">
    <h2>Top Candidate Phases</h2>
    <table><thead><tr><th>#</th><th>Phase</th><th>Formula</th><th>Score</th><th>Coverage</th><th>Obs. Support</th><th>Matched</th></tr></thead>
    <tbody>{cand_rows_html or '<tr><td colspan="7">No reliable matches</td></tr>'}</tbody></table>
  </div>
  <div class="card">
    <h2>Battery Layered-Oxide Diagnostics</h2>
    <p>{html.escape(diag.get('cation_mixing_note', ''))}</p>
    <p class="meta">Hexagonal lattice estimate: a = {lat.get('a_angstrom', '-')} &Aring;, c = {lat.get('c_angstrom', '-')} &Aring;, c/a = {lat.get('c_over_a', '-')} &middot; Doublet (006)/(102) split: {diag.get('doublet_006_102_split_deg', '-')} &deg; &middot; (108)/(110) split: {diag.get('doublet_108_110_split_deg', '-')} &deg;</p>
    {superlattice_block}
  </div>
  {lfp_block}
  <div class="card">
    <h2>Detected Peaks &amp; Scherrer Size</h2>
    <table><thead><tr><th>2theta (&deg;)</th><th>d (&Aring;)</th><th>Rel.I (%)</th><th>FWHM (&deg;)</th><th>Scherrer D (nm)</th><th>Role</th><th>Candidate Assignments</th></tr></thead>
    <tbody>{peak_rows_html or '<tr><td colspan="7">No peaks above the noise threshold</td></tr>'}</tbody></table>
  </div>
  <p class="note">{html.escape(vm['disclaimer'])}</p>
</body>
</html>"""
