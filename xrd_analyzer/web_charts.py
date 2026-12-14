"""Interactive Plotly figures for the Streamlit web app.

All figures are pure functions of an ``AnalysisReport`` (or derived rows) so they can be
unit-tested and reused outside Streamlit. Every builder takes an optional ``lang`` ("ko" / "en",
default "ko") that only affects display text; data and trace order are language-independent.
"""
from __future__ import annotations

import re
from typing import Any

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from .models import AnalysisReport, Phase
from .view_model import build_dashboard_view_model
from .web_i18n import role_label, t


# ---- "Quiet Instrument" palette --------------------------------------------------------------
# Chrome (axes, ticks, grid, hover, annotations) is neutral zinc; colour is spent on data only.
INK = "#09090B"
INK_2 = "#52525B"
INK_3 = "#71717A"
HAIRLINE = "#E4E4E7"
LEADER = "#D4D4D8"          # annotation leader lines
COBALT = "#1E40AF"
IMPURITY = "#C2410C"
UNEXPLAINED = "#B91C1C"
GOOD = "#0F766E"

FONT_FAMILY = "Pretendard Variable, Pretendard, -apple-system, Apple SD Gothic Neo, Malgun Gothic, sans-serif"
BASE_FONT = dict(family=FONT_FAMILY, size=12, color=INK)

PHASE_COLORS = (COBALT, IMPURITY, GOOD, "#6D28D9", INK_2)
PHASE_SYMBOLS = ("circle", "diamond", "square", "triangle-up", "x")
SAMPLE_COLORS = (COBALT, UNEXPLAINED, GOOD, IMPURITY, "#6D28D9", INK_2)

MEASURED_COLOR = COBALT
BASELINE_COLOR = "#A1A1AA"
EXCLUDED_COLOR = "#A1A1AA"   # masked substrate/carbon peaks: muted zinc, not a data colour
EXCLUDED_LINE = INK_2
GRID_COLOR = "#F4F4F5"
SPIKE_COLOR = "#A1A1AA"
NOISE_BAND_FILL = "rgba(217, 119, 6, 0.11)"
NOISE_BAND_LINE = "#D97706"
NOISE_LABEL_COLOR = "#B45309"
HALO_FILL = "rgba(113, 113, 122, 0.08)"
REJECTED_COLOR = "#A1A1AA"
MAX_REJECTED_MARKERS = 400

# Plotly config shared by every chart in the app (quiet modebar, no lasso/select noise).
PLOTLY_CONFIG: dict[str, Any] = {
    "displaylogo": False,
    "displayModeBar": "hover",
    "modeBarButtonsToRemove": ["select2d", "lasso2d", "autoScale2d", "toggleSpikelines"],
    "toImageButtonOptions": {"scale": 2},
}

ROLE_STYLES: dict[str, dict[str, Any]] = {
    "Primary": {"color": COBALT, "symbol": "circle", "size": 9, "line": "#FFFFFF"},
    "Impurity": {"color": IMPURITY, "symbol": "diamond", "size": 10, "line": "#FFFFFF"},
    "Unexplained": {"color": UNEXPLAINED, "symbol": "circle-open", "size": 11, "line": UNEXPLAINED},
    "Candidate": {"color": INK_2, "symbol": "circle", "size": 6, "line": INK_2},
}

_SCALE_KEYS = {"linear": "ch_intensity_linear", "sqrt": "ch_intensity_sqrt", "log": "ch_intensity_log"}
# Kept for backward compatibility (English axis titles).
SCALE_LABELS = {k: t("en", v) for k, v in _SCALE_KEYS.items()}

LABEL_MIN_GAP_DEG = 3.2
LABEL_COUNT = 7

_HKL_INT_RE = re.compile(r"[-+]?\d+")


# --------------------------------------------------------------------------- helpers
def _transform(values: np.ndarray, y_scale: str) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    if y_scale == "sqrt":
        return np.sqrt(np.maximum(values, 0.0))
    if y_scale == "log":
        return np.log10(np.maximum(values, 0.1))
    return values


def _normalize_100(values: np.ndarray, reference_max: float | None = None) -> np.ndarray:
    peak = float(reference_max if reference_max is not None else np.max(values) if values.size else 0.0)
    if peak <= 0:
        return np.zeros_like(values, dtype=float)
    return values / peak * 100.0


def format_hkl(hkl: str | None) -> str | None:
    """Compact Miller label: '0 0 0 3' -> '(003)', '1 0 -1 4' -> '(104)', '10 2 1' -> '(10 2 1)'."""
    if not hkl:
        return None
    text = hkl.strip()
    if not text or text == "-":
        return None
    nums = [int(tok) for tok in _HKL_INT_RE.findall(text)]
    if len(nums) == 4:  # Bravais-Miller (h k i l) -> (h k l)
        h, k, i, l = nums
        # Pick the conventional representative among 3-fold cyclic permutations of (h, k, i)
        # and Friedel pairs (valid for every trigonal/hexagonal Laue class): (2 -1 -1 0) -> (110).
        options = [(h, k, i, l), (k, i, h, l), (i, h, k, l)]
        options += [(-a, -b, -c, -d) for a, b, c, d in options]
        preferred = [o for o in options if o[0] >= 0 and o[1] >= 0]
        preferred.sort(key=lambda o: (o[3] < 0, -o[0]))
        h, k, _, l = preferred[0] if preferred else (h, k, i, l)
        nums = [h, k, l]
    if len(nums) != 3:
        return f"({text.strip('()')})"
    sep = " " if any(abs(n) >= 10 for n in nums) else ""
    return "(" + sep.join(str(n) for n in nums) + ")"


def _profile_arrays(report: AnalysisReport) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    pts = report.raw_profile_points
    x = np.asarray([p[0] for p in pts], dtype=float)
    y = np.asarray([p[1] for p in pts], dtype=float)
    bg_pts = report.metadata.get("background_points") or []
    bg = None
    if bg_pts and len(bg_pts) == len(pts):
        bg = np.asarray([b[1] for b in bg_pts], dtype=float)
    return x, y, bg


def _net_normalized_curve(report: AnalysisReport) -> tuple[np.ndarray, np.ndarray]:
    """Background-subtracted (if available) intensity normalized to 0-100 %."""
    x, y, bg = _profile_arrays(report)
    net = np.maximum(0.0, y - bg) if bg is not None else y - float(np.min(y)) if y.size else y
    return x, _normalize_100(net)


def _phase_lookup(report: AnalysisReport) -> dict[str, Phase]:
    lookup: dict[str, Phase] = {}
    for pm in list(report.phase_matches) + list(report.impurity_phase_matches):
        lookup.setdefault(pm.phase.phase_id, pm.phase)
    return lookup


def _assign_label_levels(xs: list[float], min_gap: float) -> list[int]:
    """Greedy interval colouring: labels closer than ``min_gap`` never share a level."""
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    levels = [0] * len(xs)
    last_x_on_level: dict[int, float] = {}
    for idx in order:
        level = 0
        while level in last_x_on_level and xs[idx] - last_x_on_level[level] < min_gap:
            level += 1
        levels[idx] = level
        last_x_on_level[level] = xs[idx]
    return levels


def _apply_base_style(fig: go.Figure) -> None:
    """Shared instrument look: Pretendard, white surface, whisper grid, maximal data-ink ratio."""
    fig.update_layout(
        template="plotly_white",
        font=BASE_FONT,
        hoverlabel=dict(
            bgcolor="#FFFFFF", bordercolor=HAIRLINE, align="left",
            font=dict(family=FONT_FAMILY, size=12, color=INK),
        ),
        legend=dict(
            font=dict(family=FONT_FAMILY, size=11.5, color=INK_2), bgcolor="rgba(255,255,255,0)",
            borderwidth=0, itemclick="toggle", itemdoubleclick="toggleothers",
        ),
        plot_bgcolor="#FFFFFF",
        paper_bgcolor="#FFFFFF",
        modebar=dict(bgcolor="rgba(255,255,255,0)", color="#A1A1AA", activecolor=INK),
        hoverdistance=24,
    )
    axis_style = dict(
        showline=True, linecolor=HAIRLINE, linewidth=1, mirror=False,
        ticks="", tickcolor=HAIRLINE, ticklen=0,
        tickfont=dict(family=FONT_FAMILY, size=11, color=INK_3),
        title_font=dict(family=FONT_FAMILY, size=11.5, color=INK_2),
        gridcolor=GRID_COLOR, gridwidth=1, zeroline=False,
    )
    fig.update_xaxes(**axis_style)
    fig.update_yaxes(**axis_style)


def _empty_figure(message: str, height: int = 260) -> go.Figure:
    fig = go.Figure()
    fig.add_annotation(
        text=message, showarrow=False, x=0.5, y=0.5, xref="paper", yref="paper",
        font=dict(family=FONT_FAMILY, size=13, color=INK_2),
    )
    _apply_base_style(fig)
    fig.update_layout(
        height=height, margin=dict(l=20, r=20, t=20, b=20),
        xaxis=dict(visible=False), yaxis=dict(visible=False),
    )
    return fig


def _add_noise_band(
    fig: go.Figure,
    report: AnalysisReport,
    net_mode: bool,
    ref_max: float,
    y_scale: str,
    lang: str,
) -> tuple[float | None, float | None, float | None, float | None]:
    """Amber ``k·σ`` detection band on row 1; returns ``(band_top, right_x, right_y, snr_k)``.

    Rows of ``noise_threshold_points`` are ``[two_theta, background, k_sigma]``. Net mode draws
    ``[0, kσ]``, raw mode ``[bg, bg + kσ]``; both bounds use the curve's own ``ref_max``.
    """
    rows = report.metadata.get("noise_threshold_points") or []
    if not rows or ref_max <= 0:
        return None, None, None, None
    pts = np.asarray([[float(r[0]), float(r[1]), float(r[2])] for r in rows if len(r) >= 3], dtype=float)
    if pts.size == 0:
        return None, None, None, None
    tt, bg, k_sigma = pts[:, 0], pts[:, 1], pts[:, 2]
    if net_mode:
        lower = np.zeros_like(k_sigma)
        upper = k_sigma
    else:
        lower = bg
        upper = bg + k_sigma
    lower_t = _transform(lower * 100.0 / ref_max, y_scale)
    upper_t = _transform(upper * 100.0 / ref_max, y_scale)
    sq = report.metadata.get("signal_quality") or {}
    params = report.metadata.get("analysis_params") or {}
    raw_snr_k = sq.get("snr_k") if sq.get("snr_k") is not None else params.get("snr_k")
    snr_k = float(raw_snr_k) if raw_snr_k is not None else None
    name = t(lang, "ch_noise_band")
    hover_label = f"{name} ({snr_k:.1f}σ)" if snr_k is not None else name
    fig.add_trace(
        go.Scatter(
            x=tt, y=lower_t, mode="lines", line=dict(width=0, color=NOISE_BAND_LINE),
            legendgroup="noise_band", showlegend=False, hoverinfo="skip", name=name,
        ),
        row=1, col=1,
    )
    fig.add_trace(
        go.Scatter(
            x=tt, y=upper_t, mode="lines", fill="tonexty", fillcolor=NOISE_BAND_FILL,
            line=dict(color=NOISE_BAND_LINE, width=1.6, dash="dash"),
            legendgroup="noise_band", name=name,
            hovertemplate=f"{hover_label}<br>2θ %{{x:.3f}}°<br>%{{y:.2f}}<extra></extra>",
        ),
        row=1, col=1,
    )
    finite_mask = np.isfinite(upper_t)
    if not np.any(finite_mask):
        return None, None, None, snr_k
    band_top = float(np.max(upper_t[finite_mask]))
    right_idx = int(np.where(finite_mask)[0][-1])
    return band_top, float(tt[right_idx]), float(upper_t[right_idx]), snr_k


# --------------------------------------------------------------------------- 1. diffraction
def build_diffraction_figure(
    report: AnalysisReport,
    selected_phase_ids: list[str],
    show_raw: bool = False,
    show_background: bool = True,
    y_scale: str = "linear",
    lang: str = "ko",
    show_noise_band: bool = True,
    show_rejected: bool = True,
) -> go.Figure:
    """Measured pattern + role-coded peak markers (row 1) and reference stick overlay (row 2).

    Noise-aware overlays (profile input only): the ``k·σ`` detection band, the amorphous halo
    window and the suppressed noise candidates, all in the same normalization as the curve.
    """
    y_scale = y_scale if y_scale in _SCALE_KEYS else "linear"
    vm = build_dashboard_view_model(report)
    peak_rows = vm["peak_rows"]  # same order as report.matching_peaks
    sq = vm.get("signal_quality") or {}
    skipped_reason = vm.get("matching_skipped_reason")

    fig = make_subplots(
        rows=2, cols=1, shared_xaxes=True, row_heights=[0.70, 0.30], vertical_spacing=0.06,
    )

    # ---- Row 1: measured profile --------------------------------------------------
    is_profile = bool(report.raw_profile_points)
    curve_x: np.ndarray | None = None
    curve_y: np.ndarray | None = None
    band_top: float | None = None
    band_right_x: float | None = None
    band_right_y: float | None = None
    band_snr_k: float | None = None
    measured = t(lang, "ch_measured")
    if is_profile:
        x, y, bg = _profile_arrays(report)
        net_mode = not show_raw and bg is not None
        if net_mode:
            net = np.maximum(0.0, y - bg)
            ref_max = float(np.max(net)) if net.size else 0.0
        else:
            ref_max = float(np.max(y)) if y.size else 0.0
        if show_noise_band:
            band_top, band_right_x, band_right_y, band_snr_k = _add_noise_band(
                fig, report, net_mode, ref_max, y_scale, lang,
            )
        if net_mode:
            curve_x, norm = _net_normalized_curve(report)
            curve_y = _transform(norm, y_scale)
            curve_name = t(lang, "ch_measured_bg")
        else:
            y_max = ref_max if y.size else 1.0
            curve_x = x
            curve_y = _transform(_normalize_100(y, y_max), y_scale)
            curve_name = t(lang, "ch_measured_raw")
            if show_background and bg is not None:
                baseline = t(lang, "ch_baseline")
                fig.add_trace(
                    go.Scatter(
                        x=x, y=_transform(_normalize_100(bg, y_max), y_scale),
                        mode="lines", name=baseline,
                        line=dict(color=BASELINE_COLOR, width=1.4, dash="dot"),
                        hovertemplate=f"{baseline}<br>2θ %{{x:.3f}}°<br>%{{y:.2f}}<extra></extra>",
                    ),
                    row=1, col=1,
                )
        fig.add_trace(
            go.Scatter(
                x=curve_x, y=curve_y, mode="lines", name=curve_name,
                line=dict(color=MEASURED_COLOR, width=1.9),
                hovertemplate=f"2θ %{{x:.3f}}°<br>I %{{y:.2f}}<extra>{measured}</extra>",
            ),
            row=1, col=1,
        )
    else:
        # Peak-list input: draw observed sticks.
        xs, ys = [], []
        for peak in report.matching_peaks:
            top = float(_transform(np.array([peak.relative_intensity]), y_scale)[0])
            base = float(_transform(np.array([0.0]), y_scale)[0])
            xs += [peak.two_theta, peak.two_theta, None]
            ys += [base, top, None]
        fig.add_trace(
            go.Scatter(x=xs, y=ys, mode="lines", name=t(lang, "ch_peaklist"),
                       line=dict(color=MEASURED_COLOR, width=2.0), hoverinfo="skip"),
            row=1, col=1,
        )

    # ---- Row 1: role-coded peak markers -------------------------------------------
    def _marker_y(two_theta: float, rel_i: float) -> float:
        if curve_x is not None and curve_y is not None and curve_x.size:
            window = np.abs(curve_x - two_theta) <= 0.06
            if np.any(window):
                return float(np.max(curve_y[window]))
            return float(np.interp(two_theta, curve_x, curve_y))
        return float(_transform(np.array([rel_i]), y_scale)[0])

    peak_points: list[dict[str, Any]] = []
    for peak, row in zip(report.matching_peaks, peak_rows):
        hkl_label = format_hkl(row.get("Primary/Impurity (hkl)"))
        peak_points.append(
            {
                "x": peak.two_theta,
                "y": _marker_y(peak.two_theta, peak.relative_intensity),
                "d": peak.d_spacing,
                "rel": peak.relative_intensity,
                "role": row["Role"],
                "hkl": hkl_label or "-",
                "assign": row.get("Candidate Assignments", ""),
            }
        )

    role_word = t(lang, "ch_role")
    rel_word = "상대 강도" if lang == "ko" else "Rel.I"
    for role, style in ROLE_STYLES.items():
        pts = [p for p in peak_points if p["role"] == role]
        if not pts:
            continue
        shown_role = role_label(role, lang)
        fig.add_trace(
            go.Scatter(
                x=[p["x"] for p in pts],
                y=[p["y"] for p in pts],
                mode="markers",
                name=t(lang, "ch_peaks_suffix", role=shown_role),
                marker=dict(
                    color=style["color"], symbol=style["symbol"], size=style["size"],
                    line=dict(color=style["line"], width=1.2),
                ),
                customdata=[[p["d"], p["rel"], shown_role, p["hkl"], p["assign"]] for p in pts],
                hovertemplate=(
                    "<b>2θ %{x:.3f}°</b><br>d %{customdata[0]:.4f} Å<br>"
                    f"{rel_word} %{{customdata[1]:.1f}} %<br>{role_word}: %{{customdata[2]}}<br>"
                    "hkl: %{customdata[3]}<br><span style='font-size:11px'>%{customdata[4]}</span>"
                    "<extra></extra>"
                ),
            ),
            row=1, col=1,
        )

    # ---- Row 1: masked (excluded) peaks — muted grey crosses, never matched --------
    excluded_peaks = list(report.metadata.get("excluded_peaks") or [])
    if excluded_peaks:
        excluded_name = t(lang, "ch_excluded_peaks")
        excluded_status = t(lang, "ch_excluded_status")
        intensity_word = t(lang, "ch_orig_intensity")
        fig.add_trace(
            go.Scatter(
                x=[p.two_theta for p in excluded_peaks],
                y=[_marker_y(p.two_theta, p.relative_intensity) for p in excluded_peaks],
                mode="markers",
                name=excluded_name,
                marker=dict(
                    color=EXCLUDED_COLOR, symbol="x", size=9,
                    line=dict(color=EXCLUDED_LINE, width=1.0),
                ),
                customdata=[[p.d_spacing, p.intensity, p.relative_intensity] for p in excluded_peaks],
                hovertemplate=(
                    "<b>2θ %{x:.3f}°</b><br>d %{customdata[0]:.4f} Å<br>"
                    f"{intensity_word} %{{customdata[1]:.1f}} (%{{customdata[2]:.1f}} %)<br>"
                    f"{excluded_status}<extra></extra>"
                ),
            ),
            row=1, col=1,
        )

    # ---- Row 1: suppressed noise candidates — small muted markers, never matched ---
    rejected = list(vm.get("rejected_noise_peaks") or [])
    if is_profile and show_rejected and rejected and not sq.get("coarse_grid"):
        if len(rejected) > MAX_REJECTED_MARKERS:
            rejected = sorted(rejected, key=lambda r: float(r.get("snr") or 0.0), reverse=True)[:MAX_REJECTED_MARKERS]
        i_ref = max(float(sq.get("i_ref") or 0.0), 1e-12)
        reason_word = t(lang, "ch_rejected_reason")
        rejected_name = t(lang, "ch_rejected_noise")
        fig.add_trace(
            go.Scatter(
                x=[float(r["two_theta"]) for r in rejected],
                y=[
                    _marker_y(float(r["two_theta"]), 100.0 * float(r.get("intensity") or 0.0) / i_ref)
                    for r in rejected
                ],
                mode="markers",
                name=rejected_name,
                marker=dict(color=REJECTED_COLOR, symbol="x-thin", size=6,
                            line=dict(color=REJECTED_COLOR, width=1.0)),
                customdata=[
                    [float(r.get("snr") or 0.0), float(r.get("fwhm_deg") or 0.0),
                     t(lang, f"rej_reason_{r.get('reason', 'snr')}")]
                    for r in rejected
                ],
                hovertemplate=(
                    f"<b>{rejected_name}</b><br>2θ %{{x:.3f}}°<br>SNR %{{customdata[0]:.1f}}<br>"
                    f"FWHM %{{customdata[1]:.3f}}°<br>{reason_word}: %{{customdata[2]}}<extra></extra>"
                ),
            ),
            row=1, col=1,
        )

    # ---- Row 1: amorphous halo window -------------------------------------------
    halo = sq.get("halo") or None
    if is_profile and halo:
        center = float(halo.get("center_2theta") or 0.0)
        half = float(halo.get("fwhm_deg") or 0.0) / 2.0
        lo = float(halo.get("lo_2theta") or (center - half))
        hi = float(halo.get("hi_2theta") or (center + half))
        if hi > lo:
            fig.add_vrect(
                x0=lo, x1=hi, fillcolor=HALO_FILL, line_width=0, layer="below", row=1, col=1,
                annotation_text=f"{t(lang, 'ch_amorphous_halo')} ~{center:.1f}°",
                annotation_position="top left",
                annotation_font=dict(family=FONT_FAMILY, size=11, color=INK_3),
            )

    # ---- Row 1: collision-free annotations on a label rail above the data --------
    all_y = [p["y"] for p in peak_points]
    floor = float(_transform(np.array([0.0]), y_scale)[0])  # 0 (linear/sqrt) or -1 (log10 of 0.1)
    if curve_y is not None and curve_y.size:
        y_top = float(np.max(curve_y))
        y_bottom = float(np.min(curve_y)) if y_scale == "log" else min(floor, float(np.min(curve_y)))
    else:
        y_top = max(all_y) if all_y else 100.0
        y_bottom = floor
    if band_top is not None and np.isfinite(band_top):
        if y_scale in ("linear", "sqrt") and y_top > 0:
            y_top = max(y_top, min(band_top, y_top * 1.45))
        else:
            y_top = max(y_top, band_top)
    span = max(y_top - y_bottom, 1e-6)

    strongest = sorted(peak_points, key=lambda p: p["rel"], reverse=True)[:LABEL_COUNT]
    levels = _assign_label_levels([p["x"] for p in strongest], LABEL_MIN_GAP_DEG)
    level_count = (max(levels) + 1) if levels else 0
    rail_base = y_top + span * 0.10
    rail_step = span * 0.11
    for point, level in zip(strongest, levels):
        label = point["hkl"] if point["hkl"] != "-" else f"{point['x']:.2f}°"
        color = ROLE_STYLES.get(point["role"], ROLE_STYLES["Candidate"])["color"]
        fig.add_annotation(
            x=point["x"], y=point["y"],
            ax=point["x"], ay=rail_base + level * rail_step,
            xref="x", yref="y", axref="x", ayref="y",
            text=label, showarrow=True, arrowhead=0, arrowwidth=0.8, arrowcolor=LEADER,
            standoff=4, font=dict(family=FONT_FAMILY, size=11, color=color),
            bgcolor="rgba(255,255,255,0.94)", borderpad=1,
        )
    y_range_top = rail_base + max(level_count - 1, 0) * rail_step + span * 0.09
    if (
        show_noise_band
        and band_snr_k is not None
        and band_right_x is not None
        and band_right_y is not None
        and np.isfinite(band_right_y)
    ):
        fig.add_annotation(
            x=band_right_x,
            y=min(band_right_y, y_range_top * 0.96),
            xref="x", yref="y",
            xanchor="right", yanchor="bottom",
            text=f"{band_snr_k:.1f}σ",
            showarrow=False,
            font=dict(family=FONT_FAMILY, size=11, color=NOISE_LABEL_COLOR),
            bgcolor="rgba(255, 251, 235, 0.92)",
            bordercolor=NOISE_BAND_LINE,
            borderwidth=1,
            borderpad=2,
        )
    fig.update_yaxes(
        title_text=t(lang, _SCALE_KEYS[y_scale]), range=[y_bottom - span * 0.02, y_range_top],
        row=1, col=1,
    )

    # ---- Row 2: reference stick overlay -------------------------------------------
    phases = _phase_lookup(report)
    if is_profile and curve_x is not None and curve_x.size:
        x_lo, x_hi = float(np.min(curve_x)), float(np.max(curve_x))
    elif report.matching_peaks:
        listed = [p.two_theta for p in report.matching_peaks] + [p.two_theta for p in excluded_peaks]
        x_lo = min(listed) - 3.0
        x_hi = max(listed) + 3.0
    else:
        x_lo, x_hi = 5.0, 90.0

    iref = t(lang, "ch_iref")
    drawn = 0
    for idx, phase_id in enumerate(selected_phase_ids or []):
        phase = phases.get(phase_id)
        if phase is None:
            continue
        color = PHASE_COLORS[idx % len(PHASE_COLORS)]
        symbol = PHASE_SYMBOLS[idx % len(PHASE_SYMBOLS)]
        ref_peaks = [rp for rp in phase.peaks if x_lo - 0.5 <= rp.two_theta <= x_hi + 0.5]
        if not ref_peaks:
            continue
        drawn += 1
        legend_name = f"{phase.name}" + (f" [{phase.formula}]" if phase.formula else "")
        xs, ys = [], []
        for rp in ref_peaks:
            xs += [rp.two_theta, rp.two_theta, None]
            ys += [0.0, rp.relative_intensity, None]
        fig.add_trace(
            go.Scatter(
                x=xs, y=ys, mode="lines", legendgroup=phase_id, name=legend_name,
                line=dict(color=color, width=1.8), opacity=0.9, hoverinfo="skip",
            ),
            row=2, col=1,
        )
        fig.add_trace(
            go.Scatter(
                x=[rp.two_theta for rp in ref_peaks],
                y=[rp.relative_intensity for rp in ref_peaks],
                mode="markers", legendgroup=phase_id, showlegend=False, name=legend_name,
                marker=dict(color=color, symbol=symbol, size=6),
                customdata=[
                    [phase.name, rp.d_spacing or 0.0, format_hkl(rp.hkl) or "-"] for rp in ref_peaks
                ],
                hovertemplate=(
                    "<b>%{customdata[0]}</b><br>2θ %{x:.3f}°<br>d %{customdata[1]:.4f} Å<br>"
                    f"{iref} %{{y:.1f}}<br>hkl: %{{customdata[2]}}<extra></extra>"
                ),
            ),
            row=2, col=1,
        )
    if drawn == 0:
        fig.add_annotation(
            text=t(lang, "ch_matching_skipped") if skipped_reason else t(lang, "ch_select_ref"),
            x=0.5, y=0.13, xref="paper", yref="paper", showarrow=False,
            font=dict(family=FONT_FAMILY, size=12, color=INK_2),
        )
    fig.update_yaxes(title_text=iref, range=[0, 108], row=2, col=1)

    # ---- Layout ------------------------------------------------------------------
    _apply_base_style(fig)
    fig.update_xaxes(
        range=[x_lo, x_hi], showgrid=True, gridcolor=GRID_COLOR, zeroline=False,
        showspikes=True, spikemode="across", spikesnap="cursor", spikethickness=1,
        spikecolor=SPIKE_COLOR, spikedash="dot",
    )
    fig.update_yaxes(showgrid=True, gridcolor=GRID_COLOR, zeroline=False, showline=False)
    fig.update_xaxes(title_text="2θ (°)", row=2, col=1)
    fig.update_layout(
        height=640,
        margin=dict(l=64, r=24, t=64, b=56),
        hovermode="closest",
        legend=dict(orientation="h", x=0.0, xanchor="left", y=1.06, yanchor="bottom"),
    )
    return fig


# --------------------------------------------------------------------------- 2. candidates
def build_candidate_bar_figure(report: AnalysisReport, lang: str = "ko") -> go.Figure:
    vm = build_dashboard_view_model(report)
    rows = vm["candidate_rows"]
    if not rows:
        return _empty_figure(t(lang, "ch_no_candidate"))

    def _label(row: dict[str, Any]) -> str:
        name = str(row["Phase"])
        name = name if len(name) <= 34 else name[:33] + "…"
        return f"#{row['Rank']} {name}"

    labels = [_label(r) for r in rows]
    # Monochrome cobalt ramp: the ranking reads as one instrument scale, not a rainbow.
    metrics = (
        ("Score", "ch_score", COBALT),
        ("Coverage", "ch_coverage", "#6B8BD6"),
        ("Obs. Support", "ch_support", "#B7C5E8"),
    )
    formula_word = t(lang, "ch_formula")
    matched_word = t(lang, "ch_matched_peaks")
    fig = go.Figure()
    for metric, label_key, color in metrics:
        shown = t(lang, label_key)
        values = [float(r[metric]) for r in rows]
        fig.add_trace(
            go.Bar(
                y=labels, x=values, name=shown, orientation="h", marker_color=color,
                text=[f"{v:.2f}" for v in values], textposition="outside", cliponaxis=False,
                textfont=dict(family=FONT_FAMILY, size=11, color=INK_2),
                customdata=[[r["Formula"], r["Matched Peaks"]] for r in rows],
                hovertemplate=(
                    "<b>%{y}</b><br>" + shown + ": %{x:.3f}<br>" + formula_word + ": %{customdata[0]}"
                    "<br>" + matched_word + ": %{customdata[1]}<extra></extra>"
                ),
            )
        )
    n = len(rows)
    _apply_base_style(fig)
    fig.update_layout(
        barmode="group",
        height=max(260, 56 * n + 96),
        margin=dict(l=10, r=40, t=48, b=40),
        bargap=0.28,
        bargroupgap=0.06,
        legend=dict(orientation="h", x=0.0, y=1.02, yanchor="bottom"),
        xaxis=dict(range=[0, 1.12], title=t(lang, "ch_value01"), gridcolor=GRID_COLOR),
        yaxis=dict(autorange="reversed", automargin=True),
    )
    return fig


# --------------------------------------------------------------------------- 3. Scherrer
def build_scherrer_figure(fwhm_rows: list[dict[str, Any]], lang: str = "ko") -> go.Figure:
    rows = sorted(
        [r for r in (fwhm_rows or []) if r.get("fwhm_deg") is not None],
        key=lambda r: float(r["two_theta"]),
    )
    if not rows:
        return _empty_figure(t(lang, "ch_no_fwhm"))

    x = [float(r["two_theta"]) for r in rows]
    fwhm = [float(r["fwhm_deg"]) for r in rows]
    sizes = [r.get("crystallite_size_nm") for r in rows]
    net_word = t(lang, "ch_net_fwhm")
    fwhm_name = "FWHM 반치폭 (°)" if lang == "ko" else "FWHM (°)"

    fig = make_subplots(specs=[[{"secondary_y": True}]])
    fig.add_trace(
        go.Scatter(
            x=x, y=fwhm, mode="lines+markers", name=fwhm_name,
            line=dict(color=COBALT, width=1.6), marker=dict(size=8, color=COBALT),
            customdata=[[r.get("net_fwhm_deg")] for r in rows],
            hovertemplate=f"2θ %{{x:.2f}}°<br>FWHM %{{y:.4f}}°<br>{net_word} %{{customdata[0]}}°<extra></extra>",
        ),
        secondary_y=False,
    )
    size_x = [xi for xi, s in zip(x, sizes) if s is not None]
    size_y = [float(s) for s in sizes if s is not None]
    if size_y:
        fig.add_trace(
            go.Scatter(
                x=size_x, y=size_y, mode="markers", name=t(lang, "ch_scherrer_d"),
                marker=dict(size=10, symbol="diamond", color=IMPURITY, line=dict(color="#FFFFFF", width=1)),
                hovertemplate="2θ %{x:.2f}°<br>D %{y:.1f} nm<extra></extra>",
            ),
            secondary_y=True,
        )
        mean_d = float(np.mean(size_y))
        fig.add_trace(
            go.Scatter(
                x=[min(x) - 1.0, max(x) + 1.0], y=[mean_d, mean_d], mode="lines",
                name=t(lang, "ch_mean_d", d=mean_d), line=dict(color="#E8A87C", width=1.2, dash="dash"),
                hoverinfo="skip",
            ),
            secondary_y=True,
        )
    _apply_base_style(fig)
    fig.update_xaxes(title_text="2θ (°)", gridcolor=GRID_COLOR)
    fig.update_yaxes(title_text=fwhm_name, secondary_y=False, gridcolor=GRID_COLOR, rangemode="tozero")
    fig.update_yaxes(title_text=t(lang, "ch_size_axis"), secondary_y=True, showgrid=False, rangemode="tozero")
    fig.update_layout(
        height=380,
        margin=dict(l=60, r=60, t=48, b=48),
        legend=dict(orientation="h", x=0.0, y=1.04, yanchor="bottom"),
        hovermode="closest",
    )
    return fig


# --------------------------------------------------------------------------- 4. comparison
def build_comparison_figure(
    reports: list[AnalysisReport],
    labels: list[str],
    vertical_offset: float = 35.0,
    normalize: bool = True,
    lang: str = "ko",
) -> go.Figure:
    if not reports:
        return _empty_figure(t(lang, "ch_no_patterns"))

    curves: list[tuple[np.ndarray, np.ndarray, bool]] = []
    for rep in reports:
        if rep.raw_profile_points:
            x, y, bg = _profile_arrays(rep)
            net = np.maximum(0.0, y - bg) if bg is not None else y - float(np.min(y))
            curves.append((x, net, True))
        else:
            x = np.asarray([p.two_theta for p in rep.matching_peaks], dtype=float)
            y = np.asarray([p.relative_intensity for p in rep.matching_peaks], dtype=float)
            curves.append((x, y, False))

    global_max = max((float(np.max(c[1])) for c in curves if c[1].size), default=1.0) or 1.0
    offset_unit = vertical_offset if normalize else vertical_offset / 100.0 * global_max

    fig = go.Figure()
    x_lo = min((float(np.min(c[0])) for c in curves if c[0].size), default=5.0)
    x_hi = max((float(np.max(c[0])) for c in curves if c[0].size), default=90.0)
    top_value = 0.0
    for idx, ((x, y, is_profile), label) in enumerate(zip(curves, labels)):
        color = SAMPLE_COLORS[idx % len(SAMPLE_COLORS)]
        values = _normalize_100(y) if normalize else y
        shift = idx * offset_unit
        if is_profile:
            fig.add_trace(
                go.Scatter(
                    x=x, y=values + shift, mode="lines", name=label,
                    line=dict(color=color, width=1.7),
                    customdata=values,
                    hovertemplate=f"<b>{label}</b><br>2θ %{{x:.3f}}°<br>I %{{customdata:.1f}}<extra></extra>",
                )
            )
        else:
            xs, ys = [], []
            for xi, yi in zip(x, values):
                xs += [xi, xi, None]
                ys += [shift, yi + shift, None]
            fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", name=label, line=dict(color=color, width=2)))
        top_value = max(top_value, float(np.max(values)) + shift if values.size else shift)
        # Sample label pinned to the right edge so it never sits on the low-angle (003) peak.
        fig.add_annotation(
            x=x_hi, y=shift + (0.06 * (100.0 if normalize else global_max)),
            xref="x", yref="y", text=f"<b>{label}</b>", showarrow=False, xshift=-6,
            xanchor="right", yanchor="bottom", font=dict(family=FONT_FAMILY, size=12, color=color),
            bgcolor="rgba(255,255,255,0.88)",
        )

    # Guide lines at the reference sample's strongest peaks.
    ref = reports[0]
    hkl_by_theta: dict[float, str] = {}
    if ref.phase_matches:
        for aln in ref.phase_matches[0].matched_peaks:
            label_hkl = format_hkl(aln.hkl)
            if label_hkl:
                hkl_by_theta[round(aln.observed_two_theta, 2)] = label_hkl
    guide_peaks = sorted(ref.matching_peaks, key=lambda p: p.relative_intensity, reverse=True)[:10]
    guide_x = sorted(p.two_theta for p in guide_peaks)
    levels = _assign_label_levels(guide_x, 2.4)
    unit = 100.0 if normalize else global_max
    label_base = top_value + 0.07 * unit
    step = 0.08 * unit
    y_max_plot = label_base + 0.10 * unit
    for gx, level in zip(guide_x, levels):
        fig.add_shape(
            type="line", x0=gx, x1=gx, y0=0, y1=label_base, xref="x", yref="y",
            line=dict(color=SPIKE_COLOR, width=1, dash="dot"), opacity=0.55, layer="below",
        )
        fig.add_annotation(
            x=gx, y=label_base + level * step, xref="x", yref="y",
            text=hkl_by_theta.get(round(gx, 2), f"{gx:.2f}°"), showarrow=False,
            font=dict(family=FONT_FAMILY, size=11, color=INK_2), yanchor="bottom",
        )
    y_max_plot += max(levels, default=0) * step

    _apply_base_style(fig)
    fig.update_layout(
        height=max(460, 300 + 70 * len(reports)),
        margin=dict(l=64, r=24, t=64, b=56),
        hovermode="closest",
        legend=dict(orientation="h", x=0.0, y=1.04, yanchor="bottom"),
        xaxis=dict(title="2θ (°)", range=[x_lo, x_hi], gridcolor=GRID_COLOR,
                   showspikes=True, spikemode="across", spikethickness=1, spikedash="dot",
                   spikecolor=SPIKE_COLOR),
        yaxis=dict(
            title=t(lang, "ch_norm_axis") if normalize else t(lang, "ch_net_axis"),
            range=[-0.03 * y_max_plot, y_max_plot], gridcolor=GRID_COLOR, zeroline=False,
            showticklabels=not (len(reports) > 1),
        ),
    )
    return fig
