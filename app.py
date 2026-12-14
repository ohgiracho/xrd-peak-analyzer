"""XRD Peak Analyzer — Battery Materials Screening (Streamlit web app).

Run locally:  streamlit run app.py

UI language defaults to Korean (``ko``) and can be switched to English from the masthead.
Core analysis dict keys stay in English; ``xrd_analyzer.web_i18n`` translates right before display.
"""
from __future__ import annotations

import html
import json
from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

from xrd_analyzer.analysis import COMPLETENESS_MODES, run_analysis_from_text
from xrd_analyzer.battery_metrics import compare_reports
from xrd_analyzer.models import AnalysisReport
from xrd_analyzer.paths import default_reference_path
from xrd_analyzer.periodic_table import (
    FILTERABLE_ELEMENTS,
    MODE_ALLOWED,
    MODE_EXCLUDED,
    MODE_REQUIRED,
    current_element_gen,
    open_periodic_table_dialog,
    reset_element_filter_state,
    seed_dialog_state,
    summarize_element_selection,
    widget_keys as element_widget_keys,
)
from xrd_analyzer.reference_db import JADE_EXPORT_FILENAME
from xrd_analyzer.reporting import format_report
from xrd_analyzer.view_model import (
    build_dashboard_view_model,
    export_html_report,
    export_peaks_csv,
    resolve_active_primary,
)
from xrd_analyzer.web_charts import (
    PLOTLY_CONFIG,
    build_candidate_bar_figure,
    build_comparison_figure,
    build_diffraction_figure,
    build_scherrer_figure,
    format_hkl,
)
from xrd_analyzer.web_i18n import (
    DEFAULT_LANG,
    LANG_LABELS,
    LANGS,
    col,
    demo_label,
    format_cation_mixing_note,
    localize_rows,
    normalize_lang,
    quality_label,
    t,
    translate_warning,
)
from xrd_analyzer.web_styles import (
    COBALT,
    badge_html,
    element_summary_html,
    inject_custom_css,
    masthead_html,
    meta_strip_html,
    readout_cell_html,
    readout_strip_html,
)


# =============================================================================== constants
PROJECT_ROOT = Path(__file__).resolve().parent
EXAMPLES_DIR = PROJECT_ROOT / "examples"
REFERENCE_PATH = default_reference_path()

# Widget option values are stable ids; labels are translated through ``format_func``.
MODE_SINGLE = "single"
MODE_COMPARE = "compare"
SRC_DEMO = "demo"
SRC_UPLOAD = "upload"
CMP_DEMO = "demo"
CMP_UPLOAD = "upload"

DEMO_FILES: dict[str, str] = {
    "NCM622 Pristine": "demo_ncm622_pristine.txt",
    "NCM622 Cycled": "demo_ncm622_cycled.txt",
    "NaCrO2-rGO": "demo_nacro2_rgo.txt",
    "Graphite-2H": "sample_graphite_profile.txt",
    "NaCrO2 Peak List": "sample_nacro2_peaklist.txt",
}
COMPARE_DEMO = ("NCM622 Pristine", "NCM622 Cycled")
UPLOAD_TYPES = ["txt", "xy", "csv", "dat"]

ELEMENT_PRESETS: dict[str, list[str] | None] = {
    "all": [],
    "ncm": ["Li", "Ni", "Co", "Mn", "O"],
    "na": ["Na", "Cr", "O"],
    "lis": ["Li", "S", "V", "Fe", "C", "N"],
    "sulfide": ["Mo", "Ni", "Ru", "Co", "Fe", "Cu", "W", "Sn", "Ti", "V", "Mn", "Zn", "Bi", "Sb", "S"],
    "selenide": ["Mo", "Ni", "Ru", "Co", "Fe", "Cu", "W", "Sn", "Ti", "V", "Mn", "Zn", "Bi", "Sb", "Se"],
    "oxide": ["Ni", "Co", "Mn", "Fe", "Mo", "Ru", "V", "W", "Ti", "Cu", "Zn", "Sn", "Al", "Cr", "Zr", "Ce", "Si", "O", "H"],
    "sse": ["Li", "Na", "La", "Zr", "Ti", "Al", "Ge", "Si", "P", "S", "Cl", "Br", "I", "In", "Y", "Sc", "O", "Ga", "Ta"],
    "sib": ["Na", "Ni", "Fe", "Mn", "V", "Cr", "C", "N", "P", "F", "O", "Ti"],
    "si": ["Si", "C"],
    "lfp": ["Li", "Fe", "P", "O"],
    "custom": None,
}
# Single source of truth shared with the periodic-table dialog (same order as before).
ELEMENTS = list(FILTERABLE_ELEMENTS)

# Known substrate / carbon reflections (Cu Kα 2θ) offered as 1-click peak masks.
MASK_PRESETS: dict[str, tuple[float, ...]] = {
    "carbon": (26.5,),
    "al": (38.5, 44.7),
    "cu": (43.3, 50.4),
}
MASK_CHIP_LIMIT = 24

SCREENING_PRESETS: dict[str, dict[str, float]] = {
    "balanced": dict(tolerance=0.25, min_rel=5.0, min_prom=3.0, min_sep=0.25, max_peaks=30, top=5,
                     snr_k=3.0, bg_w_half=1.25),
    "strict": dict(tolerance=0.20, min_rel=8.0, min_prom=5.0, min_sep=0.30, max_peaks=20, top=5,
                   snr_k=4.0, bg_w_half=1.25),
    "broad_shift": dict(tolerance=0.40, min_rel=8.0, min_prom=4.0, min_sep=0.40, max_peaks=20, top=6,
                        snr_k=3.0, bg_w_half=2.5),
    "low_crystallinity": dict(tolerance=0.40, min_rel=3.0, min_prom=2.0, min_sep=0.40, max_peaks=20, top=6,
                              snr_k=3.0, bg_w_half=4.0),
    "sensitive": dict(tolerance=0.30, min_rel=2.0, min_prom=1.5, min_sep=0.20, max_peaks=40, top=8,
                      snr_k=2.5, bg_w_half=1.25),
}
FORCE_MATCH_KEY = "force_match_amorphous"
REGIME_BADGES = {"crystalline": "green", "low_crystallinity": "orange", "amorphous": "gray"}
SNR_K_MIN = 1.0
SNR_K_MAX = 15.0
SNR_K_STEP = 0.5
WAVELENGTHS: dict[str, float | None] = {
    "Cu Kα 1.5406 Å": 1.5406,
    "Co Kα 1.7889 Å": 1.7889,
    "Mo Kα 0.7107 Å": 0.7107,
    "custom": None,
}
INPUT_KINDS = {"auto": "kind_auto", "profile": "kind_profile", "peak-list": "kind_peak_list"}
Y_SCALES = {"linear": "scale_linear", "sqrt": "scale_sqrt", "log": "scale_log"}
CURVE_MODES = {"bg": "curve_bg", "raw": "curve_raw"}


# =============================================================================== utilities
def decode_upload(raw: bytes) -> str:
    for encoding in ("utf-8-sig", "cp949", "latin-1"):
        try:
            return raw.decode(encoding)
        except UnicodeDecodeError:
            continue
    return raw.decode("utf-8", errors="replace")


@st.cache_data(show_spinner=False, max_entries=48)
def cached_analysis(text: str, source_name: str, params: dict[str, Any], _schema: str = "v10") -> AnalysisReport:
    return run_analysis_from_text(text=text, source_name=source_name, reference_path=REFERENCE_PATH, **params)


@st.cache_data(show_spinner=False)
def read_demo(file_name: str) -> str:
    return (EXAMPLES_DIR / file_name).read_text(encoding="utf-8")


def pretty_df(rows: list[dict[str, Any]], lang: str) -> pd.DataFrame:
    """Localized display frame (column names + categorical values); core rows are untouched."""
    return pd.DataFrame(localize_rows(rows, lang))


def esc(value: Any) -> str:
    return html.escape(str(value))


def fmt(value: Any, digits: int = 3, unit: str = "") -> str:
    if value is None:
        return "—"
    try:
        return f"{float(value):.{digits}f}{unit}"
    except (TypeError, ValueError):
        return str(value)


def current_lang() -> str:
    return normalize_lang(st.session_state.get("lang", DEFAULT_LANG))


def _canon(options: list[str], state_key: str, default: str) -> str:
    """Language-independent canonical value of a choice (survives language-keyed widget swaps)."""
    val = st.session_state.get(state_key, default)
    return val if val in options else default


def _canon_idx(options: list[str], state_key: str, default: str) -> int:
    return options.index(_canon(options, state_key, default))


def segmented(
    label: str,
    options: list[str],
    *,
    state_key: str,
    widget_key: str,
    default: str,
    format_func: Any,
    width: str = "stretch",
    label_visibility: str = "collapsed",
    disabled: bool = False,
    container: Any = None,
) -> str:
    """Single-select ``st.segmented_control`` that can never be empty and survives KO↔EN swaps.

    The widget key carries the language (``..._{lang}``) so labels re-render cleanly; the canonical
    value lives in ``state_key`` and seeds the new widget's ``default``. ``required=True`` blocks
    deselection in the UI and ``val or default`` guards any stale/None value.
    """
    dg = container if container is not None else st
    canon = _canon(options, state_key, default)
    val = dg.segmented_control(
        label, options, selection_mode="single", default=canon, required=True,
        format_func=format_func, key=widget_key, label_visibility=label_visibility,
        width=width, disabled=disabled,
    )
    val = val or canon
    if val not in options:
        val = canon
    st.session_state[state_key] = val
    return val


def jade_db_available() -> bool:
    return REFERENCE_PATH.is_dir() and (REFERENCE_PATH / JADE_EXPORT_FILENAME).exists()


def quiet_note(text: str, key: str) -> None:
    """Neutral zinc note for non-semantic guidance (blue st.info would compete with chart colour)."""
    with st.container(key=f"xrd_note_{key}"):
        st.markdown(text)


def enable_force_match() -> None:
    """on_click for the 'force phase matching' card button (runs before the checkbox is re-created)."""
    st.session_state[FORCE_MATCH_KEY] = True


def _sync_snr_k_for_preset(screening_key: str) -> float:
    """Keep ``_snr_k`` and the sidebar widget key ``snr_{screening_key}`` synchronized."""
    default_k = float(SCREENING_PRESETS[screening_key]["snr_k"])
    widget_key = f"snr_{screening_key}"
    if st.session_state.get("_snr_k_preset") != screening_key:
        st.session_state["_snr_k_preset"] = screening_key
        st.session_state["_snr_k"] = default_k
        st.session_state[widget_key] = default_k
    elif widget_key not in st.session_state:
        st.session_state[widget_key] = float(st.session_state.get("_snr_k", default_k))
    else:
        st.session_state["_snr_k"] = float(st.session_state[widget_key])
    return float(st.session_state["_snr_k"])


def _on_sidebar_snr_change(screening_key: str) -> None:
    st.session_state["_snr_k"] = float(st.session_state[f"snr_{screening_key}"])


def _step_snr_k(delta: float, screening_key: str) -> None:
    default_k = float(SCREENING_PRESETS.get(screening_key, SCREENING_PRESETS["balanced"])["snr_k"])
    cur = float(st.session_state.get("_snr_k", default_k))
    new_val = round(min(SNR_K_MAX, max(SNR_K_MIN, cur + delta)), 2)
    st.session_state["_snr_k"] = new_val
    st.session_state["_snr_k_preset"] = screening_key
    st.session_state[f"snr_{screening_key}"] = new_val
    st.session_state["show_noise_band"] = True


def _reset_snr_k(screening_key: str) -> None:
    default_k = float(SCREENING_PRESETS.get(screening_key, SCREENING_PRESETS["balanced"])["snr_k"])
    st.session_state["_snr_k"] = default_k
    st.session_state["_snr_k_preset"] = screening_key
    st.session_state[f"snr_{screening_key}"] = default_k


def _file_sig(uploaded_file: Any) -> tuple[Any, str, Any]:
    return (
        getattr(uploaded_file, "file_id", None),
        str(getattr(uploaded_file, "name", "")),
        getattr(uploaded_file, "size", None),
    )


def _build_input_signature(
    mode: str,
    source: str,
    demo: str | None,
    upload: Any,
    uploads: list[Any],
) -> tuple[Any, ...] | None:
    if mode == MODE_SINGLE:
        if source == SRC_DEMO and demo:
            return (MODE_SINGLE, SRC_DEMO, demo)
        if source == SRC_UPLOAD and upload is not None:
            return (MODE_SINGLE, SRC_UPLOAD, _file_sig(upload))
        return None
    if source == CMP_DEMO:
        return (MODE_COMPARE, CMP_DEMO, COMPARE_DEMO)
    if uploads:
        return (MODE_COMPARE, CMP_UPLOAD, tuple(_file_sig(u) for u in uploads[:4]))
    return None


def start_compare_demo() -> None:
    """Callback for the 1-click comparison button (runs before widgets are re-instantiated).

    Only the *current* language's widget keys are written; the other language's widgets are
    re-created from the canonical ``_mode`` / ``_cmp_src`` values when the user switches.
    """
    lang = current_lang()
    st.session_state["_mode"] = MODE_COMPARE
    st.session_state["_cmp_src"] = CMP_DEMO
    st.session_state[f"analysis_mode_{lang}"] = MODE_COMPARE
    st.session_state[f"compare_source_{lang}"] = CMP_DEMO


# =============================================================================== masthead
def render_masthead(lang: str) -> None:
    """Title + one-line subtitle on the left, a single KO | EN segmented control on the right."""
    if "lang" in st.session_state and st.session_state["lang"] not in LANGS:
        st.session_state["lang"] = DEFAULT_LANG  # never let a stale/None value reach the widget
    with st.container(key="xrd_masthead", horizontal=True, vertical_alignment="center", gap="medium"):
        st.markdown(masthead_html(t(lang, "app_title"), t(lang, "app_subtitle")),
                    unsafe_allow_html=True, width="stretch")
        st.segmented_control(
            "Language / 언어", list(LANGS), selection_mode="single", default=DEFAULT_LANG, required=True,
            format_func=lambda code: LANG_LABELS[code], key="lang",
            label_visibility="collapsed", width="content",
        )


def render_meta_strip(report: AnalysisReport, label: str, cfg: dict[str, Any], lang: str) -> None:
    """One quiet line above the readout: sample, profile kind, λ, peaks, library, filters."""
    kind_key = {"profile": "kind_profile", "peak-list": "kind_peak_list"}.get(report.measurement_kind)
    kind = t(lang, kind_key) if kind_key else str(report.measurement_kind)
    library = t(lang, "scope_unified_short")
    phase_count = report.metadata.get("reference_phase_count")
    if phase_count is not None:
        library = f"{library} · {t(lang, 'meta_phases', count=f'{phase_count:,}')}"
    chem = t(lang, f"chem_{cfg['preset_key']}").split(" (")[0]
    preset = t(lang, f"scr_{cfg['screening_key']}").split(" (")[0]
    items = [
        (t(lang, "meta_sample"), demo_label(label, lang)),
        ("", kind),
        (t(lang, "meta_wl"), f"{report.wavelength:.4f} Å"),
        (t(lang, "meta_peaks"), t(lang, "meta_count", n=len(report.matching_peaks))),
        (t(lang, "meta_library"), library),
        (t(lang, "meta_chem"), chem),
        (t(lang, "meta_preset"), preset),
    ]
    full = " · ".join(f"{k} {v}".strip() for k, v in items)
    st.markdown(meta_strip_html(items, title=full), unsafe_allow_html=True)


# =============================================================================== sidebar
def sb_heading(text: str, first: bool = False) -> None:
    cls = "xrd-sb-h xrd-sb-h--first" if first else "xrd-sb-h"
    st.sidebar.markdown(f'<div class="{cls}">{esc(text)}</div>', unsafe_allow_html=True)


def render_sidebar(lang: str) -> dict[str, Any]:
    sb = st.sidebar

    # ---- 1. Analysis mode ----
    sb_heading(t(lang, "sb_mode"), first=True)
    mode = segmented(
        t(lang, "sb_mode"), [MODE_SINGLE, MODE_COMPARE], state_key="_mode", widget_key=f"analysis_mode_{lang}",
        default=MODE_SINGLE, format_func=lambda v: t(lang, f"seg_mode_{v}"), container=sb,
    )

    # ---- 2. Input data ----
    sb_heading(t(lang, "sb_input"))
    inputs: list[tuple[str, str]] = []  # (label, text)
    demo: str | None = None
    upload: Any = None
    uploads: list[Any] = []
    if mode == MODE_SINGLE:
        source = segmented(
            t(lang, "sb_input"), [SRC_DEMO, SRC_UPLOAD], state_key="_single_src",
            widget_key=f"single_source_{lang}", default=SRC_DEMO,
            format_func=lambda v: t(lang, f"seg_src_{v}"), container=sb,
        )
        if source == SRC_DEMO:
            demo_opts = list(DEMO_FILES)
            demo = sb.selectbox(
                t(lang, "demo_select"), demo_opts, index=_canon_idx(demo_opts, "_demo", demo_opts[0]),
                key=f"demo_choice_{lang}",
                format_func=lambda name: demo_label(name, lang),
            )
            st.session_state["_demo"] = demo
            inputs.append((demo, read_demo(DEMO_FILES[demo])))
        else:
            upload = sb.file_uploader(t(lang, "upload_single"), type=UPLOAD_TYPES, key="single_upload")
            if upload is not None:
                inputs.append((upload.name, decode_upload(upload.getvalue())))
    else:
        source = segmented(
            t(lang, "sb_input"), [CMP_DEMO, CMP_UPLOAD], state_key="_cmp_src",
            widget_key=f"compare_source_{lang}", default=CMP_DEMO,
            format_func=lambda v: t(lang, f"seg_src_{v}"), container=sb,
        )
        if source == CMP_DEMO:
            sb.caption(t(lang, "cmp_demo_caption"))
            for label in COMPARE_DEMO:
                inputs.append((label, read_demo(DEMO_FILES[label])))
        else:
            uploads = sb.file_uploader(
                t(lang, "upload_multi"), type=UPLOAD_TYPES, accept_multiple_files=True, key="compare_upload",
            ) or []
            if len(uploads) > 4:
                sb.warning(t(lang, "upload_too_many"))
            for up in uploads[:4]:
                inputs.append((up.name, decode_upload(up.getvalue())))

    # Reset chemistry/periodic-table filter automatically when the active sample/file changes.
    input_sig = _build_input_signature(mode, source, demo, upload, uploads)
    if "_last_input_sig" not in st.session_state:
        st.session_state["_last_input_sig"] = input_sig
    else:
        prev_sig = st.session_state["_last_input_sig"]
        if prev_sig is not None and input_sig != prev_sig:
            if reset_element_filter_state(st.session_state, ELEMENT_PRESETS.keys(), LANGS, default_preset="all"):
                st.toast(t(lang, "el_reset_toast"), icon=":material/restart_alt:")
        st.session_state["_last_input_sig"] = input_sig

    # ---- 3. Chemistry filter ----
    sb_heading(t(lang, "sb_chem"))
    el_gen = current_element_gen(st.session_state)
    chem_opts = list(ELEMENT_PRESETS)
    chem_key = f"chem_preset_{lang}" if el_gen == 0 else f"chem_preset_{lang}_{el_gen}"
    preset_key = sb.selectbox(
        t(lang, "chem_preset"), chem_opts, index=_canon_idx(chem_opts, "_chem", chem_opts[0]),
        key=chem_key, label_visibility="collapsed",
        format_func=lambda v: t(lang, f"chem_{v}"),
    )
    st.session_state["_chem"] = preset_key
    preset_allowed = ELEMENT_PRESETS[preset_key]
    is_custom = preset_allowed is None
    # The multiselects are seeded through Session State (no ``default=``) so the periodic-table
    # dialog can write the same keys on Apply without triggering Streamlit's duplicate-value warning.
    el_keys = element_widget_keys(preset_key, el_gen)
    for group, initial in ((MODE_REQUIRED, []), (MODE_ALLOWED, list(preset_allowed or [])), (MODE_EXCLUDED, [])):
        if el_keys[group] not in st.session_state:
            st.session_state[el_keys[group]] = initial
    if sb.button(t(lang, "pt_open"), icon=":material/grid_view:", width="stretch", key="pt_open_btn",
                 on_click=seed_dialog_state, args=(preset_key,)):
        open_periodic_table_dialog(preset_key, lang, ELEMENTS)
    summary_slot = sb.empty()
    with sb.expander(t(lang, "fine_tune"), expanded=is_custom):
        required = st.multiselect(t(lang, "req_el"), ELEMENTS, key=el_keys[MODE_REQUIRED])
        allowed = st.multiselect(
            t(lang, "allow_el"), ELEMENTS, key=el_keys[MODE_ALLOWED], help=t(lang, "allow_help"),
        )
        excluded = st.multiselect(t(lang, "excl_el"), ELEMENTS, key=el_keys[MODE_EXCLUDED])
    el_summary = summarize_element_selection(required, allowed, excluded)
    if not el_summary["is_empty"]:
        summary_slot.markdown(
            element_summary_html([
                ("req", t(lang, "pt_legend_required"), el_summary[MODE_REQUIRED]),
                ("allow", t(lang, "pt_legend_allowed"), el_summary[MODE_ALLOWED]),
                ("excl", t(lang, "pt_legend_excluded"), el_summary[MODE_EXCLUDED]),
            ]),
            unsafe_allow_html=True,
        )

    # ---- Analysis settings (collapsed): unified DB note, preset, λ, background, exotic, Jade ----
    with sb.expander(t(lang, "sb_settings"), expanded=False):
        st.caption(t(lang, "scope_unified_note"))

        scr_opts = list(SCREENING_PRESETS)
        screening_key = st.selectbox(
            t(lang, "screening_preset"), scr_opts, index=_canon_idx(scr_opts, "_scr", scr_opts[0]),
            key=f"screening_preset_{lang}",
            format_func=lambda v: t(lang, f"scr_{v}"),
        )
        st.session_state["_scr"] = screening_key
        sp = SCREENING_PRESETS[screening_key]

        comp_opts = list(COMPLETENESS_MODES)
        completeness_mode = st.selectbox(
            t(lang, "completeness_mode"), comp_opts, index=_canon_idx(comp_opts, "_comp", "strict"),
            key=f"completeness_mode_{lang}", format_func=lambda v: t(lang, f"comp_{v}"),
            help=t(lang, "comp_help"),
        )
        st.session_state["_comp"] = completeness_mode

        wl_opts = list(WAVELENGTHS)
        wl_key = st.selectbox(
            t(lang, "wavelength"), wl_opts, index=_canon_idx(wl_opts, "_wl", wl_opts[0]),
            key=f"wavelength_choice_{lang}",
            format_func=lambda v: t(lang, "wl_custom") if v == "custom" else v,
        )
        st.session_state["_wl"] = wl_key
        wavelength = WAVELENGTHS[wl_key]
        if wavelength is None:
            wavelength = st.number_input(
                t(lang, "custom_wl"), 0.3, 3.0, 1.5406, step=0.0001, format="%.4f", key="custom_wavelength",
            )
        if abs(wavelength - 1.5406) > 1e-3:
            st.caption(t(lang, "wl_note"))

        subtract_bg = st.toggle(t(lang, "bg_toggle"), value=True, key="bg_toggle")
        exclude_exotic = st.toggle(t(lang, "exotic_toggle"), value=True, key="exotic_toggle")
        if jade_db_available():
            include_jade = st.toggle(t(lang, "jade_toggle"), value=True, key="jade_toggle",
                                     help=t(lang, "jade_help"))
            exclude_jade = not include_jade
        else:
            exclude_jade = True

    with sb.expander(t(lang, "advanced"), expanded=False):
        k = screening_key  # widget keys follow the preset so values reset when the preset changes
        tolerance = st.number_input(t(lang, "p_tol"), 0.05, 1.0, float(sp["tolerance"]), 0.01, key=f"tol_{k}")
        min_rel = st.number_input(t(lang, "p_min_rel"), 0.5, 50.0, float(sp["min_rel"]), 0.5, key=f"rel_{k}")
        min_prom = st.number_input(t(lang, "p_min_prom"), 0.5, 30.0, float(sp["min_prom"]), 0.5, key=f"prom_{k}")
        min_sep = st.number_input(t(lang, "p_min_sep"), 0.05, 2.0, float(sp["min_sep"]), 0.05, key=f"sep_{k}")
        max_peaks = st.number_input(t(lang, "p_max_peaks"), 5, 80, int(sp["max_peaks"]), 1, key=f"maxp_{k}")
        top = st.number_input(t(lang, "p_top"), 1, 15, int(sp["top"]), 1, key=f"top_{k}")
        _sync_snr_k_for_preset(k)
        snr_k = st.number_input(
            t(lang, "p_snr_k"), SNR_K_MIN, SNR_K_MAX, step=SNR_K_STEP, key=f"snr_{k}",
            on_change=_on_sidebar_snr_change, args=(k,), help=t(lang, "p_snr_k_help"),
        )
        st.session_state["_snr_k"] = float(snr_k)
        bg_w_half = st.number_input(
            t(lang, "p_bg_w_half"), 0.5, 6.0, float(sp["bg_w_half"]), 0.25, key=f"bgw_{k}",
            help=t(lang, "p_bg_w_half_help"),
        )
        # Seeded through Session State (no ``value=``) so the phase-tab button can flip it via on_click.
        st.session_state.setdefault(FORCE_MATCH_KEY, False)
        force_match = st.checkbox(t(lang, "force_match_toggle"), key=FORCE_MATCH_KEY, help=t(lang, "force_match_help"))
        scherrer_k = st.number_input(t(lang, "p_scherrer_k"), 0.6, 1.2, 0.9, 0.01, key="scherrer_k")
        instr_fwhm = st.number_input(
            t(lang, "p_instr_fwhm"), 0.0, 0.5, 0.08, 0.005, format="%.3f", key="instr_fwhm",
        )
        kind_opts = list(INPUT_KINDS)
        kind = st.selectbox(
            t(lang, "p_input_kind"), kind_opts, index=_canon_idx(kind_opts, "_kind", "auto"),
            key=f"input_kind_{lang}",
            format_func=lambda v: t(lang, INPUT_KINDS[v]),
        )
        st.session_state["_kind"] = kind

    params = dict(
        input_kind=kind,
        wavelength=float(wavelength),
        min_relative_intensity=float(min_rel),
        min_separation=float(min_sep),
        tolerance=float(tolerance),
        top_phase_count=int(top),
        min_prominence=float(min_prom),
        max_peak_count=int(max_peaks),
        library_scope="all",
        required_elements=sorted(required),
        allowed_elements=sorted(allowed),
        excluded_elements=sorted(excluded),
        subtract_background=bool(subtract_bg),
        exclude_exotic_high_pressure=bool(exclude_exotic),
        exclude_jade_exports=bool(exclude_jade),
        scherrer_k=float(scherrer_k),
        instrumental_fwhm_deg=float(instr_fwhm),
        completeness_mode=str(completeness_mode),
        snr_k=float(snr_k),
        bg_w_half_deg=float(bg_w_half),
        force_match_amorphous=bool(force_match),
    )
    sb.caption(t(lang, "sb_footer"))
    return {"mode": mode, "inputs": inputs, "params": params, "scope": "all",
            "preset_key": preset_key, "screening_key": screening_key}


# =============================================================================== readout strip
def battery_readout(report: AnalysisReport, vm: dict[str, Any], lang: str) -> tuple[str, str, list[str]]:
    """(label, value_html, sub_lines). The I(003)/I(104) formula lives in the label, the number alone
    in the value slot, so the ratio never splits across two lines."""
    diag = vm["battery_diagnostics"] or {}
    ratio = diag.get("i003_i104_ratio")
    lat = diag.get("lattice") or {}
    if diag.get("detected") and ratio is not None:
        if lat:
            lines = [f"c/a {lat['c_over_a']:.3f}",
                     f"a {lat['a_angstrom']:.3f} · c {lat['c_angstrom']:.3f} Å"]
        else:
            lines = [t(lang, "bat_no_lattice")]
        sl = diag.get("superlattice") or {}
        if sl.get("detected") and sl.get("peak_two_theta") is not None:
            pos = f"{float(sl['peak_two_theta']):.2f}"
            pct = sl.get("i_super_over_003_pct")
            lines.append(
                t(lang, "ro_superlattice_on", pos=pos, pct=f"{float(pct):.1f}") if pct is not None
                else t(lang, "ro_superlattice_on_nopct", pos=pos)
            )
        return t(lang, "ro_ratio_label"), f"{ratio:.2f}", [esc(x) for x in lines]
    lfp = diag.get("lfp") or {}
    if lfp.get("detected"):
        lfp_lat = lfp.get("lattice") or None
        state_text = t(lang, f"ro_lfp_state_{lfp.get('phase_state') or 'other_olivine'}")
        lfp_ratio = lfp.get("i020_i200_ratio")
        ratio_line = f"I(020)/I(200) {float(lfp_ratio):.2f}" if lfp_ratio is not None else state_text
        if lfp_lat:
            value = f"{float(lfp_lat['volume_a3']):.1f} Å³"
            lines = [
                f"a {float(lfp_lat['a_angstrom']):.3f} · b {float(lfp_lat['b_angstrom']):.3f} · "
                f"c {float(lfp_lat['c_angstrom']):.3f} Å",
                ratio_line,
            ]
        else:
            value = state_text
            # value already shows the state, so the sub-line names the olivine card instead of repeating it
            lines = [ratio_line if lfp_ratio is not None else str(lfp.get("olivine_phase") or "—")]
        return t(lang, "ro_lfp_label"), esc(value), [esc(x) for x in lines]
    sizes = [r["crystallite_size_nm"] for r in report.metadata.get("peak_fwhm_metrics") or []
             if r.get("crystallite_size_nm") is not None]
    if sizes:
        mean_d = sum(sizes) / len(sizes)
        return t(lang, "ro_size_label"), esc(f"{mean_d:.1f} nm"), [esc(t(lang, "bat_mean_size", n=len(sizes)))]
    n_imp = len(vm["impurity_rows"])
    return t(lang, "ro_battery"), esc(t(lang, "bat_impurity", n=n_imp)), [esc(t(lang, "bat_none"))]


def render_readout(report: AnalysisReport, vm: dict[str, Any], lang: str) -> None:
    primary = vm["primary"]
    if primary is not None:
        phase = primary.phase
        cell_primary = readout_cell_html(
            t(lang, "ro_primary"), esc(phase.name),
            [esc(phase.formula or "—"), esc(phase.category) if phase.category else ""],
            title=phase.name, name=True, swatch=COBALT,
        )
        quality_lines = [
            esc(t(lang, "quality_line1", score=f"{primary.score:.2f}")),
            esc(t(lang, "quality_line2", cov=f"{primary.coverage:.2f}", sup=f"{primary.observed_support:.2f}")),
        ]
    else:
        no_match_sub = t(lang, "ch_matching_skipped") if vm.get("matching_skipped_reason") else t(lang, "no_match_sub")
        cell_primary = readout_cell_html(
            t(lang, "ro_primary"), esc(t(lang, "no_match")), [esc(no_match_sub)],
            title=t(lang, "no_match"), name=True,
        )
        quality_lines = ["—"]

    total = len(vm["peak_rows"])
    explained = sum(1 for r in vm["peak_rows"] if r["Role"] in ("Primary", "Impurity"))
    unexplained = len(vm["unexplained_peaks"])
    bat_label, bat_value, bat_lines = battery_readout(report, vm, lang)
    quality = quality_label(vm["quality_tier"], lang)
    cells = [
        cell_primary,
        readout_cell_html(t(lang, "ro_quality"), badge_html(quality, vm["quality_tier"]), quality_lines),
        readout_cell_html(t(lang, "ro_peaks"), f"{explained} / {total}",
                          [esc(t(lang, "peaks_sub", u=unexplained, d=len(report.detected_peaks)))]),
        readout_cell_html(bat_label, bat_value, bat_lines),
    ]
    st.markdown(readout_strip_html(cells), unsafe_allow_html=True)
    render_signal_quality_line(vm, lang)


def _md_safe(text: str) -> str:
    return text.replace("[", "\\[").replace("]", "\\]")


def signal_quality_summary(sq: dict[str, Any], lang: str) -> list[str]:
    """Compact, localized signal-quality facts (shared by the readout line and the amorphous card)."""
    parts = [
        t(lang, "sq_noise_line", snr=f"{float(sq.get('max_peak_snr') or 0.0):.1f}",
          sigma=f"{float(sq.get('noise_sigma') or 0.0):.3g}"),
        t(lang, "sq_suppressed", n=int(sq.get("n_suppressed_noise_peaks") or 0)),
    ]
    halo = sq.get("halo") or None
    if halo:
        parts.append(t(lang, "sq_halo_line", tt=f"{float(halo.get('center_2theta') or 0.0):.1f}",
                       d=f"{float(halo.get('d_spacing') or 0.0):.2f}",
                       fwhm=f"{float(halo.get('fwhm_deg') or 0.0):.1f}"))
    if sq.get("ci_apparent") is not None:
        parts.append(t(lang, "sq_ci_line", ci=f"{float(sq['ci_apparent']):.2f}"))
    return parts


def render_signal_quality_line(vm: dict[str, Any], lang: str) -> None:
    """One quiet line under the readout: crystallinity badge, max SNR, noise σ, suppressed, halo, CI."""
    sq = vm.get("signal_quality") or {}
    regime = sq.get("crystallinity_regime")
    if not regime or regime == "n/a":
        return
    color = REGIME_BADGES.get(regime, "gray")
    badge = f":{color}-badge[{_md_safe(t(lang, f'regime_{regime}'))}]"
    facts = " · ".join(_md_safe(p) for p in signal_quality_summary(sq, lang))
    st.caption(f"{t(lang, 'ro_crystallinity')} {badge} · {facts}")


# =============================================================================== diffraction section
def overlay_options(report: AnalysisReport, lang: str = "ko") -> list[tuple[str, str, str]]:
    """(phase_id, tagged label, role) — active primary first, other primaries, then Stage-2 impurities.

    A phase found by the residual-only search is tagged as an impurity even if it also appeared as a
    lower-ranked primary candidate, because that is how it explains the pattern right now.
    """
    active = resolve_active_primary(report)
    active_id = active.phase.phase_id if active else None
    impurity_ids = {pm.phase.phase_id for pm in report.impurity_phase_matches} - {active_id}

    ordered: list[tuple[Any, str]] = []
    if active is not None:
        ordered.append((active, "primary"))
    ordered += [(pm, "primary") for pm in report.phase_matches if pm.phase.phase_id not in impurity_ids]
    ordered += [(pm, "impurity") for pm in report.impurity_phase_matches]

    seen: dict[str, tuple[str, str]] = {}
    for pm, role in ordered:
        pid = pm.phase.phase_id
        if pid in seen:
            continue
        formula = f" [{pm.phase.formula}]" if pm.phase.formula else ""
        tag = t(lang, f"overlay_role_{role}")
        seen[pid] = (f"{tag} {pm.phase.name}{formula}", role)
    return [(pid, label, role) for pid, (label, role) in seen.items()]


def default_overlay_ids(options: list[tuple[str, str, str]]) -> list[str]:
    primaries = [pid for pid, _, role in options if role == "primary"]
    impurities = [pid for pid, _, role in options if role == "impurity"]
    if impurities:
        return primaries[:2] + impurities[:1]
    return primaries[:3]


def render_diffraction(report: AnalysisReport, state_key: str, lang: str, screening_key: str = "balanced") -> None:
    st.markdown(f"### {t(lang, 'diff_title')}")
    options = overlay_options(report, lang)
    labels = {pid: label for pid, label, _ in options}
    is_profile = bool(report.raw_profile_points)

    # Row 1 — full-width overlay picker, so phase tags are never truncated.
    selected = st.multiselect(
        t(lang, "overlay"), [pid for pid, _, _ in options],
        default=default_overlay_ids(options), format_func=lambda pid: labels.get(pid, pid),
        max_selections=5, key=f"overlay_{state_key}", width="stretch",
    )
    # Row 2 — one horizontal toolbar: Y scale | curve | baseline | noise band.
    with st.container(key="xrd_chart_toolbar", horizontal=True, vertical_alignment="center", gap="medium"):
        scale = segmented(
            t(lang, "y_scale_short"), list(Y_SCALES), state_key="_y_scale", widget_key=f"y_scale_{lang}",
            default="linear", format_func=lambda v: t(lang, f"seg_scale_{v}"), width="content",
        )
        curve_mode = segmented(
            t(lang, "curve_short"), list(CURVE_MODES), state_key="_curve_mode", widget_key=f"curve_mode_{lang}",
            default="bg", format_func=lambda v: t(lang, f"seg_curve_{v}"), width="content",
            disabled=not is_profile,
        )
        show_baseline = st.checkbox(
            t(lang, "baseline"), value=True, key="show_baseline",
            disabled=(not is_profile or curve_mode != "raw"), help=t(lang, "baseline_help"),
        )
        has_noise_overlay = bool(report.metadata.get("noise_threshold_points"))
        show_noise_band = st.checkbox(
            t(lang, "noise_band_toggle"), value=True, key="show_noise_band",
            disabled=(not is_profile or not has_noise_overlay), help=t(lang, "noise_band_help"),
        )
    if is_profile and has_noise_overlay:
        default_k = float(SCREENING_PRESETS.get(screening_key, SCREENING_PRESETS["balanced"])["snr_k"])
        cur_k = float(st.session_state.get("_snr_k", (report.metadata.get("analysis_params") or {}).get("snr_k", default_k)))
        n_det = len(report.matching_peaks)
        n_rej = int((report.metadata.get("signal_quality") or {}).get("n_suppressed_noise_peaks") or 0)
        with st.container(key="xrd_noise_bar", horizontal=True, vertical_alignment="center", gap="small"):
            st.markdown(
                f'<div class="xrd-noise-chip"><span class="sw"></span>'
                f'{esc(t(lang, "noise_bar_label"))} <b>{cur_k:.1f}σ</b></div>',
                unsafe_allow_html=True,
            )
            st.button(
                t(lang, "noise_down_btn"), key=f"noise_down_{state_key}",
                icon=":material/arrow_downward:", on_click=_step_snr_k,
                args=(-SNR_K_STEP, screening_key), disabled=(cur_k <= SNR_K_MIN + 1e-9),
                help=t(lang, "noise_down_help"),
            )
            st.button(
                t(lang, "noise_up_btn"), key=f"noise_up_{state_key}",
                icon=":material/arrow_upward:", on_click=_step_snr_k,
                args=(SNR_K_STEP, screening_key), disabled=(cur_k >= SNR_K_MAX - 1e-9),
                help=t(lang, "noise_up_help"),
            )
            if abs(cur_k - default_k) > 1e-6:
                st.button(
                    t(lang, "noise_reset_btn"), key=f"noise_reset_{state_key}",
                    type="tertiary", icon=":material/restart_alt:",
                    on_click=_reset_snr_k, args=(screening_key,),
                )
            st.markdown(
                f'<div class="xrd-noise-stat">{esc(t(lang, "noise_bar_stat", det=n_det, rej=n_rej))}</div>',
                unsafe_allow_html=True,
            )
    show_raw = curve_mode == "raw" or not report.metadata.get("background_points")
    fig = build_diffraction_figure(
        report, selected_phase_ids=selected, show_raw=show_raw and is_profile,
        show_background=show_baseline, y_scale=scale, lang=lang,
        show_noise_band=bool(show_noise_band), show_rejected=bool(show_noise_band),
    )
    st.plotly_chart(fig, width="stretch", config=PLOTLY_CONFIG)
    if not is_profile:
        st.caption(t(lang, "cap_peaklist"))
    elif curve_mode == "bg" and not report.metadata.get("background_points"):
        st.caption(t(lang, "cap_bg_off"))


# =============================================================================== peak exclusion (masking)
def mask_state_key(sample_key: str) -> str:
    return f"_excl_peaks_{sample_key}"


def _clean_positions(values: Any) -> list[float]:
    return sorted({round(float(v), 2) for v in (values or [])})


def get_masked_positions(sample_key: str) -> list[float]:
    return _clean_positions(st.session_state.get(mask_state_key(sample_key)))


def _set_masked_positions(sample_key: str, values: Any) -> None:
    cleaned = _clean_positions(values)
    if cleaned:
        st.session_state[mask_state_key(sample_key)] = cleaned
    else:
        st.session_state.pop(mask_state_key(sample_key), None)


def _mask_add(sample_key: str, positions: Any) -> None:
    _set_masked_positions(sample_key, get_masked_positions(sample_key) + list(positions))


def _mask_remove(sample_key: str, positions: Any) -> None:
    drop = set(_clean_positions(positions))
    _set_masked_positions(sample_key, [v for v in get_masked_positions(sample_key) if v not in drop])


def _mask_preset_active(masked: list[float], preset_key: str) -> bool:
    return all(round(p, 2) in masked for p in MASK_PRESETS[preset_key])


def _mask_toggle_preset(sample_key: str, preset_key: str) -> None:
    if _mask_preset_active(get_masked_positions(sample_key), preset_key):
        _mask_remove(sample_key, MASK_PRESETS[preset_key])
    else:
        _mask_add(sample_key, MASK_PRESETS[preset_key])


def _mask_add_custom(sample_key: str, input_key: str) -> None:
    value = st.session_state.get(input_key)
    if value is not None:
        _mask_add(sample_key, [value])
        st.session_state[input_key] = None


def mask_clear(sample_key: str) -> None:
    st.session_state.pop(mask_state_key(sample_key), None)


def _mask_label(text: str) -> None:
    st.markdown(f'<div class="xrd-mask-label">{esc(text)}</div>', unsafe_allow_html=True)


def render_peak_mask_controls(report: AnalysisReport, sample_key: str, lang: str) -> None:
    """Compact panel under the chart: substrate presets, 1-click peak chips, custom 2θ, restore bar."""
    masked = get_masked_positions(sample_key)
    if not report.matching_peaks and not masked:
        return  # amorphous / noise-only pattern: nothing to mask (restore bar only matters when masked)
    params = report.metadata.get("analysis_params") or {}
    tol = params.get("excluded_peak_tolerance") or max(float(params.get("tolerance", 0.25)), 0.30)
    title = t(lang, "mask_title_n", n=len(masked)) if masked else t(lang, "mask_title")
    with st.expander(title, expanded=bool(masked), icon=":material/filter_alt_off:"):
        st.caption(t(lang, "mask_caption", tol=f"{float(tol):.2f}"))

        _mask_label(t(lang, "mask_presets"))
        with st.container(key="xrd_mask_presets", horizontal=True, gap="small"):
            for preset_key in MASK_PRESETS:
                active = _mask_preset_active(masked, preset_key)
                st.button(
                    ("✓ " if active else "") + t(lang, f"mask_preset_{preset_key}"),
                    key=f"mask_preset_{preset_key}|{sample_key}", type="primary" if active else "secondary",
                    on_click=_mask_toggle_preset, args=(sample_key, preset_key),
                )

        _mask_label(t(lang, "mask_detected"))
        strongest = sorted(report.matching_peaks, key=lambda p: p.relative_intensity, reverse=True)
        shown = sorted(strongest[:MASK_CHIP_LIMIT], key=lambda p: p.two_theta)
        with st.container(key="xrd_mask_chips", horizontal=True, gap="xsmall"):
            for peak in shown:
                st.button(
                    f"{peak.two_theta:.2f}° ({peak.relative_intensity:.0f}%) ✕",
                    key=f"mask_peak_{peak.two_theta:.3f}|{sample_key}",
                    on_click=_mask_add, args=(sample_key, [peak.two_theta]),
                )
        if len(strongest) > MASK_CHIP_LIMIT:
            st.caption(t(lang, "mask_detected_cap", n=MASK_CHIP_LIMIT))

        input_key = f"mask_custom_value|{sample_key}"
        with st.container(key="xrd_mask_custom", horizontal=True, vertical_alignment="bottom", gap="small"):
            st.number_input(
                t(lang, "mask_custom"), min_value=0.5, max_value=179.5, value=None, step=0.05,
                format="%.2f", placeholder="26.50", key=input_key, width=180,
            )
            st.button(t(lang, "mask_add"), key=f"mask_custom_add|{sample_key}", icon=":material/add:",
                      on_click=_mask_add_custom, args=(sample_key, input_key))

        _mask_label(t(lang, "mask_excluded"))
        if masked:
            with st.container(key="xrd_mask_restore", horizontal=True, gap="xsmall"):
                for pos in masked:
                    st.button(f"{pos:.2f}° ↩", key=f"mask_restore_{pos:.2f}|{sample_key}",
                              on_click=_mask_remove, args=(sample_key, [pos]))
                st.button(t(lang, "mask_restore_all"), key=f"mask_restore_all|{sample_key}",
                          type="tertiary", icon=":material/undo:", on_click=mask_clear, args=(sample_key,))
        else:
            st.caption(t(lang, "mask_none"))


# =============================================================================== tabs
def primary_state_key(sample_key: str) -> str:
    return f"_primary_sel_{sample_key}"


def get_selected_primary(sample_key: str) -> str | None:
    value = st.session_state.get(primary_state_key(sample_key))
    return value if isinstance(value, str) and value else None


def _store_primary_choice(sample_key: str, widget_key: str) -> None:
    """on_change: persist the chosen primary so the next run recomputes the Stage-2 residual search."""
    value = st.session_state.get(widget_key)
    if value:
        st.session_state[primary_state_key(sample_key)] = value
    else:
        st.session_state.pop(primary_state_key(sample_key), None)


def _progress_config(lang: str, keys: tuple[str, ...]) -> dict[str, Any]:
    return {
        col(lang, key): st.column_config.ProgressColumn(col(lang, key), min_value=0, max_value=1, format="%.3f")
        for key in keys
    }


def _comp_mode_name(mode: str, lang: str) -> str:
    return t(lang, f"comp_{mode}").split(" (")[0]


def render_primary_section(report: AnalysisReport, vm: dict[str, Any], lang: str, sample_key: str) -> None:
    st.markdown(f"### {t(lang, 'h_primary_section')}")
    rejected = int(vm.get("completeness_rejected_count") or 0)
    left, right = st.columns([1.25, 1.0])
    with left:
        st.markdown(f"#### {t(lang, 'h_ranked')}")
        if vm["candidate_rows"]:
            rows = [{k: v for k, v in r.items() if k != "Phase ID"} for r in vm["candidate_rows"]]
            st.dataframe(pretty_df(rows, lang), hide_index=True, width="stretch",
                         column_config=_progress_config(lang, ("Score", "Coverage", "Obs. Support")))
        else:
            quiet_note(t(lang, "no_candidate"), "no_candidate")
        if rejected > 0:
            obs_range = report.metadata.get("obs_range") or [0.0, 0.0]
            st.caption(t(lang, "comp_rejected_caption", mode=_comp_mode_name(vm.get("completeness_mode", "strict"), lang),
                         n=rejected, lo=f"{obs_range[0]:.1f}", hi=f"{obs_range[1]:.1f}"))
    with right:
        st.markdown(f"#### {t(lang, 'h_score_cmp')}")
        st.plotly_chart(build_candidate_bar_figure(report, lang=lang), width="stretch", config=PLOTLY_CONFIG)

    primary = vm["primary"]
    if len(report.phase_matches) > 1 and primary is not None:
        ids = [pm.phase.phase_id for pm in report.phase_matches]
        names = {
            pm.phase.phase_id: f"#{i} {pm.phase.name}" + (f" [{pm.phase.formula}]" if pm.phase.formula else "")
            for i, pm in enumerate(report.phase_matches, start=1)
        }
        widget_key = f"primary_select|{sample_key}|{lang}|{','.join(ids)}"
        st.selectbox(
            t(lang, "primary_select_label"), ids, index=ids.index(primary.phase.phase_id),
            format_func=lambda pid: names.get(pid, pid), key=widget_key,
            on_change=_store_primary_choice, args=(sample_key, widget_key),
        )

    if primary is not None:
        st.markdown(f"#### {t(lang, 'h_matched', name=primary.phase.name)}")
        rows = [
            {
                t(lang, "m_obs_2t"): round(a.observed_two_theta, 3),
                t(lang, "m_ref_2t"): round(a.reference_two_theta, 3),
                "Δ2θ (°)": round(a.observed_two_theta - a.reference_two_theta, 3),
                t(lang, "m_d_obs"): round(a.observed_d_spacing, 4),
                "hkl": format_hkl(a.hkl) or "—",
                t(lang, "m_i_obs"): round(a.observed_relative_intensity, 1),
                t(lang, "m_i_ref"): round(a.reference_relative_intensity, 1),
                t(lang, "m_conf"): round(a.confidence, 3),
                t(lang, "m_note"): a.meaning or "",
            }
            for a in primary.matched_peaks
        ]
        st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
        if primary.missing_major_peaks:
            missing = ", ".join(
                f"{p.two_theta:.2f}°" + (f" {format_hkl(p.hkl)}" if format_hkl(p.hkl) else "")
                + f" ({p.relative_intensity:.0f}%)"
                for p in primary.missing_major_peaks[:6]
            )
            st.caption(t(lang, "missing_major_note", peaks=missing))


def render_impurity_section(report: AnalysisReport, vm: dict[str, Any], lang: str) -> None:
    st.markdown(f"### {t(lang, 'h_impurity_section')}")
    primary = vm["primary"]
    if primary is None:
        quiet_note(t(lang, "no_candidate"), "impurity_no_primary")
        return

    residual_rows = vm.get("residual_peak_rows") or []
    st.caption(t(lang, "impurity_summary_with_res", primary=primary.phase.name,
                 n_primary=len(primary.matched_peaks), n_res=len(residual_rows)))
    if not residual_rows:
        st.success(t(lang, "impurity_no_residual"))
        return

    st.markdown(f"#### {t(lang, 'h_residual_peaks')}")
    st.dataframe(
        pretty_df(residual_rows, lang), hide_index=True, width="stretch",
        column_config={
            col(lang, "Orig Rel.I (%)"): st.column_config.NumberColumn(format="%.1f"),
            col(lang, "Residual Rel.I (%)"): st.column_config.NumberColumn(format="%.1f"),
        },
    )

    c1, c2 = st.columns([1.35, 1.0])
    with c1:
        st.markdown(f"#### {t(lang, 'h_impurity')}")
        if vm["impurity_rows"]:
            rows = [{k: v for k, v in r.items() if k != "Phase ID"} for r in vm["impurity_rows"]]
            st.dataframe(pretty_df(rows, lang), hide_index=True, width="stretch",
                         column_config=_progress_config(lang, ("Score", "Coverage")))
        else:
            quiet_note(t(lang, "impurity_none_after_gate"), "impurity_none")
    with c2:
        st.markdown(f"#### {t(lang, 'h_unexplained')}")
        if vm["unexplained_peaks"]:
            st.dataframe(
                pd.DataFrame(
                    [{col(lang, "2theta (deg)"): round(p.two_theta, 3), col(lang, "d (A)"): round(p.d_spacing, 4),
                      col(lang, "Rel.I (%)"): round(p.relative_intensity, 1)} for p in vm["unexplained_peaks"]]
                ),
                hide_index=True, width="stretch",
            )
        else:
            st.success(t(lang, "unexplained_none"))


def render_warnings(vm: dict[str, Any], lang: str) -> None:
    st.markdown(f"#### {t(lang, 'h_warnings')}")
    for warning in vm["warnings"]:
        st.warning(translate_warning(warning, lang))
    quiet_note(t(lang, "disclaimer"), "disclaimer")


def render_matching_skipped_card(vm: dict[str, Any], lang: str, sample_key: str) -> None:
    """Diagnostic card shown instead of candidate tables when phase matching was skipped."""
    sq = vm.get("signal_quality") or {}
    reason = vm.get("matching_skipped_reason")
    snr_k = f"{float(sq.get('snr_k') or 3.0):.1f}"
    if reason == "no_peaks_above_noise":
        body = t(lang, "no_peaks_card_body", k=snr_k, n=int(sq.get("n_suppressed_noise_peaks") or 0))
    else:
        body = t(lang, "amorphous_card_body", snr=f"{float(sq.get('max_peak_snr') or 0.0):.1f}", k=snr_k)
    facts = "\n".join(f"- {_md_safe(p)}" for p in signal_quality_summary(sq, lang))
    st.info(f"**{t(lang, 'amorphous_card_title')}**\n\n{body}\n\n{facts}", icon=":material/blur_on:")
    if reason == "amorphous" and not st.session_state.get(FORCE_MATCH_KEY):
        st.button(t(lang, "btn_force_match"), type="primary", on_click=enable_force_match,
                  key=f"force_match_btn|{sample_key}", icon=":material/play_arrow:")


def render_phase_tab(report: AnalysisReport, vm: dict[str, Any], lang: str, sample_key: str = "") -> None:
    if vm.get("matching_skipped_reason"):
        render_matching_skipped_card(vm, lang, sample_key)
        render_warnings(vm, lang)
        return
    render_primary_section(report, vm, lang, sample_key)
    st.divider()
    render_impurity_section(report, vm, lang)
    render_warnings(vm, lang)


def render_peaks_tab(report: AnalysisReport, vm: dict[str, Any], lang: str) -> None:
    st.markdown(f"#### {t(lang, 'h_peak_table')}")
    if not vm["peak_rows"]:
        quiet_note(t(lang, "ch_matching_skipped") if vm.get("matching_skipped_reason") else t(lang, "no_candidate"),
                   "no_peak_rows")
        st.caption(t(lang, "peaks_used", m=0, d=len(report.detected_peaks)))
        with st.expander(t(lang, "full_text")):
            st.code(format_report(report), language=None)
        return
    st.dataframe(
        pretty_df(vm["peak_rows"], lang), hide_index=True, width="stretch",
        column_config={
            col(lang, "Rel.I (%)"): st.column_config.NumberColumn(format="%.1f"),
            col(lang, "FWHM (deg)"): st.column_config.NumberColumn(format="%.4f"),
            col(lang, "Scherrer D (nm)"): st.column_config.NumberColumn(format="%.1f"),
            col(lang, "Candidate Assignments"): st.column_config.TextColumn(width="large"),
        },
    )
    st.caption(t(lang, "peaks_used", m=len(report.matching_peaks), d=len(report.detected_peaks)))
    with st.expander(t(lang, "full_text")):
        st.code(format_report(report), language=None)


def render_superlattice_section(diag: dict[str, Any], lang: str) -> None:
    """LMR honeycomb (C2/m Li2MnO3-type) superlattice summary under the layered-oxide panel."""
    sl = diag.get("superlattice") or {}
    if sl.get("detected"):
        st.markdown(f"##### {t(lang, 'h_superlattice')}")
        m_sl = st.columns(3)
        m_sl[0].metric(t(lang, "superlattice_metric_label"), fmt(sl.get("i_super_over_003_pct"), 1, "%"),
                       help=t(lang, "superlattice_help"))
        m_sl[1].metric("2θ", fmt(sl.get("peak_two_theta"), 2, "°"))
        m_sl[2].metric("d (Å)", fmt(sl.get("d_spacing"), 3))
        src_key = sl.get("source")
        src = t(lang, f"superlattice_src_{src_key}") if src_key in ("detected_peak", "profile_window") else "—"
        st.info(t(
            lang, "superlattice_detected_note",
            pos=fmt(sl.get("peak_two_theta"), 2), d=fmt(sl.get("d_spacing"), 3),
            pct=fmt(sl.get("i_super_over_003_pct"), 1), snr=fmt(sl.get("snr"), 1), src=src,
        ))
        extra = [float(p) for p in sl.get("peaks_two_theta") or []]
        if len(extra) > 1:
            st.caption(", ".join(f"{p:.2f}°" for p in sorted(extra)))
    elif diag.get("is_lmr_match"):
        st.markdown(f"##### {t(lang, 'h_superlattice')}")
        quiet_note(t(lang, "superlattice_not_detected_note"), "superlattice_none")
        st.caption(t(lang, "superlattice_help"))


def render_lfp_panel(lfp: dict[str, Any], lang: str) -> None:
    """Olivine LiFePO4 / FePO4 / LMFP structural panel (Pnma lattice, I(020)/I(200), phase state)."""
    lfp_lat = lfp.get("lattice") or {}
    state = lfp.get("phase_state") or "other_olivine"
    st.markdown(f"#### {t(lang, 'h_lfp')}")
    m_top = st.columns(3)
    m_top[0].metric(t(lang, "lfp_ratio_label"), fmt(lfp.get("i020_i200_ratio"), 2), help=t(lang, "lfp_help_ratio"))
    m_top[1].metric(f"{t(lang, 'lfp_volume_label')} (Å³)", fmt(lfp_lat.get("volume_a3"), 1),
                    help=t(lang, "lfp_help_vol"))
    m_top[2].metric(t(lang, "lfp_phase_state_label"), t(lang, f"ro_lfp_state_{state}"))
    m_bot = st.columns(3)
    m_bot[0].metric("a (Å)", fmt(lfp_lat.get("a_angstrom"), 4))
    m_bot[1].metric("b (Å)", fmt(lfp_lat.get("b_angstrom"), 4))
    m_bot[2].metric("c (Å)", fmt(lfp_lat.get("c_angstrom"), 4))

    if state == "two_phase_lfp_fp":
        markers = [float(p) for p in (lfp.get("fp_marker_peaks") or []) + (lfp.get("lfp_marker_peaks") or [])]
        peaks_txt = ", ".join(f"{p:.2f}°" for p in sorted(markers)) or "—"
        st.warning(t(lang, "lfp_two_phase_warn", peaks=peaks_txt))
    elif state == "pure_lfp":
        st.success(t(lang, "lfp_pure_ok"))
    elif state == "delithiated_fp":
        quiet_note(t(lang, "lfp_delithiated_note"), "lfp_state_note")
    elif state == "olivine_lmfp":
        quiet_note(t(lang, "lfp_lmfp_note"), "lfp_state_note")
    else:
        quiet_note(t(lang, "lfp_other_olivine_note"), "lfp_state_note")

    bullets = [
        t(lang, "lfp_peaks_note", p020=fmt(lfp.get("peak_020_two_theta"), 2, "°"),
          p200=fmt(lfp.get("peak_200_two_theta"), 2, "°")),
    ]
    if lfp_lat:
        bullets.append(t(lang, "lfp_lattice_bullet", n=lfp_lat.get("reflections_used", "—"),
                         phase=lfp.get("olivine_phase") or "—"))
    st.markdown("\n".join(f"- {b}" for b in bullets))

    hints = [str(h) for h in lfp.get("impurity_hints") or []]
    if hints:
        st.warning(t(lang, "lfp_impurity_hints", hints=", ".join(hints)))


def render_battery_tab(report: AnalysisReport, vm: dict[str, Any], lang: str) -> None:
    diag = vm["battery_diagnostics"] or {}
    lat = diag.get("lattice") or {}
    lfp = diag.get("lfp") or {}
    if diag.get("detected") or not lfp.get("detected"):
        st.markdown(f"#### {t(lang, 'h_layered')}")
    if diag.get("detected"):
        ratio = diag.get("i003_i104_ratio")
        m_top = st.columns(3)
        m_top[0].metric("I(003)/I(104)", fmt(ratio, 2), help=t(lang, "help_ratio"))
        m_top[1].metric(t(lang, "split_006"), fmt(diag.get("doublet_006_102_split_deg"), 3, "°"),
                        help=t(lang, "help_split"))
        m_top[2].metric(t(lang, "split_108"), fmt(diag.get("doublet_108_110_split_deg"), 3, "°"),
                        help=t(lang, "help_split"))
        m_bot = st.columns(3)
        m_bot[0].metric("a (Å)", fmt(lat.get("a_angstrom"), 4))
        m_bot[1].metric("c (Å)", fmt(lat.get("c_angstrom"), 4))
        m_bot[2].metric("c/a", fmt(lat.get("c_over_a"), 4), help=t(lang, "help_ca"))

        note = format_cation_mixing_note(diag, lang)
        if diag.get("is_sodium_layered"):
            quiet_note(note, "sodium_note")
        elif ratio is not None and ratio >= 1.2:
            st.success(note)
        elif ratio is not None:
            st.warning(note)
        else:
            quiet_note(note, "ratio_note")

        bullets = [
            t(lang, "bullet_peaks", p003=fmt(diag.get("peak_003_two_theta"), 2, "°"),
              p104=fmt(diag.get("peak_104_two_theta"), 2, "°")),
            t(lang, "bullet_doublet"),
            t(lang, "bullet_ca"),
        ]
        if lat:
            bullets.append(t(lang, "bullet_lattice", n=lat.get("reflections_used", "—")))
        st.markdown("\n".join(f"- {b}" for b in bullets))
        render_superlattice_section(diag, lang)

    if lfp.get("detected"):
        render_lfp_panel(lfp, lang)

    if not diag.get("detected") and not lfp.get("detected"):
        quiet_note(t(lang, "no_layered"), "no_layered")

    st.markdown(f"#### {t(lang, 'h_scherrer')}")
    fwhm_rows = report.metadata.get("peak_fwhm_metrics") or []
    st.plotly_chart(build_scherrer_figure(fwhm_rows, lang=lang), width="stretch", config=PLOTLY_CONFIG)
    if fwhm_rows:
        params = report.metadata.get("analysis_params") or {}
        st.caption(t(lang, "scherrer_caption", k=params.get("scherrer_k", 0.9), wl=f"{report.wavelength:.4f}",
                     instr=params.get("instrumental_fwhm_deg", 0.08)))


def render_compare_tab(reports: list[AnalysisReport], labels: list[str], mode: str, lang: str) -> None:
    if mode != MODE_COMPARE or len(reports) < 2:
        quiet_note(t(lang, "compare_switch"), "compare_switch")
        st.button(t(lang, "compare_demo_btn"), type="primary", on_click=start_compare_demo,
                  key="compare_demo_button", icon=":material/play_arrow:")
        if mode == MODE_COMPARE:
            st.caption(t(lang, "compare_need_two"))
        return

    c1, c2, _ = st.columns([2, 1, 2], vertical_alignment="bottom")
    offset = c1.slider(t(lang, "cmp_offset"), 0.0, 100.0, 35.0, 5.0, key="cmp_offset")
    normalize = c2.checkbox(t(lang, "cmp_normalize"), value=True, key="cmp_normalize")
    st.plotly_chart(
        build_comparison_figure(reports, labels, vertical_offset=offset, normalize=normalize, lang=lang),
        width="stretch", config=PLOTLY_CONFIG,
    )
    st.caption(t(lang, "cmp_guides", label=labels[0]))

    tol = float((reports[0].metadata.get("analysis_params") or {}).get("tolerance", 0.25))
    comparison = compare_reports(reports, labels, match_tolerance=max(0.65, tol))

    st.markdown(f"#### {t(lang, 'h_shift')}")
    shift_rows = comparison["shift_rows"]
    if shift_rows:
        only_shifted = st.checkbox(t(lang, "only_shifted"), value=False, key="cmp_only_shifted")
        shown = [r for r in shift_rows if not only_shifted or r["Status"] == "Shifted"]
        shown = [{**r, "hkl": format_hkl(r.get("hkl")) or "—"} for r in shown]
        shift_df = pretty_df(shown, lang)
        st.dataframe(
            shift_df, hide_index=True, width="stretch",
            column_config={
                col(lang, "Delta 2theta (deg)"): st.column_config.NumberColumn(format="%+.3f"),
                col(lang, "Delta d (A)"): st.column_config.NumberColumn(format="%+.4f"),
                col(lang, "Rel.I Change (%)"): st.column_config.NumberColumn(format="%+.1f"),
            },
        )
        st.download_button(
            t(lang, "dl_shift"), pd.DataFrame(shift_rows).to_csv(index=False),
            file_name="xrd_peak_shift_comparison.csv", mime="text/csv", key="dl_shift_csv",
            icon=":material/download:",
        )
    else:
        quiet_note(t(lang, "no_ref_peaks"), "no_ref_peaks")

    st.markdown(f"#### {t(lang, 'h_metric_cmp')}")
    st.dataframe(pretty_df(comparison["metric_rows"], lang), hide_index=True, width="stretch")
    st.caption(t(lang, "metric_caption"))


# =============================================================================== downloads
def render_downloads(report: AnalysisReport, lang: str) -> None:
    stem = Path(report.input_path).stem.replace(" ", "_") or "xrd"
    st.markdown(f'<div class="xrd-section-label">{esc(t(lang, "dl_title"))}</div>', unsafe_allow_html=True)
    cols = st.columns(4)
    cols[0].download_button(t(lang, "dl_csv"), export_peaks_csv(report), file_name=f"{stem}_peaks.csv",
                            mime="text/csv", width="stretch", key="dl_csv",
                            icon=":material/download:")
    cols[1].download_button(t(lang, "dl_html"), export_html_report(report), file_name=f"{stem}_report.html",
                            mime="text/html", width="stretch", key="dl_html",
                            icon=":material/download:")
    cols[2].download_button(t(lang, "dl_txt"), format_report(report), file_name=f"{stem}_report.txt",
                            mime="text/plain", width="stretch", key="dl_txt",
                            icon=":material/download:")
    cols[3].download_button(t(lang, "dl_json"), json.dumps(report.to_dict(), indent=2, default=str),
                            file_name=f"{stem}_report.json", mime="application/json", width="stretch", key="dl_json",
                            icon=":material/download:")


# =============================================================================== main
def main() -> None:
    lang = current_lang()
    st.set_page_config(
        page_title=t(lang, "page_title"), page_icon=":material/insights:", layout="wide",
        initial_sidebar_state="expanded",
    )
    inject_custom_css()
    render_masthead(lang)
    cfg = render_sidebar(lang)

    if not cfg["inputs"]:
        quiet_note(t(lang, "empty_compare" if cfg["mode"] == MODE_COMPARE else "empty_single"), "empty")
        return

    reports: list[AnalysisReport] = []
    labels: list[str] = []
    spinner_msg = t(lang, "spin_unified")
    with st.spinner(spinner_msg):
        for label, text in cfg["inputs"]:
            masked = get_masked_positions(label)  # per-sample peak masks (session state)
            params = {
                **cfg["params"],
                "excluded_peak_positions": masked,
                "selected_primary_phase_id": get_selected_primary(label),
            }
            try:
                rep = cached_analysis(text, label, params)
                # Drop a stale choice (e.g. filters changed and that candidate no longer passes).
                chosen = get_selected_primary(label)
                if chosen and chosen not in {pm.phase.phase_id for pm in rep.phase_matches}:
                    st.session_state.pop(primary_state_key(label), None)
                reports.append(rep)
                labels.append(label)
            except ValueError as exc:
                if masked:
                    # Never leave the user stuck behind their own masks: explain + 1-click recovery.
                    if str(exc).startswith("All detected peaks were excluded"):
                        st.error(t(lang, "mask_err_all", label=label))
                    else:
                        st.error(t(lang, "err_value", label=label, exc=exc))
                        st.caption(t(lang, "mask_err_hint", label=label, n=len(masked)))
                    st.button(t(lang, "mask_restore_all"), key=f"mask_recover|{label}", type="primary",
                              icon=":material/undo:", on_click=mask_clear, args=(label,))
                else:
                    st.error(t(lang, "err_value", label=label, exc=exc))
            except Exception as exc:  # noqa: BLE001 — surface parser/library errors in the UI
                st.error(t(lang, "err_unexpected", label=label, exc=f"{type(exc).__name__}: {exc}"))
    if not reports:
        st.stop()

    focus_idx = 0
    if cfg["mode"] == MODE_COMPARE and len(reports) > 1:
        focus_idx = st.sidebar.selectbox(
            t(lang, "focus_sample"), range(len(reports)), format_func=lambda i: labels[i], key="focus_sample",
        )
    report = reports[focus_idx]
    vm = build_dashboard_view_model(report)

    render_meta_strip(report, labels[focus_idx], cfg, lang)
    render_readout(report, vm, lang)

    focus_label = labels[focus_idx]
    # Mask signature in the overlay key: candidate phases change when peaks are masked/restored.
    mask_sig = ",".join(f"{v:.2f}" for v in get_masked_positions(focus_label))
    active_sig = report.metadata.get("selected_primary_phase_id") or ""
    state_key = (
        f"{focus_label}|{cfg['params']['library_scope']}|{cfg['params']['completeness_mode']}|"
        f"{cfg['params']['snr_k']:.2f}|{mask_sig}|{active_sig}"
    )
    if cfg["mode"] == MODE_COMPARE:
        tab_cmp, tab_phase, tab_bat = st.tabs(
            [t(lang, "tab_compare"), t(lang, "tab_focus_phase"), t(lang, "tab_focus_battery")]
        )
        with tab_cmp:
            render_compare_tab(reports, labels, cfg["mode"], lang)
        with tab_phase:
            render_diffraction(report, state_key, lang, cfg["screening_key"])
            render_peak_mask_controls(report, focus_label, lang)
            render_phase_tab(report, vm, lang, focus_label)
            st.divider()
            render_peaks_tab(report, vm, lang)
        with tab_bat:
            render_battery_tab(report, vm, lang)
    else:
        render_diffraction(report, state_key, lang, cfg["screening_key"])
        render_peak_mask_controls(report, focus_label, lang)
        tab_phase, tab_peaks, tab_bat, tab_cmp = st.tabs(
            [t(lang, "tab_phase"), t(lang, "tab_peaks"), t(lang, "tab_battery"), t(lang, "tab_compare")]
        )
        with tab_phase:
            render_phase_tab(report, vm, lang, focus_label)
        with tab_peaks:
            render_peaks_tab(report, vm, lang)
        with tab_bat:
            render_battery_tab(report, vm, lang)
        with tab_cmp:
            render_compare_tab(reports, labels, cfg["mode"], lang)

    render_downloads(report, lang)
    st.markdown(f'<div class="xrd-footnote">{esc(t(lang, "footnote"))}</div>', unsafe_allow_html=True)

main()
