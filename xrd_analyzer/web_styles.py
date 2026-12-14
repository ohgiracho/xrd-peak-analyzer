"""Custom CSS and small HTML helpers for the Streamlit web app.

Design language — "Quiet Instrument": a monochrome zinc chrome in which colour is reserved for
scientific data only (measured curve, phase roles, confidence dots). One typeface (Pretendard
Variable) with tabular numerals, ring + micro-shadow surfaces instead of hard borders, an
Apple-style segmented track for every discrete choice, and press feedback that respects
``prefers-reduced-motion``.
"""
from __future__ import annotations

import html
import re
from typing import Iterable, Sequence

import streamlit as st

# ---- neutral chrome (zinc) -----------------------------------------------------------------
CANVAS = "#FAFAFA"
SURFACE = "#FFFFFF"
HAIRLINE = "#E4E4E7"      # zinc-200
TRACK = "#F4F4F5"         # zinc-100 — segmented track / quiet fills
INK = "#09090B"           # zinc-950
INK_2 = "#52525B"         # zinc-600 — secondary text
INK_3 = "#71717A"         # zinc-500 — tertiary labels
OBSIDIAN = "#18181B"      # zinc-900 — the only "accent" the chrome may use
RING = "0 1px 2px rgba(9,9,11,0.04), 0 0 0 1px rgba(9,9,11,0.06)"
RING_HOVER = "0 2px 6px rgba(9,9,11,0.06), 0 0 0 1px rgba(9,9,11,0.10)"
EASE_OUT = "cubic-bezier(0.23, 1, 0.32, 1)"

# ---- data colours (used only to key readout/badges to the chart) ---------------------------
COBALT = "#1E40AF"
STATUS_IMPURITY = "#C2410C"
STATUS_UNEXPLAINED = "#B91C1C"
STATUS_GOOD = "#0F766E"

# ---- element-filter semantics (periodic table + sidebar pills): (border/ink, tint) -----------
EL_REQUIRED = ("#1E40AF", "#EFF6FF")   # cobalt
EL_ALLOWED = ("#0F766E", "#F0FDFA")    # teal
EL_EXCLUDED = ("#B91C1C", "#FEF2F2")   # crimson
EL_NEUTRAL_FILL = "#FAFAFA"
EL_DISABLED_INK = "#D4D4D8"

FONT_STACK = (
    '"Pretendard Variable", "Pretendard", -apple-system, BlinkMacSystemFont, "Apple SD Gothic Neo", '
    '"Malgun Gothic", "Segoe UI", sans-serif'
)
PRETENDARD_CSS_URL = (
    "https://cdn.jsdelivr.net/gh/orioncactus/pretendard@v1.3.9/dist/web/variable/"
    "pretendardvariable-dynamic-subset.min.css"
)

_TAG_RE = re.compile(r"<[^>]+>")
_SEG_BTN = '[data-testid="stBaseButton-segmented_control"]'
_SEG_BTN_ON = '[data-testid="stBaseButton-segmented_controlActive"]'

_CSS = f"""
<style>
@import url("{PRETENDARD_CSS_URL}");

/* ============================================================ typography */
html, body, .stApp, [class*="css"], button, input, select, textarea,
[data-testid="stMarkdownContainer"], [data-testid="stSidebar"], [data-testid="stWidgetLabel"],
[data-testid="stMetric"], [data-testid="stCaptionContainer"], [data-testid="stAlert"],
[data-testid="stTab"], [data-baseweb="select"], [data-baseweb="popover"], [data-baseweb="tooltip"],
h1, h2, h3, h4, h5, h6, p, li, label, table, th, td {{
    font-family: {FONT_STACK} !important;
}}
/* keep icon ligatures and monospace areas intact */
[data-testid="stIconMaterial"], .material-symbols-rounded, [class*="material-symbols"] {{
    font-family: "Material Symbols Rounded" !important;
}}
code, pre, kbd, samp, [data-testid="stCode"] code, [data-testid="stCode"] pre {{
    font-family: "SFMono-Regular", "D2Coding", Consolas, "Liberation Mono", monospace !important;
}}
html, body, .stApp {{
    -webkit-font-smoothing: antialiased;
    -moz-osx-font-smoothing: grayscale;
    text-rendering: optimizeLegibility;
    color: {INK};
}}
.stApp, [data-testid="stMarkdownContainer"] p, [data-testid="stMarkdownContainer"] li {{
    word-break: keep-all;
    overflow-wrap: anywhere;
    line-height: 1.6;
}}
[data-testid="stMarkdownContainer"] p, [data-testid="stMarkdownContainer"] li {{ font-size: 0.92rem; }}
.stApp, [data-testid="stMetricValue"], [data-testid="stDataFrame"], [data-testid="stTable"] {{
    font-variant-numeric: tabular-nums;
}}
h1, h2, h3, h4 {{ color: {INK}; letter-spacing: -0.025em; text-transform: none; }}
h3 {{ font-size: 1.08rem !important; font-weight: 680 !important; margin: 0.5rem 0 0.25rem 0; }}
h4 {{ font-size: 0.95rem !important; font-weight: 650 !important; margin: 1.1rem 0 0.15rem 0; }}
/* heading hover-anchors are documentation chrome, not instrument chrome */
[data-testid="stHeaderActionElements"] {{ display: none !important; }}
[data-testid="stCaptionContainer"], [data-testid="stCaptionContainer"] p {{
    color: {INK_3} !important;
    font-size: 0.8rem !important;
    line-height: 1.55;
}}
[data-testid="stWidgetLabel"] p {{ color: {INK_2} !important; font-size: 0.82rem !important; font-weight: 560; }}

/* ============================================================ layout + Streamlit chrome */
.block-container {{
    padding-top: 2.4rem;
    padding-bottom: 2.4rem;
    max-width: 1440px;
}}
.stApp {{ background: {CANVAS}; }}
[data-testid="stHeader"] {{ background: transparent; }}
[data-testid="stDecoration"] {{ display: none; }}
footer {{ visibility: hidden; }}
/* Deploy button + developer actions + main menu. The sidebar expand button lives INSIDE
   stToolbar in Streamlit 1.68, so never hide the toolbar container itself. */
.stAppDeployButton, [data-testid="stAppDeployButton"],
[data-testid="stToolbarActions"], [data-testid="stMainMenu"], #MainMenu {{
    display: none !important;
}}
[data-testid="stExpandSidebarButton"], [data-testid="stSidebarCollapseButton"],
[data-testid="collapsedControl"] {{
    display: flex !important;
    visibility: visible !important;
}}

/* ============================================================ sidebar */
[data-testid="stSidebar"] {{
    background: {SURFACE};
    border-right: none;
    box-shadow: 1px 0 0 rgba(9,9,11,0.06);
}}
[data-testid="stSidebarUserContent"] {{ padding-top: 0.25rem; }}
.xrd-sb-h {{
    font-size: 0.78rem;
    font-weight: 650;
    color: {INK};
    letter-spacing: -0.005em;
    margin: 0.95rem 0 0.1rem 0;
}}
.xrd-sb-h--first {{ margin-top: 0.1rem; }}
[data-testid="stSidebar"] [data-testid="stExpander"] summary p {{ font-weight: 620; font-size: 0.86rem; }}

/* ============================================================ segmented control (Apple track) */
[data-testid="stButtonGroup"] div:has(> {_SEG_BTN}),
[data-testid="stButtonGroup"] div:has(> {_SEG_BTN_ON}) {{
    background: {TRACK};
    border-radius: 9px;
    padding: 2px;
    gap: 2px;
    flex-wrap: nowrap;
}}
{_SEG_BTN}, {_SEG_BTN_ON} {{
    border: none !important;
    border-radius: 7px !important;
    margin: 0 !important;
    min-height: 30px;
    padding: 4px 12px !important;
    white-space: nowrap;
    background: transparent;
    color: {INK_2};
    box-shadow: none;
    transition: background-color 160ms {EASE_OUT}, color 160ms {EASE_OUT}, box-shadow 160ms {EASE_OUT};
}}
{_SEG_BTN} p, {_SEG_BTN_ON} p {{ font-size: 0.84rem !important; font-weight: 560; white-space: nowrap; }}
{_SEG_BTN_ON} {{
    background: {SURFACE} !important;
    color: {INK} !important;
    box-shadow: 0 1px 2px rgba(9,9,11,0.08), 0 0 0 1px rgba(9,9,11,0.06) !important;
}}
{_SEG_BTN_ON} p {{ color: {INK} !important; font-weight: 640; }}
{_SEG_BTN}:focus-visible, {_SEG_BTN_ON}:focus-visible {{
    outline: 2px solid {OBSIDIAN}; outline-offset: 1px;
}}
@media (hover: hover) and (pointer: fine) {{
    {_SEG_BTN}:hover {{ color: {INK} !important; background: rgba(9,9,11,0.04); }}
}}

/* ============================================================ masthead */
.st-key-xrd_masthead {{
    padding-bottom: 0.9rem;
    margin-bottom: 0.2rem;
    box-shadow: 0 1px 0 rgba(9,9,11,0.06);
}}
.xrd-title {{
    font-size: 1.55rem;
    font-weight: 720;
    letter-spacing: -0.025em;
    color: {INK};
    line-height: 1.2;
    margin: 0;
}}
.xrd-subtitle {{
    font-size: 0.9rem;
    color: {INK_2};
    margin-top: 0.25rem;
    line-height: 1.45;
    white-space: nowrap;
    overflow: hidden;
    text-overflow: ellipsis;
}}

/* ============================================================ meta strip (clean wrapped line) */
.xrd-meta-strip {{
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    row-gap: 4px;
    line-height: 1.5;
    font-size: 0.8rem;
    color: {INK_3};
    margin: 0.55rem 0 0.6rem 0;
    font-variant-numeric: tabular-nums;
}}
.xrd-meta-strip .xrd-kv + .xrd-kv::before {{
    content: "";
    display: inline-block;
    width: 1px; height: 10px;
    background: {HAIRLINE};
    margin: 0 11px;
    vertical-align: -1px;
}}
.xrd-meta-strip .k {{ color: {INK_3}; margin-right: 5px; }}
.xrd-meta-strip .v {{ color: {INK}; font-weight: 560; }}

/* ============================================================ readout strip */
.xrd-readout {{
    display: grid;
    grid-template-columns: repeat(4, minmax(0, 1fr));
    background: {SURFACE};
    border: none;
    border-radius: 12px;
    box-shadow: {RING};
    overflow: hidden;
    margin: 0 0 1.5rem 0;
    font-variant-numeric: tabular-nums;
}}
.xrd-cell {{
    padding: 14px 18px 15px 18px;
    min-width: 0;
}}
.xrd-cell + .xrd-cell {{ box-shadow: inset 1px 0 0 rgba(9,9,11,0.06); }}
.xrd-cell-label {{
    white-space: nowrap;
    overflow: hidden;
    text-overflow: ellipsis;
}}
.xrd-cell-value, .xrd-line {{
    white-space: normal;
    word-break: keep-all;
    overflow-wrap: break-word;
}}
.xrd-cell-label {{
    font-size: 0.76rem;
    font-weight: 560;
    color: {INK_3};
}}
.xrd-cell-value {{
    font-size: 1.22rem;
    font-weight: 680;
    letter-spacing: -0.02em;
    color: {INK};
    margin-top: 5px;
    line-height: 1.3;
}}
.xrd-cell-value--name {{
    font-size: 1.06rem;
    letter-spacing: -0.015em;
}}
.xrd-cell-sub {{
    font-size: 0.78rem;
    color: {INK_2};
    margin-top: 5px;
    line-height: 1.5;
}}
.xrd-line.muted {{ color: {INK_3}; }}
.xrd-swatch {{
    display: inline-block;
    width: 7px; height: 7px;
    border-radius: 2px;
    margin-right: 7px;
    vertical-align: 1px;
}}
@media (max-width: 960px) {{
    .xrd-readout {{ grid-template-columns: repeat(2, minmax(0, 1fr)); }}
    .xrd-cell:nth-child(3) {{ box-shadow: inset 0 1px 0 rgba(9,9,11,0.06); }}
    .xrd-cell:nth-child(4) {{ box-shadow: inset 1px 0 0 rgba(9,9,11,0.06), inset 0 1px 0 rgba(9,9,11,0.06); }}
}}

/* ============================================================ badges (confidence dot = data colour) */
.xrd-badge {{
    display: inline-flex;
    align-items: center;
    gap: 7px;
    max-width: 100%;
    font-size: 0.98rem;
    font-weight: 640;
    line-height: 1.3;
    color: {INK};
}}
.xrd-badge::before {{
    content: "";
    width: 8px; height: 8px;
    border-radius: 50%;
    background: var(--dot, {INK_3});
    box-shadow: 0 0 0 3px color-mix(in srgb, var(--dot, {INK_3}) 14%, transparent);
    flex: none;
}}
.xrd-badge-strong    {{ --dot: {STATUS_GOOD}; }}
.xrd-badge-moderate  {{ --dot: {COBALT}; }}
.xrd-badge-tentative {{ --dot: {STATUS_IMPURITY}; }}
.xrd-badge-none      {{ --dot: {INK_3}; }}

/* ============================================================ surfaces: ring + micro-shadow */
[data-testid="stDataFrame"], [data-testid="stPlotlyChart"], [data-testid="stMetric"] {{
    border: none !important;
    box-shadow: {RING};
    border-radius: 10px;
    background: {SURFACE};
}}
[data-testid="stDataFrame"] {{ overflow: hidden; }}
[data-testid="stPlotlyChart"] {{ padding: 6px 4px 2px 4px; border-radius: 12px; }}
[data-testid="stMetric"] {{ padding: 11px 15px; }}
[data-testid="stMetricLabel"] p {{ color: {INK_3} !important; font-size: 0.78rem !important; font-weight: 560; }}
[data-testid="stMetricValue"] {{ font-size: 1.4rem !important; font-weight: 680; letter-spacing: -0.02em; color: {INK}; }}
[data-testid="stTable"] table {{ font-size: 0.86rem; }}
[data-testid="stExpander"] details {{
    border: none !important;
    border-radius: 10px;
    box-shadow: {RING};
    background: {SURFACE};
}}
.stTabs [data-baseweb="tab-list"] {{ gap: 4px; box-shadow: inset 0 -1px 0 {HAIRLINE}; }}
.stTabs [data-baseweb="tab"] {{ padding: 9px 14px; }}
.stTabs [data-baseweb="tab"] p {{ font-weight: 560 !important; font-size: 0.9rem !important; color: {INK_3}; }}
.stTabs [aria-selected="true"] p {{ color: {INK} !important; font-weight: 650 !important; }}
.stTabs [data-baseweb="tab-highlight"] {{ background-color: {OBSIDIAN}; height: 2px; }}
[data-testid="stAlert"] p {{ font-size: 0.88rem; line-height: 1.6; }}
[data-testid="stAlertContainer"] {{ border-radius: 10px; }}

/* quiet neutral note (replaces blue st.info for non-semantic guidance) */
[class*="st-key-xrd_note"] {{
    background: {TRACK};
    border-radius: 10px;
    padding: 12px 16px;
}}
[class*="st-key-xrd_note"] p {{ color: {INK_2}; font-size: 0.86rem; margin: 0; }}

/* ============================================================ focus (monochrome) */
.stApp :focus-visible {{ outline-color: {OBSIDIAN}; }}

/* ============================================================ tactile buttons */
.stButton button, .stDownloadButton button {{
    font-weight: 600;
    border-radius: 8px;
    transition: transform 110ms {EASE_OUT}, background-color 160ms {EASE_OUT},
                box-shadow 160ms {EASE_OUT}, border-color 160ms {EASE_OUT};
}}
.stButton button:active, .stDownloadButton button:active, {_SEG_BTN}:active {{
    transform: scale(0.97);
    transition: transform 110ms {EASE_OUT};
}}
@media (hover: hover) and (pointer: fine) {{
    .stDownloadButton button:hover, .stButton button[kind="secondary"]:hover {{
        border-color: {INK_3};
        color: {INK};
        box-shadow: {RING_HOVER};
    }}
}}
@media (prefers-reduced-motion: reduce) {{
    .stButton button, .stDownloadButton button, {_SEG_BTN}, {_SEG_BTN_ON} {{ transition: none !important; }}
    .stButton button:active, .stDownloadButton button:active, {_SEG_BTN}:active {{ transform: none; }}
}}

/* ============================================================ element-filter pills (sidebar + dialog) */
.xrd-el-sum {{ display: flex; flex-direction: column; gap: 5px; margin: 0.35rem 0 0.2rem 0; }}
.xrd-el-row {{ display: flex; align-items: baseline; gap: 6px; flex-wrap: wrap; font-size: 0.78rem; line-height: 1.5; }}
.xrd-el-tag {{
    flex: none; font-size: 0.72rem; font-weight: 640; color: var(--el-ink);
    padding: 0 7px; border-radius: 999px; background: var(--el-tint);
    box-shadow: inset 0 0 0 1px color-mix(in srgb, var(--el-ink) 35%, transparent);
}}
.xrd-el-list {{ color: {INK}; font-weight: 560; word-break: keep-all; overflow-wrap: anywhere; }}
.xrd-el--req     {{ --el-ink: {EL_REQUIRED[0]};  --el-tint: {EL_REQUIRED[1]}; }}
.xrd-el--allow   {{ --el-ink: {EL_ALLOWED[0]};   --el-tint: {EL_ALLOWED[1]}; }}
.xrd-el--excl    {{ --el-ink: {EL_EXCLUDED[0]};  --el-tint: {EL_EXCLUDED[1]}; }}
.xrd-el--neutral {{ --el-ink: {INK_3};           --el-tint: {EL_NEUTRAL_FILL}; }}
.xrd-el--disabled {{ --el-ink: {EL_DISABLED_INK}; --el-tint: {SURFACE}; }}
.xrd-pt-legend {{ display: flex; flex-wrap: wrap; gap: 6px 14px; margin: 0.4rem 0 0.1rem 0; font-size: 0.78rem; color: {INK_2}; }}
.xrd-pt-legend .sw {{
    display: inline-block; width: 12px; height: 12px; border-radius: 3px; margin-right: 6px; vertical-align: -2px;
    background: var(--el-tint); box-shadow: inset 0 0 0 1.5px var(--el-ink);
}}
.xrd-pt-legend .xrd-el--disabled .sw {{ box-shadow: inset 0 0 0 1px {HAIRLINE}; background: {SURFACE}; }}

/* ============================================================ periodic-table dialog tiles */
.st-key-xrd_pt_grid {{ overflow-x: auto; gap: 3px; }}
.st-key-xrd_pt_grid [data-testid="stHorizontalBlock"] {{
    flex-wrap: nowrap !important; gap: 3px !important; min-width: 620px;
}}
.st-key-xrd_pt_grid [data-testid="stColumn"] {{
    min-width: 0 !important; width: auto !important; flex: 1 1 0 !important;
}}
.st-key-xrd_pt_grid [data-testid="stElementContainer"] {{ margin: 0; }}
[class*="st-key-xrd_pt_"] [data-testid="stButton"] button {{
    min-height: 32px; height: 32px; width: 100%; padding: 0 !important; border-radius: 6px;
    background: {EL_NEUTRAL_FILL}; color: {INK_2}; border: 1px solid {HAIRLINE}; box-shadow: none;
}}
[class*="st-key-xrd_pt_"] [data-testid="stButton"] button p {{
    font-size: 0.76rem !important; font-weight: 640; line-height: 1; white-space: nowrap; color: inherit;
}}
[class*="st-key-xrd_pt_req_"] [data-testid="stButton"] button {{
    background: {EL_REQUIRED[1]} !important; color: {EL_REQUIRED[0]} !important;
    border: 1.5px solid {EL_REQUIRED[0]} !important;
}}
[class*="st-key-xrd_pt_allow_"] [data-testid="stButton"] button {{
    background: {EL_ALLOWED[1]} !important; color: {EL_ALLOWED[0]} !important;
    border: 1.5px solid {EL_ALLOWED[0]} !important;
}}
[class*="st-key-xrd_pt_excl_"] [data-testid="stButton"] button {{
    background: {EL_EXCLUDED[1]} !important; color: {EL_EXCLUDED[0]} !important;
    border: 1.5px solid {EL_EXCLUDED[0]} !important;
}}
[class*="st-key-xrd_pt_excl_"] [data-testid="stButton"] button p {{ text-decoration: line-through; }}
[class*="st-key-xrd_pt_disabled_"] [data-testid="stButton"] button,
[class*="st-key-xrd_pt_disabled_"] [data-testid="stButton"] button:disabled {{
    background: {SURFACE} !important; color: {EL_DISABLED_INK} !important;
    border: 1px dashed {HAIRLINE} !important; cursor: not-allowed;
}}
@media (hover: hover) and (pointer: fine) {{
    [class*="st-key-xrd_pt_neutral_"] [data-testid="stButton"] button:hover {{
        border-color: {INK_3} !important; color: {INK} !important; background: {SURFACE} !important;
    }}
}}
.xrd-pt-ref {{
    height: 32px; display: flex; align-items: center; justify-content: center;
    font-size: 0.6rem; color: {INK_3}; border-radius: 6px; background: {TRACK}; white-space: nowrap;
}}
.xrd-pt-gap {{ height: 6px; }}
.st-key-xrd_dialog_footer {{ margin-top: 0.4rem; }}

/* ============================================================ peak-exclusion chip bars */
[class*="st-key-xrd_mask_"] [data-testid="stButton"] button {{
    min-height: 28px; padding: 2px 11px !important; border-radius: 999px;
}}
[class*="st-key-xrd_mask_"] [data-testid="stButton"] button p {{
    font-size: 0.8rem !important; font-weight: 580; white-space: nowrap; font-variant-numeric: tabular-nums;
}}
.st-key-xrd_mask_restore [data-testid="stButton"] button[kind="secondary"] {{
    background: {TRACK}; border-color: transparent; color: {INK_2};
}}
.xrd-mask-label {{ font-size: 0.76rem; font-weight: 600; color: {INK_3}; margin: 0.55rem 0 0.15rem 0; }}

/* ============================================================ noise threshold quick bar */
.st-key-xrd_noise_bar {{
    background: {SURFACE};
    box-shadow: {RING};
    border-radius: 10px;
    padding: 6px 12px;
    margin: 0.25rem 0 0.55rem 0;
    font-variant-numeric: tabular-nums;
}}
.st-key-xrd_noise_bar [data-testid="stButton"] button {{
    min-height: 30px;
    padding: 2px 10px !important;
    border-radius: 7px;
}}
.st-key-xrd_noise_bar [data-testid="stButton"] button p {{
    font-size: 0.8rem !important;
    font-weight: 580;
    white-space: nowrap;
}}
.xrd-noise-chip {{
    display: inline-flex;
    align-items: center;
    gap: 7px;
    font-size: 0.82rem;
    color: {INK_2};
    white-space: nowrap;
}}
.xrd-noise-chip .sw {{
    display: inline-block;
    width: 16px;
    height: 0;
    border-top: 2px dashed #D97706;
}}
.xrd-noise-chip b {{
    color: {INK};
    font-weight: 680;
    font-variant-numeric: tabular-nums;
}}
.xrd-noise-stat {{
    font-size: 0.78rem;
    color: {INK_3};
    white-space: nowrap;
    margin-left: auto;
    font-variant-numeric: tabular-nums;
}}

/* ============================================================ downloads / footer */
.xrd-section-label {{
    font-size: 0.86rem;
    font-weight: 650;
    color: {INK};
    margin: 1.8rem 0 0.5rem 0;
    padding-top: 1.1rem;
    box-shadow: inset 0 1px 0 rgba(9,9,11,0.06);
}}
.stDownloadButton button {{ width: 100%; }}
.xrd-footnote {{
    font-size: 0.78rem;
    color: {INK_3};
    margin-top: 1.2rem;
    line-height: 1.6;
    max-width: 75ch;
    word-break: keep-all;
}}
</style>
"""


def inject_custom_css() -> None:
    """Inject the app-wide stylesheet (call once right after ``st.set_page_config``)."""
    st.markdown(_CSS, unsafe_allow_html=True)


def badge_html(label: str, tier: str) -> str:
    """Confidence dot (data colour) + neutral label for the semantic tier."""
    tier_key = tier if tier in {"strong", "moderate", "tentative", "none"} else "none"
    safe = html.escape(label)
    return f'<span class="xrd-badge xrd-badge-{tier_key}" title="{safe}">{safe}</span>'


def masthead_html(title: str, subtitle: str) -> str:
    """Left side of the masthead: product name + one-line subtitle."""
    safe_sub = html.escape(subtitle)
    return (
        f'<div class="xrd-title">{html.escape(title)}</div>'
        f'<div class="xrd-subtitle" title="{safe_sub}">{safe_sub}</div>'
    )


def meta_strip_html(items: Iterable[tuple[str, str]], title: str = "") -> str:
    """Single quiet line of ``label value`` pairs separated by hairlines (truncates, never wraps).

    ``items`` are (label, value) plain strings and are escaped here; ``title`` is the full-text tooltip.
    """
    parts = [
        '<span class="xrd-kv">'
        + (f'<span class="k">{html.escape(k)}</span>' if k else "")
        + f'<span class="v">{html.escape(v)}</span></span>'
        for k, v in items
        if v
    ]
    tip = f' title="{html.escape(title)}"' if title else ""
    return f'<div class="xrd-meta-strip"{tip}>' + "".join(parts) + "</div>"


def meta_html(lines: list[str]) -> str:
    """Backward-compatible muted meta block. Each line must already be escaped."""
    return '<div class="xrd-meta-strip">' + " · ".join(lines) + "</div>"


def readout_cell_html(
    label: str,
    value_html: str,
    sub_lines: Sequence[str] = (),
    *,
    title: str | None = None,
    name: bool = False,
    swatch: str | None = None,
) -> str:
    """One readout cell. ``label``/``title`` are escaped here; ``value_html``/``sub_lines`` must be escaped.

    Every line is single-line with an ellipsis, so long phase names or formulas never break the grid.
    """
    sw = f'<span class="xrd-swatch" style="background:{swatch}"></span>' if swatch else ""
    tip = f' title="{html.escape(title)}"' if title else ""
    value_cls = "xrd-cell-value xrd-cell-value--name" if name else "xrd-cell-value"
    lines = "".join(
        f'<div class="xrd-line{" muted" if i else ""}" title="{_TAG_RE.sub("", line)}">{line}</div>'
        for i, line in enumerate(sub_lines)
        if line
    )
    sub = f'<div class="xrd-cell-sub">{lines}</div>' if lines else ""
    return (
        '<div class="xrd-cell">'
        f'<div class="xrd-cell-label" title="{html.escape(label)}">{sw}{html.escape(label)}</div>'
        f'<div class="{value_cls}"{tip}>{value_html}</div>'
        f"{sub}</div>"
    )


def readout_strip_html(cells: Sequence[str | tuple[str, str, str]]) -> str:
    """One ring-framed instrument panel.

    ``cells`` items are either pre-rendered ``readout_cell_html`` strings or legacy
    ``(label, value_html, sub_html)`` tuples (``sub_html`` may contain ``<br>`` line breaks).
    """
    parts = []
    for cell in cells:
        if isinstance(cell, str):
            parts.append(cell)
        else:
            label, value_html, sub_html = cell
            parts.append(readout_cell_html(label, value_html, (sub_html or "").split("<br>")))
    return '<div class="xrd-readout">' + "".join(parts) + "</div>"


_EL_KINDS = {"req", "allow", "excl", "neutral", "disabled"}


def element_summary_html(groups: Iterable[tuple[str, str, Sequence[str]]]) -> str:
    """Colour-keyed element pills: ``groups`` = (kind, label, symbols); empty groups are skipped.

    ``kind`` is one of ``req`` / ``allow`` / ``excl``; everything is escaped here.
    """
    rows = []
    for kind, label, symbols in groups:
        if not symbols:
            continue
        kind = kind if kind in _EL_KINDS else "neutral"
        joined = html.escape(" · ".join(symbols))
        rows.append(
            f'<div class="xrd-el-row xrd-el--{kind}"><span class="xrd-el-tag">{html.escape(label)}</span>'
            f'<span class="xrd-el-list" title="{joined}">{joined}</span></div>'
        )
    return f'<div class="xrd-el-sum">{"".join(rows)}</div>' if rows else ""


def pt_legend_html(items: Iterable[tuple[str, str]]) -> str:
    """Periodic-table legend: (kind, label) swatches matching the tile states."""
    parts = [
        f'<span class="xrd-el--{kind if kind in _EL_KINDS else "neutral"}"><span class="sw"></span>'
        f"{html.escape(label)}</span>"
        for kind, label in items
    ]
    return f'<div class="xrd-pt-legend">{"".join(parts)}</div>'


def kpi_card_html(label: str, value_html: str, sub_html: str = "") -> str:
    """Backward-compatible single-cell readout (kept for external callers)."""
    return readout_strip_html([(label, value_html, sub_html)])
