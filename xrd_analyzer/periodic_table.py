"""Periodic-table element filter: layout data, pure selection helpers and a Streamlit dialog.

The layout and the ``apply_element_selection`` / ``summarize_element_selection`` helpers are pure
Python so they can be unit-tested without Streamlit. Streamlit is imported lazily inside the
dialog functions only.

Selection model: every element is in at most one of ``required`` / ``allowed`` / ``excluded``
(or none of them = neutral). The chosen sets are written back into the sidebar multiselect keys
``req_{preset}``, ``allow_{preset}``, ``excl_{preset}`` when the user presses Apply.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Iterable, Mapping, MutableMapping

# ----------------------------------------------------------------------------- layout data
_SYMBOLS: tuple[str, ...] = (
    "H", "He",
    "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar",
    "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe",
    "Cs", "Ba",
    "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn",
    "Fr", "Ra",
    "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr",
    "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
)

GRID_COLUMNS = 18
LANTHANIDE_ROW = 9   # row 8 is a visual gap between the main table and the f-block
ACTINIDE_ROW = 10
MAIN_ROWS = tuple(range(1, 8))
GRID_ROWS = MAIN_ROWS + (LANTHANIDE_ROW, ACTINIDE_ROW)
# Main-table slots that point to the detached f-block rows (rendered as muted reference tiles).
F_BLOCK_PLACEHOLDERS: dict[tuple[int, int], str] = {(6, 3): "57–71", (7, 3): "89–103"}

# Elements the chemistry filter can act on (mirrors the sidebar multiselect options).
FILTERABLE_ELEMENTS: tuple[str, ...] = (
    "H", "Li", "Be", "B", "C", "N", "O", "F", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br",
    "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I",
    "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Yb", "Lu",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Th", "U",
)

MODE_REQUIRED = "required"
MODE_ALLOWED = "allowed"
MODE_EXCLUDED = "excluded"
MODE_CYCLE = "cycle"
MODES: tuple[str, ...] = (MODE_REQUIRED, MODE_ALLOWED, MODE_EXCLUDED, MODE_CYCLE)
NEUTRAL = "neutral"
CYCLE_ORDER: tuple[str, ...] = (NEUTRAL, MODE_REQUIRED, MODE_ALLOWED, MODE_EXCLUDED)


@dataclass(frozen=True, slots=True)
class ElementTile:
    z: int
    sym: str
    row: int
    col: int


def _grid_position(z: int) -> tuple[int, int]:
    """Standard 18-column (row, col) for atomic number ``z`` (f-block on rows 9–10)."""
    if 57 <= z <= 71:
        return LANTHANIDE_ROW, z - 57 + 3
    if 89 <= z <= 103:
        return ACTINIDE_ROW, z - 89 + 3
    if z == 1:
        return 1, 1
    if z == 2:
        return 1, 18
    for period, start, end in ((2, 3, 10), (3, 11, 18)):
        if start <= z <= end:
            idx = z - start
            return period, idx + 1 if idx < 2 else idx + 11
    for period, start, end in ((4, 19, 36), (5, 37, 54)):
        if start <= z <= end:
            return period, z - start + 1
    for period, start, end in ((6, 55, 86), (7, 87, 118)):
        if start <= z <= end:
            idx = z - start
            return period, idx + 1 if idx < 2 else idx - 13  # skip the 15 f-block slots
    raise ValueError(f"Unsupported atomic number: {z}")


PERIODIC_TABLE: tuple[ElementTile, ...] = tuple(
    ElementTile(z=z, sym=sym, row=_grid_position(z)[0], col=_grid_position(z)[1])
    for z, sym in enumerate(_SYMBOLS, start=1)
)
ATOMIC_NUMBER: dict[str, int] = {tile.sym: tile.z for tile in PERIODIC_TABLE}
TILE_BY_POSITION: dict[tuple[int, int], ElementTile] = {(tile.row, tile.col): tile for tile in PERIODIC_TABLE}


# ----------------------------------------------------------------------------- pure helpers
def sort_by_atomic_number(symbols: Iterable[str]) -> list[str]:
    """Order symbols by Z; unknown symbols go last (alphabetically)."""
    return sorted(set(symbols), key=lambda s: (ATOMIC_NUMBER.get(s, 10_000), s))


def element_state(symbol: str, required: set[str], allowed: set[str], excluded: set[str]) -> str:
    if symbol in required:
        return MODE_REQUIRED
    if symbol in excluded:
        return MODE_EXCLUDED
    if symbol in allowed:
        return MODE_ALLOWED
    return NEUTRAL


def normalize_element_selection(
    required: Iterable[str], allowed: Iterable[str], excluded: Iterable[str],
) -> tuple[set[str], set[str], set[str]]:
    """Make the three sets mutually exclusive (priority: required > excluded > allowed)."""
    req = set(required or ())
    excl = set(excluded or ()) - req
    allow = set(allowed or ()) - req - excl
    return req, allow, excl


def apply_element_selection(
    symbol: str,
    required: set[str],
    allowed: set[str],
    excluded: set[str],
    mode: str,
) -> tuple[set[str], set[str], set[str]]:
    """Return new (required, allowed, excluded) after clicking ``symbol`` with ``mode``.

    * ``required`` / ``allowed`` / ``excluded``: toggle ``symbol`` in that set; adding it removes it
      from the other two (mutual exclusivity).
    * ``cycle``: neutral → required → allowed → excluded → neutral.

    Inputs are never mutated.
    """
    req, allow, excl = set(required), set(allowed), set(excluded)
    targets = {MODE_REQUIRED: req, MODE_ALLOWED: allow, MODE_EXCLUDED: excl}
    if mode == MODE_CYCLE:
        current = element_state(symbol, req, allow, excl)
        target = CYCLE_ORDER[(CYCLE_ORDER.index(current) + 1) % len(CYCLE_ORDER)]
    elif mode in targets:
        target = NEUTRAL if symbol in targets[mode] else mode
    else:
        raise ValueError(f"Unknown selection mode: {mode!r}")

    for group in targets.values():
        group.discard(symbol)
    if target != NEUTRAL:
        targets[target].add(symbol)
    return req, allow, excl


def summarize_element_selection(
    required: Iterable[str], allowed: Iterable[str], excluded: Iterable[str],
) -> dict[str, Any]:
    """Z-ordered lists per group plus counts — used by the sidebar badges and the dialog footer."""
    req, allow, excl = sort_by_atomic_number(required), sort_by_atomic_number(allowed), sort_by_atomic_number(excluded)
    counts = {MODE_REQUIRED: len(req), MODE_ALLOWED: len(allow), MODE_EXCLUDED: len(excl)}
    total = sum(counts.values())
    text = " | ".join(
        f"{name}: {', '.join(items)}"
        for name, items in ((MODE_REQUIRED, req), (MODE_ALLOWED, allow), (MODE_EXCLUDED, excl))
        if items
    )
    return {
        MODE_REQUIRED: req,
        MODE_ALLOWED: allow,
        MODE_EXCLUDED: excl,
        "counts": counts,
        "total": total,
        "is_empty": total == 0,
        "text": text,
    }


# ----------------------------------------------------------------------------- Streamlit glue
EL_GEN_KEY = "_el_gen"


def current_element_gen(session_state: Mapping[str, Any]) -> int:
    return int(session_state.get(EL_GEN_KEY, 0) or 0)


def dialog_state_key(preset_key: str) -> str:
    return f"_pt_sel_{preset_key}"


def widget_keys(preset_key: str, gen: int = 0) -> dict[str, str]:
    """Sidebar multiselect keys that the dialog reads from / writes to."""
    suffix = f"_{gen}" if gen > 0 else ""
    return {
        MODE_REQUIRED: f"req_{preset_key}{suffix}",
        MODE_ALLOWED: f"allow_{preset_key}{suffix}",
        MODE_EXCLUDED: f"excl_{preset_key}{suffix}",
    }


def reset_element_filter_state(
    session_state: MutableMapping[str, Any],
    preset_keys: Iterable[str],
    langs: Iterable[str],
    default_preset: str = "all",
) -> bool:
    """Clear chemistry/periodic-table filter state on sample change. Returns True if any filter was active."""
    preset_list = list(preset_keys)
    gen = current_element_gen(session_state)
    was_active = session_state.get("_chem", default_preset) != default_preset
    for pk in preset_list:
        for wk in widget_keys(pk, gen).values():
            if session_state.get(wk):
                was_active = True
        d_sel = session_state.get(dialog_state_key(pk))
        if isinstance(d_sel, dict) and any(d_sel.get(m) for m in (MODE_REQUIRED, MODE_ALLOWED, MODE_EXCLUDED)):
            was_active = True

    session_state["_chem"] = default_preset
    for lang in langs:
        session_state.pop(f"chem_preset_{lang}", None)
        session_state.pop(f"chem_preset_{lang}_{gen}", None)
    for pk in preset_list:
        for wk in widget_keys(pk, gen).values():
            session_state.pop(wk, None)
        session_state.pop(dialog_state_key(pk), None)
        session_state.pop(f"pt_mode_{pk}", None)
    if was_active:
        session_state[EL_GEN_KEY] = gen + 1
    return was_active


def seed_dialog_state(preset_key: str) -> None:
    """Copy the current sidebar selection into the dialog's scratch state (button ``on_click``)."""
    import streamlit as st

    keys = widget_keys(preset_key, current_element_gen(st.session_state))
    req, allow, excl = normalize_element_selection(
        st.session_state.get(keys[MODE_REQUIRED]) or [],
        st.session_state.get(keys[MODE_ALLOWED]) or [],
        st.session_state.get(keys[MODE_EXCLUDED]) or [],
    )
    st.session_state[dialog_state_key(preset_key)] = {
        MODE_REQUIRED: sorted(req), MODE_ALLOWED: sorted(allow), MODE_EXCLUDED: sorted(excl),
    }


def _read_dialog_state(preset_key: str) -> tuple[set[str], set[str], set[str]]:
    import streamlit as st

    key = dialog_state_key(preset_key)
    if key not in st.session_state:
        seed_dialog_state(preset_key)
    sel = st.session_state[key]
    return set(sel[MODE_REQUIRED]), set(sel[MODE_ALLOWED]), set(sel[MODE_EXCLUDED])


def _write_dialog_state(preset_key: str, req: set[str], allow: set[str], excl: set[str]) -> None:
    import streamlit as st

    st.session_state[dialog_state_key(preset_key)] = {
        MODE_REQUIRED: sorted(req), MODE_ALLOWED: sorted(allow), MODE_EXCLUDED: sorted(excl),
    }


def _on_tile_click(preset_key: str, mode_key: str, symbol: str) -> None:
    import streamlit as st

    mode = st.session_state.get(mode_key) or MODE_REQUIRED
    req, allow, excl = _read_dialog_state(preset_key)
    _write_dialog_state(preset_key, *apply_element_selection(symbol, req, allow, excl, mode))


def _on_clear(preset_key: str) -> None:
    _write_dialog_state(preset_key, set(), set(), set())


def _on_apply(preset_key: str, available: tuple[str, ...]) -> None:
    """Write the scratch selection into the sidebar multiselect keys (runs before the rerun)."""
    import streamlit as st

    req, allow, excl = _read_dialog_state(preset_key)
    keys = widget_keys(preset_key, current_element_gen(st.session_state))
    # Keep the multiselect option order (same as ``available``) so the sidebar reads naturally.
    st.session_state[keys[MODE_REQUIRED]] = [s for s in available if s in req]
    st.session_state[keys[MODE_ALLOWED]] = [s for s in available if s in allow]
    st.session_state[keys[MODE_EXCLUDED]] = [s for s in available if s in excl]
    st.session_state.pop(dialog_state_key(preset_key), None)


def _render_dialog_body(preset_key: str, lang: str, available: tuple[str, ...]) -> None:
    import streamlit as st

    from .web_i18n import t
    from .web_styles import element_summary_html, pt_legend_html

    avail = set(available)
    mode_key = f"pt_mode_{preset_key}"
    mode = st.segmented_control(
        t(lang, "pt_mode_label"), list(MODES), selection_mode="single", default=MODE_REQUIRED,
        required=True, format_func=lambda m: t(lang, f"pt_mode_{m}"), key=mode_key,
        label_visibility="collapsed", width="stretch",
    ) or MODE_REQUIRED

    st.markdown(
        pt_legend_html([
            ("req", t(lang, "pt_legend_required")),
            ("allow", t(lang, "pt_legend_allowed")),
            ("excl", t(lang, "pt_legend_excluded")),
            ("neutral", t(lang, "pt_legend_neutral")),
            ("disabled", t(lang, "pt_legend_disabled")),
        ]),
        unsafe_allow_html=True,
    )
    if mode == MODE_CYCLE:
        st.caption(t(lang, "pt_hint_cycle"))
    else:
        st.caption(t(lang, "pt_hint_brush", mode=t(lang, f"pt_mode_{mode}")))

    req, allow, excl = _read_dialog_state(preset_key)
    state_css = {MODE_REQUIRED: "req", MODE_ALLOWED: "allow", MODE_EXCLUDED: "excl", NEUTRAL: "neutral"}

    # Tiles are keyed by element symbol; the wrapper container key carries the state so CSS can tint it.
    # A tile click only reruns this dialog (``st.dialog`` is a fragment), so the dialog stays open.
    with st.container(key="xrd_pt_grid"):
        for row in GRID_ROWS:
            if row == LANTHANIDE_ROW:
                st.markdown('<div class="xrd-pt-gap"></div>', unsafe_allow_html=True)
            cols = st.columns(GRID_COLUMNS, gap="xxsmall")
            for col_idx in range(1, GRID_COLUMNS + 1):
                tile = TILE_BY_POSITION.get((row, col_idx))
                cell = cols[col_idx - 1]
                if tile is None:
                    ref = F_BLOCK_PLACEHOLDERS.get((row, col_idx))
                    if ref:
                        cell.markdown(f'<div class="xrd-pt-ref">{ref}</div>', unsafe_allow_html=True)
                    continue
                if tile.sym in avail:
                    css = state_css[element_state(tile.sym, req, allow, excl)]
                else:
                    css = "disabled"
                with cell.container(key=f"xrd_pt_{css}_{tile.sym}"):
                    st.button(
                        tile.sym, key=f"pt_tile_{tile.sym}", width="stretch",
                        disabled=css == "disabled",
                        on_click=_on_tile_click, args=(preset_key, mode_key, tile.sym),
                    )

    summary = summarize_element_selection(req, allow, excl)
    if summary["is_empty"]:
        st.caption(t(lang, "pt_empty"))
    else:
        st.markdown(
            element_summary_html([
                ("req", t(lang, "pt_legend_required"), summary[MODE_REQUIRED]),
                ("allow", t(lang, "pt_legend_allowed"), summary[MODE_ALLOWED]),
                ("excl", t(lang, "pt_legend_excluded"), summary[MODE_EXCLUDED]),
            ]),
            unsafe_allow_html=True,
        )
    if summary[MODE_ALLOWED]:
        st.caption(t(lang, "pt_allow_note"))

    with st.container(horizontal=True, horizontal_alignment="right", gap="small", key="xrd_dialog_footer"):
        st.button(t(lang, "pt_clear"), key="pt_clear", on_click=_on_clear, args=(preset_key,),
                  icon=":material/restart_alt:")
        if st.button(t(lang, "pt_cancel"), key="pt_cancel"):
            st.session_state.pop(dialog_state_key(preset_key), None)
            st.rerun()
        if st.button(t(lang, "pt_apply"), key="pt_apply", type="primary", icon=":material/check:",
                     on_click=_on_apply, args=(preset_key, available)):
            st.rerun()  # full-app rerun closes the dialog and refreshes the sidebar multiselects


def open_periodic_table_dialog(preset_key: str, lang: str, available: Iterable[str] | None = None) -> None:
    """Open the periodic-table modal for ``preset_key`` (title is localized at call time)."""
    import streamlit as st

    from .web_i18n import t

    avail = tuple(available) if available is not None else FILTERABLE_ELEMENTS
    st.dialog(t(lang, "pt_dialog_title"), width="large")(_render_dialog_body)(preset_key, lang, avail)
