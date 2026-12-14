from __future__ import annotations

import gzip
import hashlib
import json
import math
import pickle
import re
import tempfile
from pathlib import Path

from .models import Phase, ReferencePeak, two_theta_to_d_spacing


CURATED_LIBRARY_FILENAMES = (
    "reference_library.sample.json",
    "reference_library.na_cro2.json",
    "reference_library.broad_starter.json",
    "reference_library.curated_extended.json",
    "reference_library.battery_extended.json",
    "reference_library.chalcogenide_oxide_curated.json",
    "reference_library.nextgen_battery_curated.json",
)
JADE_EXPORT_FILENAME = "reference_library.jade_local_exports.json"

ELEMENT_TOKEN_RE = re.compile(r"([A-Z][a-z]?)")
EXOTIC_GAS_FORMULAS = {"H", "H2", "He", "Ne", "Ar", "Kr", "Xe", "N", "N2", "O2"}
EXOTIC_NOTE_KEYWORDS = ("parahydrogen", "solid helium", "high pressure", "kbar", "gpa")

CACHE_SCHEMA_VERSION = "v2"
_LIBRARY_CACHE: dict[tuple[object, ...], tuple[list[Phase], list[Path]]] = {}


VALID_ELEMENTS = {
    "H","He","Li","Be","B","C","N","O","F","Ne","Na","Mg","Al","Si","P","S","Cl","Ar",
    "K","Ca","Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Ga","Ge","As","Se","Br","Kr",
    "Rb","Sr","Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd","In","Sn","Sb","Te","I","Xe",
    "Cs","Ba","La","Ce","Pr","Nd","Pm","Sm","Eu","Gd","Tb","Dy","Ho","Er","Tm","Yb","Lu",
    "Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg","Tl","Pb","Bi","Po","At","Rn",
    "Fr","Ra","Ac","Th","Pa","U","Np","Pu",
}


def _parse_formula_tokens(text: str) -> set[str]:
    # Strip numeric coefficients, hydrate separators (*, ·, •, ., !), brackets, charge signs
    cleaned = re.sub(r"[*·•.,!()\[\]{}+\-]+", " ", text)
    cleaned = re.sub(r"\d+(?:\.\d+)?", " ", cleaned)
    tokens = [tok for tok in cleaned.split() if tok]
    if not tokens:
        return set()
    # Every token must decompose completely into valid element symbols (e.g. KV3P4O17 -> K,V,P,O)
    elements: set[str] = set()
    for tok in tokens:
        pos = 0
        while pos < len(tok):
            m = ELEMENT_TOKEN_RE.match(tok, pos)
            if not m or m.group(1) not in VALID_ELEMENTS:
                return set()
            elements.add(m.group(1))
            pos = m.end()
    return elements


def extract_elements(formula: str | None, name: str = "") -> set[str]:
    """Extract chemical element symbols from formula or AMCSD formula-like phase names."""
    target = (formula or "").strip()
    if target:
        parsed = _parse_formula_tokens(target)
        if parsed:
            return parsed
        # Fallback for formulas with minor non-element annotations (e.g., 'Na2Cr2O7·2H2O')
        cleaned = re.sub(r"\d+(?:\.\d+)?", " ", target)
        return {m.group(1) for m in ELEMENT_TOKEN_RE.finditer(cleaned) if m.group(1) in VALID_ELEMENTS}

    name_clean = (name or "").strip()
    if not name_clean:
        return set()
    # AMCSD stores formulas in `name` with `formula=None` (e.g., 'KV3P4O17', 'Na(NH4)CrO4*2H2O').
    # Only parse `name` if the entire string strictly decomposes into valid chemical element tokens
    # so mineral names like 'Quartz' or 'Garronite-Ca' return set() instead of false elements.
    return _parse_formula_tokens(name_clean)


def is_exotic_ambient_unlikely(phase: Phase) -> bool:
    """Flag cryogenic/high-pressure condensed-gas phases (e.g., solid H2/He at kbar) unlikely in lab XRD."""
    formula_clean = (phase.formula or "").replace(" ", "").strip()
    name_lower = phase.name.lower()
    notes_lower = (phase.notes or "").lower()
    if formula_clean in EXOTIC_GAS_FORMULAS:
        return True
    if name_lower in {"hydrogen", "helium", "neon", "argon", "krypton", "xenon", "nitrogen"}:
        return True
    if any(kw in notes_lower for kw in EXOTIC_NOTE_KEYWORDS):
        return True
    return False


def _convert_cu_two_theta(cu_two_theta: float, wavelength: float) -> tuple[float, float]:
    """Convert Cu Kalpha (1.5406 A) reference 2theta to target wavelength and return (2theta, d)."""
    cu_wavelength = 1.5406
    d_spacing = two_theta_to_d_spacing(cu_two_theta, cu_wavelength)
    if abs(wavelength - cu_wavelength) < 1e-4:
        return cu_two_theta, d_spacing
    if d_spacing <= 0 or math.isinf(d_spacing):
        return cu_two_theta, d_spacing
    sin_theta = wavelength / (2.0 * d_spacing)
    if sin_theta >= 1.0:
        return 180.0, d_spacing
    return round(2.0 * math.degrees(math.asin(sin_theta)), 4), d_spacing


def _load_reference_file(path: Path, wavelength: float) -> list[Phase]:
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            data = json.load(fh)
    else:
        data = json.loads(path.read_text(encoding="utf-8"))
    phases: list[Phase] = []

    for phase_data in data.get("phases", []):
        peaks: list[ReferencePeak] = []
        for peak_data in phase_data.get("peaks", []):
            raw_two_theta = float(peak_data["two_theta"])
            two_theta, d_spacing = _convert_cu_two_theta(raw_two_theta, wavelength)
            if two_theta >= 179.9:
                continue
            peaks.append(
                ReferencePeak(
                    two_theta=two_theta,
                    relative_intensity=float(peak_data["relative_intensity"]),
                    hkl=peak_data.get("hkl"),
                    meaning=peak_data.get("meaning"),
                    d_spacing=d_spacing,
                )
            )

        name = phase_data["name"]
        formula = phase_data.get("formula")
        phases.append(
            Phase(
                phase_id=phase_data["phase_id"],
                name=name,
                formula=formula,
                category=phase_data.get("category"),
                notes=phase_data.get("notes"),
                peaks=sorted(peaks, key=lambda peak: peak.two_theta),
                elements=frozenset(extract_elements(formula, name)),
            )
        )

    del data
    if not phases:
        raise ValueError(f"No phases found in reference library {path}")

    return phases


def _logical_filename(path: Path) -> str:
    return path.name[:-3] if path.name.endswith(".gz") else path.name


def _resolve_source_paths(
    resolved_path: Path,
    scope: str,
    exclude_jade_exports: bool,
) -> list[Path]:
    if not resolved_path.is_dir():
        return [resolved_path]

    # Collect both raw .json and .json.gz; prefer .json.gz when both exist for the same logical file
    # so local runs match the compressed deployed library without double-parsing raw JSON.
    by_logical: dict[str, Path] = {}
    for p in resolved_path.glob("*.json"):
        by_logical[_logical_filename(p)] = p
    for p in resolved_path.glob("*.json.gz"):
        by_logical[_logical_filename(p)] = p

    all_paths = [by_logical[name] for name in sorted(by_logical)]
    if not all_paths:
        raise ValueError(f"No JSON reference files found in {resolved_path}")

    if scope == "battery_curated":
        curated_set = set(CURATED_LIBRARY_FILENAMES)
        if not exclude_jade_exports:
            curated_set.add(JADE_EXPORT_FILENAME)
        selected = [p for p in all_paths if _logical_filename(p) in curated_set]
        if not selected:
            selected = [p for p in all_paths if p.stat().st_size < 2_000_000]
    else:
        selected = all_paths

    if exclude_jade_exports:
        selected = [p for p in selected if _logical_filename(p) != JADE_EXPORT_FILENAME]

    if not selected:
        raise ValueError(f"No JSON reference files matched scope='{scope}' in {resolved_path}")
    return selected


def _cache_file_path(cache_key_str: str) -> Path:
    digest = hashlib.sha256(cache_key_str.encode("utf-8")).hexdigest()[:16]
    cache_dir = Path(tempfile.gettempdir()) / "xrd_peak_analyzer_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    return cache_dir / f"ref_{digest}.pkl"


def load_reference_library(
    path: Path,
    wavelength: float,
    scope: str = "all",
    exclude_jade_exports: bool = False,
    use_cache: bool = True,
) -> tuple[list[Phase], list[Path]]:
    resolved_path = path.resolve()
    source_paths = _resolve_source_paths(
        resolved_path=resolved_path,
        scope=scope,
        exclude_jade_exports=exclude_jade_exports,
    )
    signatures = tuple(
        (str(p), p.stat().st_mtime_ns, p.stat().st_size) for p in source_paths
    )
    mem_key = (
        CACHE_SCHEMA_VERSION,
        str(resolved_path),
        round(wavelength, 5),
        scope,
        exclude_jade_exports,
        signatures,
    )

    if use_cache and mem_key in _LIBRARY_CACHE:
        return _LIBRARY_CACHE[mem_key]

    disk_cache = _cache_file_path(repr(mem_key))
    if use_cache and disk_cache.exists():
        try:
            cached_phases = pickle.loads(disk_cache.read_bytes())
            if isinstance(cached_phases, list) and cached_phases:
                result = (cached_phases, source_paths)
                _LIBRARY_CACHE[mem_key] = result
                return result
        except Exception:
            pass

    merged_phases: dict[str, Phase] = {}
    for source_path in source_paths:
        for phase in _load_reference_file(source_path, wavelength):
            existing = merged_phases.get(phase.phase_id)
            if existing is None or len(phase.peaks) >= len(existing.peaks):
                merged_phases[phase.phase_id] = phase

    phases = sorted(merged_phases.values(), key=lambda phase: phase.name.lower())
    if not phases:
        raise ValueError(f"No phases could be loaded from {resolved_path}")

    if use_cache:
        _LIBRARY_CACHE[mem_key] = (phases, source_paths)
        try:
            disk_cache.write_bytes(pickle.dumps(phases, protocol=pickle.HIGHEST_PROTOCOL))
        except Exception:
            pass

    return phases, source_paths
