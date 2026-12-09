from __future__ import annotations

import json
from pathlib import Path
import re
from typing import Any, Iterable, Iterator
import zipfile


NUMBER_RE = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:/\d+(?:\.\d*)?)?")
DIF_TABLE_RE = re.compile(
    r"^\s*([+-]?\d+(?:\.\d+)?)\s+([+-]?\d+(?:\.\d+)?)\s+([+-]?\d+(?:\.\d+)?)"
    r"(?:\s+([+-]?\d+)\s+([+-]?\d+)\s+([+-]?\d+))?"
)
AMC_CODE_RE = re.compile(r"_database_code_amcsd\s+(\d+)")
ELEMENT_SYMBOLS = sorted(
    {
        "H",
        "He",
        "Li",
        "Be",
        "B",
        "C",
        "N",
        "O",
        "F",
        "Ne",
        "Na",
        "Mg",
        "Al",
        "Si",
        "P",
        "S",
        "Cl",
        "Ar",
        "K",
        "Ca",
        "Sc",
        "Ti",
        "V",
        "Cr",
        "Mn",
        "Fe",
        "Co",
        "Ni",
        "Cu",
        "Zn",
        "Ga",
        "Ge",
        "As",
        "Se",
        "Br",
        "Kr",
        "Rb",
        "Sr",
        "Y",
        "Zr",
        "Nb",
        "Mo",
        "Tc",
        "Ru",
        "Rh",
        "Pd",
        "Ag",
        "Cd",
        "In",
        "Sn",
        "Sb",
        "Te",
        "I",
        "Xe",
        "Cs",
        "Ba",
        "La",
        "Ce",
        "Pr",
        "Nd",
        "Pm",
        "Sm",
        "Eu",
        "Gd",
        "Tb",
        "Dy",
        "Ho",
        "Er",
        "Tm",
        "Yb",
        "Lu",
        "Hf",
        "Ta",
        "W",
        "Re",
        "Os",
        "Ir",
        "Pt",
        "Au",
        "Hg",
        "Tl",
        "Pb",
        "Bi",
        "Po",
        "At",
        "Rn",
        "Fr",
        "Ra",
        "Ac",
        "Th",
        "Pa",
        "U",
        "Np",
        "Pu",
        "Am",
        "Cm",
        "Bk",
        "Cf",
        "Es",
        "Fm",
        "Md",
        "No",
        "Lr",
    },
    key=len,
    reverse=True,
)

SPACE_GROUP_ALIASES = {
    "Fm3m": "Fm-3m",
    "Fd3m": "Fd-3m",
    "Pa3": "Pa-3",
    "Ia3": "Ia-3",
    "Ia3d": "Ia-3d",
    "Pm3n": "Pm-3n",
    "Pn3m": "Pn-3m",
    "Pm3m": "Pm-3m",
    "P2_1/a": "P2_1/c",
    "P2_1/n": "P2_1/c",
    "P2/n": "P2/c",
    "I2/a": "C2/c",
}


def slugify(value: str) -> str:
    cleaned = re.sub(r"[^a-zA-Z0-9]+", "_", value.strip().lower())
    return cleaned.strip("_") or "phase"


def _normalize_formula_text(raw: str | None) -> str | None:
    if not raw:
        return None
    cleaned = raw.strip().strip("'\"").strip()
    if not cleaned:
        return None
    cleaned = re.sub(r"\s+", " ", cleaned)
    if any(ch in cleaned for ch in ("(", ")", "[", "]", "/", "*", "·", "•")):
        return re.sub(r"\s+", "", cleaned)
    return cleaned.replace(" ", "")


def _extract_dif_atom_elements(lines: list[str]) -> str | None:
    atom_idx = next(
        (idx for idx, line in enumerate(lines) if line.strip().upper().startswith("ATOM") and "OCCUPANCY" in line.upper()),
        None,
    )
    if atom_idx is None:
        return None

    elements: list[str] = []
    seen: set[str] = set()
    for line in lines[atom_idx + 1 :]:
        stripped = line.strip()
        if not stripped:
            if elements:
                break
            continue
        upper = stripped.upper()
        if upper.startswith(("X-RAY", "BOUNDS", "LIMITS", "MAX.", "THE ", "2-THETA")):
            break
        parts = stripped.split()
        if len(parts) < 4:
            continue
        try:
            _fraction_to_float(parts[1])
            _fraction_to_float(parts[2])
            _fraction_to_float(parts[3])
            el = _infer_element(parts[0])
        except ValueError:
            continue
        if el not in seen:
            seen.add(el)
            elements.append(el)

    return "-".join(elements) if elements else None


def _iter_text_records(inputs: list[Path], suffixes: tuple[str, ...]) -> Iterator[tuple[str, str]]:
    for input_path in inputs:
        resolved = input_path.resolve()
        if resolved.is_dir():
            for suffix in suffixes:
                for file_path in sorted(resolved.glob(f"*{suffix}")):
                    yield str(file_path), file_path.read_text(encoding="utf-8", errors="ignore")
            continue

        if resolved.suffix.lower() == ".zip":
            with zipfile.ZipFile(resolved) as zip_file:
                for entry in sorted(zip_file.infolist(), key=lambda item: item.filename.lower()):
                    if entry.is_dir():
                        continue
                    if not entry.filename.lower().endswith(suffixes):
                        continue
                    text = zip_file.read(entry.filename).decode("utf-8", errors="ignore")
                    yield f"{resolved.name}:{entry.filename}", text
            continue

        if resolved.suffix.lower() in suffixes:
            yield str(resolved), resolved.read_text(encoding="utf-8", errors="ignore")


def parse_rruff_dif_text(
    source_name: str,
    text: str,
    min_relative_intensity: float = 5.0,
    category: str = "rruff dif",
) -> dict[str, Any]:
    lines = [line.rstrip() for line in text.splitlines()]
    nonempty_lines = [line.strip() for line in lines if line.strip()]
    if not nonempty_lines:
        raise ValueError("Empty DIF text")

    phase_name = nonempty_lines[0]
    table_start = next(
        (index for index, line in enumerate(lines) if "2-THETA" in line and "INTENSITY" in line),
        None,
    )
    if table_start is None:
        raise ValueError("DIF peak table was not found")

    peaks: list[dict[str, Any]] = []
    for line in lines[table_start + 1 :]:
        match = DIF_TABLE_RE.match(line)
        if not match:
            continue

        two_theta = float(match.group(1))
        intensity = float(match.group(2))
        if intensity < min_relative_intensity:
            continue

        hkl = None
        if match.group(4) and match.group(5) and match.group(6):
            hkl = f"{match.group(4)} {match.group(5)} {match.group(6)}"

        if intensity >= 85.0:
            meaning = f"Primary identification peak for {phase_name} imported from RRUFF DIF."
        elif intensity >= 45.0:
            meaning = f"Strong supporting reflection for {phase_name} imported from RRUFF DIF."
        else:
            meaning = f"Supporting reflection for {phase_name} imported from RRUFF DIF."

        peaks.append(
            {
                "two_theta": round(two_theta, 4),
                "relative_intensity": round(intensity, 2),
                "hkl": hkl,
                "meaning": meaning,
            }
        )

    if not peaks:
        raise ValueError("No DIF peaks above threshold")

    note_lines = list(nonempty_lines[1:6])
    amcsd_line = next((line for line in nonempty_lines if "_database_code_amcsd" in line), None)
    if amcsd_line and amcsd_line not in note_lines:
        note_lines.append(amcsd_line)
    notes = "; ".join(note_lines)
    formula = _extract_dif_atom_elements(lines)
    phase_stub = Path(source_name.split(":", maxsplit=1)[-1]).stem
    return {
        "phase_id": slugify(f"rruff_{phase_stub}"),
        "name": phase_name,
        "formula": formula,
        "category": category,
        "notes": notes or f"Imported from {source_name}",
        "source_name": "rruff-dif",
        "source_file": source_name,
        "peaks": peaks,
    }


def build_reference_library_from_rruff_dif(
    inputs: list[Path],
    min_relative_intensity: float = 5.0,
    category: str = "rruff dif",
) -> tuple[dict[str, Any], list[str]]:
    phases_by_id: dict[str, dict[str, Any]] = {}
    skipped: list[str] = []
    source_count = 0

    for source_name, text in _iter_text_records(inputs, suffixes=(".txt", ".dif")):
        source_count += 1
        try:
            phase = parse_rruff_dif_text(
                source_name=source_name,
                text=text,
                min_relative_intensity=min_relative_intensity,
                category=category,
            )
        except Exception as exc:
            skipped.append(f"{source_name}: {exc}")
            continue

        existing = phases_by_id.get(phase["phase_id"])
        if existing is None or len(phase["peaks"]) > len(existing.get("peaks", [])):
            phases_by_id[phase["phase_id"]] = phase

    library = {
        "metadata": {
            "name": "RRUFF DIF reference library",
            "source_name": "rruff-dif",
            "phase_count": len(phases_by_id),
            "source_file_count": source_count,
            "skipped_count": len(skipped),
        },
        "phases": sorted(phases_by_id.values(), key=lambda phase: phase["name"].lower()),
    }
    return library, skipped


def _fraction_to_float(value: str) -> float:
    token = value.strip()
    if "/" in token:
        numerator, denominator = token.split("/", maxsplit=1)
        return float(numerator) / float(denominator)
    return float(token)


def _infer_element(label: str) -> str:
    lowered = label.strip().lower()
    if lowered.startswith(("wat", "ow", "oh", "oa", "ob", "oc", "od", "oe", "of", "og")):
        return "O"
    if lowered.startswith(("hw", "hh", "hd", "h")):
        return "H"
    if lowered.startswith("nh"):
        return "N"

    for symbol in ELEMENT_SYMBOLS:
        if label.startswith(symbol):
            return symbol
    raise ValueError(f"Could not infer element symbol from atom label '{label}'")


def _normalize_space_group(space_group: str) -> str:
    cleaned = space_group.strip().lstrip("*")
    return SPACE_GROUP_ALIASES.get(cleaned, cleaned)


def _build_structure_from_amc_text(text: str):
    try:
        from pymatgen.analysis.diffraction.xrd import XRDCalculator
        from pymatgen.core import Lattice, Structure
    except ImportError as exc:
        raise SystemExit(
            "pymatgen is required for AMC conversion. Install it with "
            "`pip install -r requirements-optional.txt`."
        ) from exc

    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if len(lines) < 6:
        raise ValueError("AMC text is too short")

    code_index = next((index for index, line in enumerate(lines) if line.startswith("_database_code_amcsd")), None)
    if code_index is None or code_index + 1 >= len(lines):
        raise ValueError("AMC database code or cell line missing")

    cell_tokens = lines[code_index + 1].split()
    if len(cell_tokens) < 7:
        raise ValueError("AMC cell line is incomplete")

    a, b, c, alpha, beta, gamma = (_fraction_to_float(token) for token in cell_tokens[:6])
    space_group = _normalize_space_group(cell_tokens[6])

    atom_header_index = next((index for index, line in enumerate(lines) if line.lower().startswith("atom")), None)
    if atom_header_index is None:
        raise ValueError("AMC atom section missing")

    species: list[str] = []
    coords: list[list[float]] = []
    for line in lines[atom_header_index + 1 :]:
        parts = line.split()
        if len(parts) < 4:
            continue
        label = parts[0]
        try:
            x = _fraction_to_float(parts[1])
            y = _fraction_to_float(parts[2])
            z = _fraction_to_float(parts[3])
        except ValueError:
            continue
        try:
            element = _infer_element(label)
        except ValueError:
            continue
        species.append(element)
        coords.append([x, y, z])

    if not species:
        raise ValueError("No usable AMC atom coordinates found")

    lattice = Lattice.from_parameters(a, b, c, alpha, beta, gamma)
    structure = Structure.from_spacegroup(space_group, lattice, species, coords)
    return structure


def parse_amc_text_to_phase(
    source_name: str,
    text: str,
    wavelength: str,
    min_relative_intensity: float = 5.0,
    two_theta_min: float = 5.0,
    two_theta_max: float = 90.0,
    category: str = "amcsd amc",
) -> dict[str, Any]:
    try:
        from pymatgen.analysis.diffraction.xrd import XRDCalculator
    except ImportError as exc:
        raise SystemExit(
            "pymatgen is required for AMC conversion. Install it with "
            "`pip install -r requirements-optional.txt`."
        ) from exc

    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines:
        raise ValueError("Empty AMC text")

    structure = _build_structure_from_amc_text(text)
    calculator = XRDCalculator(wavelength=wavelength)
    pattern = calculator.get_pattern(structure, two_theta_range=(two_theta_min, two_theta_max))

    peaks: list[dict[str, Any]] = []
    for two_theta, intensity, hkl_group in zip(pattern.x, pattern.y, pattern.hkls):
        if intensity < min_relative_intensity:
            continue
        hkl = None
        if hkl_group:
            first_entry = hkl_group[0]
            if isinstance(first_entry, dict) and "hkl" in first_entry:
                hkl = " ".join(str(part) for part in first_entry["hkl"])
            else:
                hkl = " ".join(str(part) for part in first_entry)
        peaks.append(
            {
                "two_theta": round(float(two_theta), 4),
                "relative_intensity": round(float(intensity), 2),
                "hkl": hkl,
                "meaning": None,
            }
        )

    if not peaks:
        raise ValueError("No AMC peaks above threshold")

    phase_name = lines[0]
    try:
        formula = _normalize_formula_text(structure.composition.reduced_formula)
    except Exception:
        formula = None
    notes = "; ".join(lines[1:5])
    code_match = next((AMC_CODE_RE.search(line) for line in lines if line.startswith("_database_code_amcsd")), None)
    code_text = code_match.group(1) if code_match else Path(source_name).stem
    return {
        "phase_id": slugify(f"amcsd_{code_text}_{phase_name}"),
        "name": phase_name,
        "formula": formula,
        "category": category,
        "notes": notes or f"Imported from {source_name}",
        "source_name": "amcsd-amc",
        "source_file": source_name,
        "peaks": peaks,
    }


def build_reference_library_from_amc(
    inputs: list[Path],
    wavelength: str = "CuKa",
    min_relative_intensity: float = 5.0,
    two_theta_min: float = 5.0,
    two_theta_max: float = 90.0,
    category: str = "amcsd amc",
    max_files: int | None = None,
) -> tuple[dict[str, Any], list[str]]:
    phases_by_id: dict[str, dict[str, Any]] = {}
    skipped: list[str] = []
    source_count = 0

    for source_name, text in _iter_text_records(inputs, suffixes=(".amc",)):
        source_count += 1
        if max_files is not None and len(phases_by_id) >= max_files:
            break
        try:
            phase = parse_amc_text_to_phase(
                source_name=source_name,
                text=text,
                wavelength=wavelength,
                min_relative_intensity=min_relative_intensity,
                two_theta_min=two_theta_min,
                two_theta_max=two_theta_max,
                category=category,
            )
        except Exception as exc:
            skipped.append(f"{source_name}: {exc}")
            continue

        existing = phases_by_id.get(phase["phase_id"])
        if existing is None or len(phase["peaks"]) > len(existing.get("peaks", [])):
            phases_by_id[phase["phase_id"]] = phase

    library = {
        "metadata": {
            "name": "AMCSD AMC reference library",
            "source_name": "amcsd-amc",
            "phase_count": len(phases_by_id),
            "source_file_count": source_count,
            "skipped_count": len(skipped),
        },
        "phases": sorted(phases_by_id.values(), key=lambda phase: phase["name"].lower()),
    }
    return library, skipped


def write_reference_library(
    library: dict[str, Any],
    output_path: Path,
    skipped: Iterable[str] | None = None,
    skipped_log: Path | None = None,
) -> dict[str, Any]:
    output_path.write_text(json.dumps(library, indent=2), encoding="utf-8")
    if skipped_log is not None and skipped is not None:
        skipped_log.write_text("\n".join(skipped), encoding="utf-8")
    return library
