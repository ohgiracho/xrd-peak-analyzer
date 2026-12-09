from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Callable


WAVELENGTH = "CuKa"
TWO_THETA_RANGE = (10.0, 90.0)
MIN_RELATIVE_INTENSITY = 5.0
OUTPUT_PATH = Path("data/reference_library.curated_extended.json")


@dataclass(frozen=True)
class PhaseSpec:
    phase_id: str
    name: str
    formula: str
    category: str
    notes: str
    builder: Callable[[], object]


def hkl_to_text(hkl_value: object) -> str:
    if isinstance(hkl_value, (list, tuple)):
        return " ".join(str(part) for part in hkl_value)
    return str(hkl_value)


def fcc(a: float, element: str):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup("Fm-3m", Lattice.cubic(a), [element], [[0, 0, 0]])


def bcc(a: float, element: str):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup("Im-3m", Lattice.cubic(a), [element], [[0, 0, 0]])


def hcp(a: float, c: float, element: str):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "P6_3/mmc",
        Lattice.hexagonal(a, c),
        [element],
        [[1 / 3, 2 / 3, 1 / 4]],
    )


def rocksalt(a: float, cation: str, anion: str):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "Fm-3m",
        Lattice.cubic(a),
        [cation, anion],
        [[0, 0, 0], [0.5, 0.5, 0.5]],
    )


def fluorite(a: float, cation: str, anion: str):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "Fm-3m",
        Lattice.cubic(a),
        [cation, anion],
        [[0, 0, 0], [0.25, 0.25, 0.25]],
    )


def wurtzite(a: float, c: float, cation: str, anion: str, u: float):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "P6_3mc",
        Lattice.hexagonal(a, c),
        [cation, anion],
        [[1 / 3, 2 / 3, 0.0], [1 / 3, 2 / 3, u]],
    )


def rutile(a: float, c: float, cation: str, oxygen_u: float = 0.305):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "P4_2/mnm",
        Lattice.tetragonal(a, c),
        [cation, "O"],
        [[0, 0, 0], [oxygen_u, oxygen_u, 0.0]],
    )


def spinel(a: float, a_site: str, b_site: str, oxygen_u: float = 0.261):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "Fd-3m",
        Lattice.cubic(a),
        [a_site, b_site, "O"],
        [[0.125, 0.125, 0.125], [0.5, 0.5, 0.5], [oxygen_u, oxygen_u, oxygen_u]],
    )


def cuprite(a: float):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "Pn-3m",
        Lattice.cubic(a),
        ["O", "Cu"],
        [[0, 0, 0], [0.25, 0.25, 0.25]],
    )


def brucite_like(a: float, c: float, metal: str, oxygen_z: float, hydrogen_z: float):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "P-3m1",
        Lattice.hexagonal(a, c),
        [metal, "O", "H"],
        [[0, 0, 0], [1 / 3, 2 / 3, oxygen_z], [1 / 3, 2 / 3, hydrogen_z]],
    )


def calcite(a: float, c: float, oxygen_x: float = 0.257):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "R-3c",
        Lattice.hexagonal(a, c),
        ["Ca", "C", "O"],
        [[0, 0, 0.25], [0, 0, 0], [oxygen_x, 0, 0.25]],
    )


def zinc_blende(a: float, cation: str, anion: str):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "F-43m",
        Lattice.cubic(a),
        [cation, anion],
        [[0, 0, 0], [0.25, 0.25, 0.25]],
    )


def layered_r3m(a: float, c: float, alkali: str, transition_metal: str, oxygen_z: float = 0.241):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "R-3m",
        Lattice.hexagonal(a, c),
        [alkali, transition_metal, "O"],
        [[0, 0, 0.5], [0, 0, 0], [0, 0, oxygen_z]],
    )


def layered_r3m_mixed(
    a: float,
    c: float,
    alkali: str,
    transition_metal_mix: dict[str, float],
    oxygen_z: float = 0.241,
):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "R-3m",
        Lattice.hexagonal(a, c),
        [{alkali: 1.0}, transition_metal_mix, {"O": 1.0}],
        [[0, 0, 0.5], [0, 0, 0], [0, 0, oxygen_z]],
    )


PHASES = [
    PhaseSpec("fe3o4_magnetite", "Fe3O4-magnetite", "Fe3O4", "oxide impurity", "Common spinel iron oxide impurity.", lambda: spinel(8.396, "Fe", "Fe", 0.254)),
    PhaseSpec("coo_rocksalt", "CoO", "CoO", "oxide impurity", "Rock-salt cobalt oxide reference.", lambda: rocksalt(4.261, "Co", "O")),
    PhaseSpec("mno_rocksalt", "MnO", "MnO", "oxide impurity", "Rock-salt manganese oxide reference.", lambda: rocksalt(4.445, "Mn", "O")),
    PhaseSpec("mgo_periclase", "MgO", "MgO", "oxide impurity", "Periclase magnesium oxide reference.", lambda: rocksalt(4.211, "Mg", "O")),
    PhaseSpec("cao_lime", "CaO", "CaO", "oxide impurity", "Lime or ceramic contamination candidate.", lambda: rocksalt(4.811, "Ca", "O")),
    PhaseSpec("nacl_halite", "NaCl-halite", "NaCl", "salt impurity", "Halite-like salt contamination reference.", lambda: rocksalt(5.640, "Na", "Cl")),
    PhaseSpec("kcl_sylvite", "KCl-sylvite", "KCl", "salt impurity", "Sylvite-like salt contamination reference.", lambda: rocksalt(6.291, "K", "Cl")),
    PhaseSpec("lif_rocksalt", "LiF", "LiF", "salt impurity", "Useful for fluoride precursor or byproduct screening.", lambda: rocksalt(4.026, "Li", "F")),
    PhaseSpec("caf2_fluorite", "CaF2-fluorite", "CaF2", "salt impurity", "Fluorite calcium fluoride reference.", lambda: fluorite(5.462, "Ca", "F")),
    PhaseSpec("ceo2_fluorite", "CeO2", "CeO2", "oxide impurity", "Cerium oxide fluorite reference.", lambda: fluorite(5.411, "Ce", "O")),
    PhaseSpec("zno_wurtzite", "ZnO-wurtzite", "ZnO", "oxide impurity", "Wurtzite ZnO reference.", lambda: wurtzite(3.249, 5.206, "Zn", "O", 0.382)),
    PhaseSpec("cu2o_cuprite", "Cu2O-cuprite", "Cu2O", "oxide impurity", "Cuprite copper(I) oxide reference.", lambda: cuprite(4.2696)),
    PhaseSpec("sno2_cassiterite", "SnO2-cassiterite", "SnO2", "oxide impurity", "Cassiterite tin oxide reference.", lambda: rutile(4.738, 3.187, "Sn", 0.306)),
    PhaseSpec("mno2_beta", "MnO2-beta", "MnO2", "oxide impurity", "Rutile-type beta-MnO2 reference.", lambda: rutile(4.398, 2.873, "Mn", 0.305)),
    PhaseSpec("limn2o4_spinel", "LiMn2O4-spinel", "LiMn2O4", "battery active material", "Spinel lithium manganese oxide reference.", lambda: spinel(8.247, "Li", "Mn", 0.263)),
    PhaseSpec("linio2_layered", "LiNiO2-layered", "LiNiO2", "battery active material", "Layered O3-type lithium nickel oxide reference.", lambda: layered_r3m(2.88, 14.20, "Li", "Ni", 0.241)),
    PhaseSpec("ncm111_layered", "NCM111-layered", "LiNi0.33Co0.33Mn0.33O2", "battery cathode", "Approximate layered NCM111 cathode reference.", lambda: layered_r3m_mixed(2.857, 14.20, "Li", {"Ni": 0.333, "Co": 0.333, "Mn": 0.334}, 0.241)),
    PhaseSpec("ncm523_layered", "NCM523-layered", "LiNi0.5Co0.2Mn0.3O2", "battery cathode", "Approximate layered NCM523 cathode reference.", lambda: layered_r3m_mixed(2.864, 14.22, "Li", {"Ni": 0.5, "Co": 0.2, "Mn": 0.3}, 0.241)),
    PhaseSpec("ncm622_layered", "NCM622-layered", "LiNi0.6Co0.2Mn0.2O2", "battery cathode", "Approximate layered NCM622 cathode reference.", lambda: layered_r3m_mixed(2.866, 14.23, "Li", {"Ni": 0.6, "Co": 0.2, "Mn": 0.2}, 0.241)),
    PhaseSpec("ncm811_layered", "NCM811-layered", "LiNi0.8Co0.1Mn0.1O2", "battery cathode", "Approximate layered NCM811 cathode reference.", lambda: layered_r3m_mixed(2.870, 14.21, "Li", {"Ni": 0.8, "Co": 0.1, "Mn": 0.1}, 0.241)),
    PhaseSpec("nca_layered", "NCA-layered", "LiNi0.8Co0.15Al0.05O2", "battery cathode", "Approximate layered NCA cathode reference.", lambda: layered_r3m_mixed(2.865, 14.20, "Li", {"Ni": 0.8, "Co": 0.15, "Al": 0.05}, 0.241)),
    PhaseSpec("fe_alpha_bcc", "Iron-alpha", "Fe", "metal contamination", "BCC alpha-iron or steel contamination reference.", lambda: bcc(2.866, "Fe")),
    PhaseSpec("cr_bcc", "Chromium", "Cr", "metal contamination", "Metal chromium contamination reference.", lambda: bcc(2.885, "Cr")),
    PhaseSpec("mo_bcc", "Molybdenum", "Mo", "holder or metal contamination", "Molybdenum holder or furnace part reference.", lambda: bcc(3.147, "Mo")),
    PhaseSpec("w_bcc", "Tungsten", "W", "holder or metal contamination", "Tungsten holder or heating element reference.", lambda: bcc(3.165, "W")),
    PhaseSpec("ni_fcc", "Nickel", "Ni", "metal contamination", "FCC nickel metal reference.", lambda: fcc(3.524, "Ni")),
    PhaseSpec("ag_fcc", "Silver", "Ag", "metal contamination", "FCC silver metal reference.", lambda: fcc(4.086, "Ag")),
    PhaseSpec("au_fcc", "Gold", "Au", "metal contamination", "FCC gold metal reference.", lambda: fcc(4.078, "Au")),
    PhaseSpec("pt_fcc", "Platinum", "Pt", "metal contamination", "FCC platinum metal reference.", lambda: fcc(3.924, "Pt")),
    PhaseSpec("co_hcp", "Cobalt-hcp", "Co", "metal contamination", "HCP cobalt metal reference.", lambda: hcp(2.507, 4.069, "Co")),
    PhaseSpec("ti_hcp", "Titanium-alpha", "Ti", "metal contamination", "Alpha titanium metal or substrate reference.", lambda: hcp(2.951, 4.684, "Ti")),
    PhaseSpec("mg_hcp", "Magnesium", "Mg", "metal contamination", "Hexagonal magnesium metal reference.", lambda: hcp(3.209, 5.211, "Mg")),
    PhaseSpec("zn_hcp", "Zinc", "Zn", "metal contamination", "Hexagonal zinc metal reference.", lambda: hcp(2.665, 4.947, "Zn")),
    PhaseSpec("mgoh2_brucite", "Mg(OH)2-brucite", "Mg(OH)2", "hydroxide impurity", "Layered brucite magnesium hydroxide reference.", lambda: brucite_like(3.147, 4.769, "Mg", 0.233, 0.436)),
    PhaseSpec("nioh2_beta", "Ni(OH)2-beta", "Ni(OH)2", "hydroxide impurity", "Beta nickel hydroxide reference.", lambda: brucite_like(3.126, 4.605, "Ni", 0.241, 0.430)),
    PhaseSpec("cooh2_beta", "Co(OH)2-beta", "Co(OH)2", "hydroxide impurity", "Beta cobalt hydroxide reference.", lambda: brucite_like(3.173, 4.640, "Co", 0.243, 0.430)),
    PhaseSpec("caco3_calcite", "CaCO3-calcite", "CaCO3", "carbonate impurity", "Calcite reference for carbonate contamination.", lambda: calcite(4.989, 17.061, 0.257)),
    PhaseSpec("sic_3c", "SiC-3C", "SiC", "substrate or ceramic", "Cubic silicon carbide reference.", lambda: zinc_blende(4.3596, "Si", "C")),
    PhaseSpec("zns_sphalerite", "ZnS-sphalerite", "ZnS", "substrate or impurity", "Cubic sphalerite zinc sulfide reference.", lambda: zinc_blende(5.409, "Zn", "S")),
]


def build_peaks(pattern, phase_name: str) -> list[dict[str, object]]:
    kept = [
        (two_theta, intensity, hkls)
        for two_theta, intensity, hkls in zip(pattern.x, pattern.y, pattern.hkls)
        if intensity >= MIN_RELATIVE_INTENSITY
    ]

    if not kept:
        return []

    highest_intensity = max(float(item[1]) for item in kept)
    peaks: list[dict[str, object]] = []
    for two_theta, intensity, hkl_group in kept:
        hkl_text = None
        if hkl_group:
            first_entry = hkl_group[0]
            if isinstance(first_entry, dict) and "hkl" in first_entry:
                hkl_text = hkl_to_text(first_entry["hkl"])
            else:
                hkl_text = hkl_to_text(first_entry)

        relative_intensity = round(float(intensity), 2)
        if float(intensity) >= highest_intensity * 0.85:
            meaning = f"Primary identification peak for {phase_name}."
        elif float(intensity) >= highest_intensity * 0.45:
            meaning = f"Strong supporting reflection for {phase_name}."
        else:
            meaning = f"Supporting reflection for {phase_name}."

        peaks.append(
            {
                "two_theta": round(float(two_theta), 4),
                "relative_intensity": relative_intensity,
                "hkl": hkl_text,
                "meaning": meaning,
            }
        )

    return peaks


def build_library() -> dict[str, object]:
    try:
        from pymatgen.analysis.diffraction.xrd import XRDCalculator
    except ImportError as exc:
        raise SystemExit(
            "pymatgen is required to generate the curated starter library. "
            "Install it with `pip install -r requirements-optional.txt`."
        ) from exc

    calculator = XRDCalculator(wavelength=WAVELENGTH)
    phases = []

    for spec in PHASES:
        structure = spec.builder()
        pattern = calculator.get_pattern(structure, two_theta_range=TWO_THETA_RANGE)
        peaks = build_peaks(pattern=pattern, phase_name=spec.name)
        if not peaks:
            continue

        phases.append(
            {
                "phase_id": spec.phase_id,
                "name": spec.name,
                "formula": spec.formula,
                "category": spec.category,
                "notes": spec.notes,
                "source_name": "curated-generated",
                "peaks": peaks,
            }
        )

    phases.sort(key=lambda phase: phase["name"].lower())
    return {
        "metadata": {
            "name": "Curated extended common reference library",
            "wavelength_angstrom": 1.5406,
            "notes": (
                "Curated Cu Kalpha library generated from approximate textbook crystal "
                "structures for broad first-pass screening. Validate against CIF-derived "
                "references before research decisions."
            ),
            "phase_count": len(phases),
        },
        "phases": phases,
    }


def main() -> int:
    library = build_library()
    OUTPUT_PATH.write_text(json.dumps(library, indent=2), encoding="utf-8")
    print(f"Wrote {len(library['phases'])} phases to {OUTPUT_PATH.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
