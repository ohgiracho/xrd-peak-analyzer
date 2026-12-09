from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Callable


WAVELENGTH = "CuKa"
TWO_THETA_RANGE = (10.0, 90.0)
MIN_RELATIVE_INTENSITY = 5.0
OUTPUT_PATH = Path(__file__).resolve().parents[1] / "data" / "reference_library.battery_extended.json"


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


def lifepo4_olivine():
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "Pnma",
        Lattice.orthorhombic(10.332, 6.010, 4.692),
        ["Li", "Fe", "P", "O", "O", "O"],
        [
            [0.0, 0.0, 0.0],
            [0.282, 0.25, 0.974],
            [0.095, 0.25, 0.418],
            [0.097, 0.25, 0.743],
            [0.457, 0.25, 0.206],
            [0.166, 0.046, 0.285],
        ],
    )


def lto_spinel():
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "Fd-3m",
        Lattice.cubic(8.359),
        [{"Li": 1.0}, {"Ti": 0.8333, "Li": 0.1667}, {"O": 1.0}],
        [[0.125, 0.125, 0.125], [0.5, 0.5, 0.5], [0.262, 0.262, 0.262]],
    )


def lioh_tetragonal():
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "P4/nmm",
        Lattice.tetragonal(3.549, 4.334),
        ["Li", "O", "H"],
        [[0.0, 0.0, 0.0], [0.0, 0.5, 0.193], [0.0, 0.5, 0.405]],
    )


def antifluorite(a: float, cation: str, anion: str):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "Fm-3m",
        Lattice.cubic(a),
        [anion, cation],
        [[0.0, 0.0, 0.0], [0.25, 0.25, 0.25]],
    )


def rocksalt(a: float, cation: str, anion: str):
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "Fm-3m",
        Lattice.cubic(a),
        [cation, anion],
        [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
    )


def pyrite_fes2():
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "Pa-3",
        Lattice.cubic(5.417),
        ["Fe", "S"],
        [[0.0, 0.0, 0.0], [0.385, 0.385, 0.385]],
    )


def na2cro4_orthorhombic():
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "Cmcm",
        Lattice.orthorhombic(5.861, 9.259, 7.138),
        ["Na", "Na", "Cr", "O", "O"],
        [
            [0.0, 0.0, 0.0],
            [0.0, 0.343, 0.25],
            [0.0, 0.680, 0.25],
            [0.0, 0.785, 0.062],
            [0.246, 0.578, 0.25],
        ],
    )


def na2co3_monoclinic():
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "C2/m",
        Lattice.monoclinic(8.906, 5.238, 6.045, 101.2),
        ["Na", "Na", "C", "O", "O"],
        [
            [0.0, 0.0, 0.0],
            [0.0, 0.5, 0.0],
            [0.165, 0.0, 0.745],
            [0.015, 0.0, 0.690],
            [0.240, 0.215, 0.770],
        ],
    )


def zro2_monoclinic():
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "P2_1/c",
        Lattice.monoclinic(5.150, 5.212, 5.317, 99.23),
        ["Zr", "O", "O"],
        [[0.275, 0.040, 0.208], [0.070, 0.332, 0.345], [0.449, 0.757, 0.479]],
    )


def zro2_tetragonal():
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "P4_2/nmc",
        Lattice.tetragonal(3.596, 5.185),
        ["Zr", "O"],
        [[0.0, 0.0, 0.0], [0.0, 0.5, 0.206]],
    )


def s8_orthorhombic():
    from pymatgen.core import Lattice, Structure

    return Structure.from_spacegroup(
        "Fddd",
        Lattice.orthorhombic(10.465, 12.866, 24.486),
        ["S", "S", "S", "S"],
        [
            [0.8554, 0.9526, 0.9516],
            [0.7844, 0.0301, 0.0763],
            [0.7069, 0.9795, 0.0040],
            [0.7862, 0.9073, 0.1290],
        ],
    )


PHASES = [
    PhaseSpec("lifepo4_olivine", "LiFePO4-olivine", "LiFePO4", "battery cathode", "Olivine LiFePO4 cathode (Pnma) for LIB/ESS.", lifepo4_olivine),
    PhaseSpec("lto_spinel", "Li4Ti5O12-spinel", "Li4Ti5O12", "battery anode", "Zero-strain spinel Li4Ti5O12 (LTO) anode reference.", lto_spinel),
    PhaseSpec("lioh_tetragonal", "LiOH", "LiOH", "hydroxide impurity", "Residual lithium hydroxide impurity on Ni-rich layered cathodes.", lioh_tetragonal),
    PhaseSpec("li2o_antifluorite", "Li2O", "Li2O", "oxide impurity", "Antifluorite lithium oxide reference (SEI / calcination byproduct).", lambda: antifluorite(4.619, "Li", "O")),
    PhaseSpec("li2s_antifluorite", "Li2S", "Li2S", "battery sulfide", "Antifluorite lithium sulfide discharge product in Li-S batteries.", lambda: antifluorite(5.710, "Li", "S")),
    PhaseSpec("vn_rocksalt", "VN-rocksalt", "VN", "battery interlayer", "Cubic vanadium nitride (Fm-3m) catalytic host for Li-S interlayers.", lambda: rocksalt(4.139, "V", "N")),
    PhaseSpec("fes2_pyrite", "FeS2-pyrite", "FeS2", "battery sulfide", "Pyrite iron disulfide catalytic/cathode reference.", pyrite_fes2),
    PhaseSpec("na2cro4_orthorhombic", "Na2CrO4", "Na2CrO4", "sodium precursor / impurity", "Orthorhombic sodium chromate formed as oxidizing precursor/impurity prior to NaCrO2 reduction.", na2cro4_orthorhombic),
    PhaseSpec("na2co3_monoclinic", "Na2CO3", "Na2CO3", "carbonate impurity", "Monoclinic sodium carbonate precursor or air-exposure impurity on Na cathodes.", na2co3_monoclinic),
    PhaseSpec("zro2_monoclinic", "ZrO2-monoclinic", "ZrO2", "ceramic dopant / coating", "Monoclinic baddeleyite zirconia coating/dopant residual phase.", zro2_monoclinic),
    PhaseSpec("zro2_tetragonal", "ZrO2-tetragonal", "ZrO2", "ceramic dopant / coating", "Tetragonal zirconia coating/stabilizer phase.", zro2_tetragonal),
    PhaseSpec("s8_alpha", "Sulfur-alpha", "S", "battery cathode", "Orthorhombic alpha-S8 active material for Li-S batteries.", s8_orthorhombic),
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
    from pymatgen.analysis.diffraction.xrd import XRDCalculator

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
                "source_name": "battery-curated-generated",
                "peaks": peaks,
            }
        )

    phases.sort(key=lambda phase: phase["name"].lower())
    return {
        "metadata": {
            "name": "Battery & ceramic materials extended reference library",
            "wavelength_angstrom": 1.5406,
            "notes": (
                "Curated Cu Kalpha reference library for lithium/sodium cathodes, anodes, "
                "Li-S interlayers, ceramic dopants, and surface impurities."
            ),
            "phase_count": len(phases),
        },
        "phases": phases,
    }


def main() -> int:
    library = build_library()
    OUTPUT_PATH.write_text(json.dumps(library, indent=2), encoding="utf-8")
    print(f"Wrote {len(library['phases'])} battery phases to {OUTPUT_PATH}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
