"""Generate ``data/reference_library.nextgen_battery_curated.json`` (28 next-gen battery / SSE / SIB / catalyst cards).

Peak positions are exact Cu Kalpha1 (1.5406 A) Bragg angles computed from each phase's stated lattice
via the reciprocal metric tensor (valid for every crystal system, including triclinic). Relative
intensities are representative literature-style values (no structure-factor calculation) normalised so the
strongest reflection is exactly 100.0.

Usage:  python scripts/generate_nextgen_battery_curated_library.py
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT))

from xrd_analyzer.reference_db import extract_elements  # noqa: E402

CU_KALPHA1 = 1.5406
OUTPUT_PATH = PROJECT_ROOT / "data" / "reference_library.nextgen_battery_curated.json"
SOURCE_NAME = "nextgen-battery-curated"
MERGE_WINDOW = 0.10  # deg 2theta; coincident reflections are listed once


# ----------------------------------------------------------------------------- crystallography
def lattice(system: str, space_group: str, a: float, b: float | None = None, c: float | None = None,
            alpha: float = 90.0, beta: float = 90.0, gamma: float = 90.0) -> dict:
    if system == "cubic":
        b = c = a
    elif system in ("hexagonal", "trigonal"):
        b = a
        gamma = 120.0
    elif system == "tetragonal":
        b = a
    return {"system": system, "space_group": space_group, "a": a, "b": b, "c": c,
            "alpha": alpha, "beta": beta, "gamma": gamma}


def d_spacing(hkl: tuple[int, int, int], lat: dict) -> float:
    al, be, ga = (math.radians(lat[k]) for k in ("alpha", "beta", "gamma"))
    a, b, c = lat["a"], lat["b"], lat["c"]
    g = np.array([
        [a * a, a * b * math.cos(ga), a * c * math.cos(be)],
        [a * b * math.cos(ga), b * b, b * c * math.cos(al)],
        [a * c * math.cos(be), b * c * math.cos(al), c * c],
    ])
    h = np.array(hkl, dtype=float)
    inv_d2 = float(h @ np.linalg.inv(g) @ h)
    return 1.0 / math.sqrt(inv_d2)


def two_theta(d: float, wavelength: float = CU_KALPHA1) -> float:
    return 2.0 * math.degrees(math.asin(wavelength / (2.0 * d)))


def lattice_text(lat: dict) -> str:
    parts = [f"a={lat['a']:.3f}"]
    if lat["system"] in ("orthorhombic", "monoclinic", "triclinic"):
        parts.append(f"b={lat['b']:.3f}")
    if lat["system"] != "cubic":
        parts.append(f"c={lat['c']:.3f}")
    parts_txt = ", ".join(parts) + " A"
    if lat["system"] == "monoclinic":
        parts_txt += f", beta={lat['beta']:.2f} deg"
    elif lat["system"] == "triclinic":
        parts_txt += f", alpha={lat['alpha']:.2f}, beta={lat['beta']:.2f}, gamma={lat['gamma']:.2f} deg"
    return f"{lat['system']} {lat['space_group']} ({parts_txt})"


def H(text: str) -> tuple[int, int, int]:
    """Parse compact hkl like '113', '11-1', '1 0 10', '20-2' into an integer triple."""
    text = text.strip()
    if " " in text:
        vals = tuple(int(t) for t in text.split())
    else:
        vals, i = [], 0
        while i < len(text):
            if text[i] == "-":
                vals.append(-int(text[i + 1]))
                i += 2
            else:
                vals.append(int(text[i]))
                i += 1
        vals = tuple(vals)
    if len(vals) != 3:
        raise ValueError(f"bad hkl {text!r}")
    return vals  # type: ignore[return-value]


# ----------------------------------------------------------------------------- phase specs
# Each spec: id, name, formula, category, expected elements, lattice, [(hkl, rel_I)], extra note.
R3M_NCM90 = [("003", 100), ("101", 45), ("006", 8), ("012", 18), ("104", 78), ("015", 22), ("009", 5),
             ("107", 7), ("018", 20), ("110", 20), ("113", 13), ("1 0 10", 6), ("021", 6), ("202", 5),
             ("116", 9)]
NASICON_LI = [("012", 65), ("104", 100), ("110", 35), ("113", 90), ("202", 10), ("024", 60), ("116", 55),
              ("211", 15), ("214", 25), ("300", 30), ("208", 15), ("226", 20)]
ARGYRODITE = [("111", 25), ("200", 15), ("220", 85), ("311", 100), ("222", 50), ("400", 20), ("331", 25),
              ("420", 15), ("422", 30), ("511", 45), ("440", 50), ("531", 20)]
LMFP_PNMA = [("200", 38), ("101", 62), ("210", 22), ("011", 16), ("111", 72), ("211", 100), ("020", 45),
             ("301", 70), ("311", 88), ("121", 35), ("410", 18), ("221", 20), ("401", 25), ("112", 12),
             ("212", 10), ("102", 8), ("312", 12), ("222", 18)]

SPECS: list[dict] = [
    # ------------------------------------------------------------------ SIB
    dict(id="sib_p2_nnm", name="P2-Na2/3Ni1/3Mn2/3O2", formula="Na0.67Ni0.33Mn0.67O2",
         category="battery cathode", elements={"Na", "Ni", "Mn", "O"},
         lat=lattice("hexagonal", "P6_3/mmc", 2.885, c=11.150),
         peaks=[("002", 100), ("004", 16), ("100", 12), ("101", 6), ("102", 38), ("103", 24), ("104", 15),
                ("105", 5), ("106", 11), ("110", 13), ("112", 12)],
         note="P2 sodium layered oxide. Weak (<15 %) Na+/vacancy and Ni/Mn honeycomb superlattice reflections "
              "near 20.5, 22.3 and 25.8 deg 2theta (sqrt3 x sqrt3 in-plane supercell) are NOT listed here because "
              "they are not indexable on the P6_3/mmc subcell; treat them as ordering markers."),
    dict(id="sib_o3_nfm111", name="O3-NaNi1/3Fe1/3Mn1/3O2 (NFM111)", formula="NaNi0.33Fe0.33Mn0.33O2",
         category="battery cathode", elements={"Na", "Ni", "Fe", "Mn", "O"},
         lat=lattice("trigonal", "R-3m", 2.974, c=16.020),
         peaks=[("003", 100), ("006", 9), ("101", 22), ("012", 38), ("104", 70), ("015", 14), ("107", 12),
                ("018", 16), ("110", 14), ("113", 9)],
         note="O3 alpha-NaFeO2-type layered oxide (hexagonal setting, obverse -h+k+l=3n). Near-isostructural "
              "with O3-NaCrO2; use element filters (Ni/Fe/Mn vs Cr) to separate them."),
    dict(id="sib_p2_nfm", name="P2-Na2/3Fe1/2Mn1/2O2", formula="Na0.67Fe0.5Mn0.5O2",
         category="battery cathode", elements={"Na", "Fe", "Mn", "O"},
         lat=lattice("hexagonal", "P6_3/mmc", 2.916, c=11.220),
         peaks=[("002", 100), ("004", 15), ("100", 10), ("101", 5), ("102", 42), ("103", 22), ("104", 16),
                ("106", 12), ("110", 14), ("112", 12)],
         note="P2 Fe/Mn sodium layered oxide (earth-abundant SIB cathode)."),
    dict(id="sib_nvp_nasicon", name="Na3V2(PO4)3 (NVP)", formula="Na3V2(PO4)3",
         category="battery cathode", elements={"Na", "V", "P", "O"},
         lat=lattice("trigonal", "R-3c", 8.729, c=21.805),
         peaks=[("012", 80), ("104", 72), ("110", 32), ("113", 100), ("202", 12), ("024", 40), ("211", 10),
                ("116", 88), ("214", 18), ("300", 55), ("208", 12), ("226", 22), ("134", 20)],
         note="NASICON NVP. The (314) reflection requested in the spec violates the R-3c obverse condition "
              "(-h+k+l=3n); it is listed as the allowed, d-equivalent (134) reflection."),
    dict(id="sib_nvpf", name="Na3V2(PO4)2F3 (NVPF)", formula="Na3V2(PO4)2F3",
         category="battery cathode", elements={"Na", "V", "P", "O", "F"},
         lat=lattice("tetragonal", "P4_2/mnm", 9.028, c=10.747),
         peaks=[("002", 80), ("200", 15), ("112", 20), ("211", 12), ("202", 25), ("220", 100), ("212", 70),
                ("222", 75), ("312", 15), ("322", 25), ("400", 12), ("004", 10)],
         note="Fluorophosphate NVPF (pseudo-tetragonal P4_2/mnm description; strong 27.6/27.9 and 32.6 deg lines)."),
    dict(id="sib_nfpp", name="Na4Fe3(PO4)2(P2O7) (NFPP)", formula="Na4Fe3(PO4)2(P2O7)",
         category="battery cathode", elements={"Na", "Fe", "P", "O"},
         lat=lattice("orthorhombic", "Pn2_1a", 18.080, b=6.530, c=10.650),
         peaks=[("200", 25), ("201", 20), ("102", 18), ("011", 40), ("210", 30), ("211", 35), ("112", 22),
                ("311", 45), ("020", 50), ("412", 100), ("022", 28), ("610", 38), ("420", 30)],
         note="Mixed polyanion NFPP. The requested (012) reflection is forbidden by the n-glide (0kl: k+l=2n) "
              "and was replaced by (112)."),
    dict(id="sib_na2fep2o7", name="Na2FeP2O7", formula="Na2FeP2O7",
         category="battery cathode", elements={"Na", "Fe", "P", "O"},
         lat=lattice("triclinic", "P-1", 6.425, b=9.389, c=11.018, alpha=64.35, beta=86.10, gamma=73.06),
         # Triclinic: reflections auto-indexed as the nearest computed (hkl) to each literature 2theta target.
         targets=[(13.0, 45), (16.0, 30), (20.4, 35), (25.9, 50), (29.8, 70), (30.8, 55), (32.1, 100),
                  (34.4, 40), (37.9, 25), (42.3, 22)],
         note="Pyrophosphate Na2FeP2O7; each listed hkl is the computed triclinic reflection nearest the "
              "literature 2theta (exact 1/d^2 from the full reciprocal metric tensor). The stated cell has no "
              "reflection at the ~13.0 deg literature line (nearest: (100) 14.43 deg) and indexes ~25.9 deg "
              "as (023) 26.41 deg; positions are kept exact to the stated lattice."),
    dict(id="sib_pw_fe", name="Prussian White Na2Fe[Fe(CN)6]", formula="Na2Fe2C6N6",
         category="battery cathode", elements={"Na", "Fe", "C", "N"},
         lat=lattice("monoclinic", "P2_1/n", 10.580, b=7.510, c=7.340, beta=92.10),
         peaks=[("011", 100), ("110", 15), ("200", 85), ("211", 20), ("020", 45), ("002", 40), ("220", 35),
                ("202", 30), ("400", 35), ("022", 30), ("420", 25)],
         note="Sodium-rich monoclinic Prussian White (PBA) cathode; rhombohedral/cubic dehydrated forms differ."),
    dict(id="sib_na044mno2", name="Na0.44MnO2 (tunnel)", formula="Na0.44MnO2",
         category="battery cathode", elements={"Na", "Mn", "O"},
         lat=lattice("orthorhombic", "Pbam", 9.095, b=26.310, c=2.825),
         peaks=[("110", 20), ("120", 12), ("130", 25), ("200", 40), ("140", 55), ("240", 30), ("320", 35),
                ("350", 100), ("060", 22), ("211", 45), ("180", 30), ("360", 40), ("450", 35), ("002", 15)],
         note="S-shaped tunnel Na0.44MnO2 (Na4Mn9O18 type); characteristic low-angle (110)/(120)/(130) lines."),
    # ------------------------------------------------------------------ SSE
    dict(id="sse_llzo_cubic", name="Cubic LLZO (Ga/Al/Ta-doped)", formula="Li6.4Ga0.2La3Zr2O12",
         category="solid electrolyte", elements={"Li", "Ga", "La", "Zr", "O"},
         lat=lattice("cubic", "Ia-3d", 12.972),
         peaks=[("211", 55), ("220", 20), ("321", 30), ("400", 45), ("420", 100), ("332", 30), ("422", 40),
                ("431", 35), ("521", 65), ("532", 25), ("611", 28), ("631", 30), ("640", 30), ("642", 30)],
         note="Garnet LLZO stabilised in the cubic Li-conducting polymorph; tetragonal I4_1/acd LLZO splits "
              "these lines (e.g. 16.7, 30.8 deg) and must not be merged with this card."),
    dict(id="sse_lpscl_argyrodite", name="Li6PS5Cl (Argyrodite)", formula="Li6PS5Cl",
         category="solid electrolyte", elements={"Li", "P", "S", "Cl"},
         lat=lattice("cubic", "F-43m", 9.859), peaks=ARGYRODITE,
         note="Sulfide argyrodite solid electrolyte."),
    dict(id="sse_lpsbr_argyrodite", name="Li6PS5Br (Argyrodite)", formula="Li6PS5Br",
         category="solid electrolyte", elements={"Li", "P", "S", "Br"},
         lat=lattice("cubic", "F-43m", 9.985), peaks=ARGYRODITE,
         note="Bromide argyrodite; larger cell than Li6PS5Cl shifts every line to lower 2theta."),
    dict(id="sse_latp_nasicon", name="LATP (NASICON)", formula="Li1.3Al0.3Ti1.7(PO4)3",
         category="solid electrolyte", elements={"Li", "Al", "Ti", "P", "O"},
         lat=lattice("trigonal", "R-3c", 8.502, c=20.840), peaks=NASICON_LI,
         note="Oxide NASICON Li-ion conductor."),
    dict(id="sse_lagp_nasicon", name="LAGP (NASICON)", formula="Li1.5Al0.5Ge1.5(PO4)3",
         category="solid electrolyte", elements={"Li", "Al", "Ge", "P", "O"},
         lat=lattice("trigonal", "R-3c", 8.268, c=20.625), peaks=NASICON_LI,
         note="Ge-NASICON Li-ion conductor (smaller cell than LATP)."),
    dict(id="sse_lgps", name="LGPS (Li10GeP2S12)", formula="Li10GeP2S12",
         category="solid electrolyte", elements={"Li", "Ge", "P", "S"},
         lat=lattice("tetragonal", "P4_2/nmc", 8.718, c=12.634),
         peaks=[("101", 35), ("002", 20), ("110", 22), ("112", 30), ("200", 25), ("202", 20), ("211", 40),
                ("212", 85), ("220", 100), ("204", 25), ("302", 40), ("312", 30), ("224", 20), ("400", 15)],
         note="Superionic LGPS-type thiophosphate."),
    dict(id="sse_beta_li3ps4", name="beta-Li3PS4", formula="Li3PS4",
         category="solid electrolyte", elements={"Li", "P", "S"},
         lat=lattice("orthorhombic", "Pnma", 12.820, b=8.220, c=6.120),
         peaks=[("101", 20), ("011", 30), ("210", 55), ("201", 35), ("211", 45), ("020", 25), ("400", 20),
                ("121", 40), ("311", 100), ("401", 30), ("002", 20), ("221", 35), ("420", 25), ("322", 20)],
         note="Metastable beta-Li3PS4 (nanoporous / glass-ceramic route)."),
    dict(id="sse_li3incl6", name="Li3InCl6 (Halide SSE)", formula="Li3InCl6",
         category="solid electrolyte", elements={"Li", "In", "Cl"},
         lat=lattice("monoclinic", "C2/m", 6.395, b=11.045, c=6.385, beta=109.75),
         peaks=[("001", 45), ("020", 15), ("110", 18), ("11-1", 14), ("021", 10), ("130", 22), ("13-1", 30),
                ("20-1", 28), ("131", 35), ("20-2", 100), ("13-2", 30), ("33-1", 40), ("060", 35)],
         note="Li3MCl6-type halide solid electrolyte (ccp Cl sublattice, Li3YCl6/Li3ScCl6 family)."),
    dict(id="sse_nzsp_nasicon", name="NZSP (Na3Zr2Si2PO12)", formula="Na3Zr2Si2PO12",
         category="solid electrolyte", elements={"Na", "Zr", "Si", "P", "O"},
         lat=lattice("monoclinic", "C2/c", 15.645, b=9.049, c=9.215, beta=123.72),
         peaks=[("110", 35), ("11-1", 40), ("200", 30), ("020", 25), ("111", 20), ("20-2", 55), ("220", 45),
                ("31-1", 100), ("022", 30), ("31-2", 65), ("221", 30), ("40-2", 40), ("311", 25), ("42-1", 20)],
         note="Monoclinic NASICON Na-ion conductor (rhombohedral R-3c above ~150 C)."),
    # ------------------------------------------------------------------ Li-ion / precursor / catalyst / binder
    dict(id="ncm90_layered", name="NCM90 / NCMA-layered", formula="LiNi0.9Co0.05Mn0.05O2",
         category="battery cathode", elements={"Li", "Ni", "Co", "Mn", "O"},
         lat=lattice("trigonal", "R-3m", 2.872, c=14.198), peaks=R3M_NCM90,
         note="Ultra-high-Ni layered cathode (NCM90 / NCMA); I(003)/I(104) ~1.3 for well-ordered material."),
    dict(id="lnmo_disordered_fd3m", name="LNMO-disordered (Fd-3m)", formula="LiNi0.5Mn1.5O4",
         category="battery cathode", elements={"Li", "Ni", "Mn", "O"},
         lat=lattice("cubic", "Fd-3m", 8.172),
         peaks=[("111", 100), ("311", 45), ("222", 8), ("400", 45), ("331", 12), ("511", 15), ("440", 22),
                ("531", 8), ("533", 5), ("622", 5)],
         note="High-voltage disordered spinel LNMO; ordered P4_332 adds weak (110)/(210)/(211) superlattice lines."),
    dict(id="lmfp64_olivine", name="LMFP-64 (LiMn0.6Fe0.4PO4)", formula="LiMn0.6Fe0.4PO4",
         category="battery cathode", elements={"Li", "Mn", "Fe", "P", "O"},
         lat=lattice("orthorhombic", "Pnma", 10.402, b=6.062, c=4.723), peaks=LMFP_PNMA,
         note="Olivine LMFP; lattice from Vegard 60:40 interpolation between LiMnPO4 (a=10.446, b=6.103, "
              "c=4.744 A) and LiFePO4 (a=10.332, b=6.010, c=4.692 A)."),
    dict(id="drx_lmto_rocksalt", name="DRX Li1.2Mn0.4Ti0.4O2", formula="Li1.2Mn0.4Ti0.4O2",
         category="battery cathode", elements={"Li", "Mn", "Ti", "O"},
         lat=lattice("cubic", "Fm-3m", 4.150),
         peaks=[("111", 15), ("200", 100), ("220", 55), ("311", 8), ("222", 14)],
         note="Cation-disordered rock-salt (DRX) cathode."),
    dict(id="precursor_ncm_oh2", name="NCM(OH)2 Precursor", formula="Ni0.8Co0.1Mn0.1(OH)2",
         category="battery precursor", elements={"Ni", "Co", "Mn", "O", "H"},
         lat=lattice("trigonal", "P-3m1", 3.128, c=4.615),
         peaks=[("001", 100), ("100", 15), ("101", 65), ("102", 30), ("110", 18), ("111", 20), ("103", 10),
                ("201", 8)],
         note="beta-Ni(OH)2-type co-precipitated hydroxide precursor (brucite structure)."),
    dict(id="lioh_monohydrate", name="LiOH·H2O", formula="LiOH·H2O",
         category="hydroxide impurity", elements={"Li", "O", "H"},
         lat=lattice("monoclinic", "C2/m", 7.415, b=8.305, c=3.195, beta=110.1),
         peaks=[("001", 60), ("200", 30), ("110", 45), ("20-1", 100), ("111", 40), ("220", 20), ("31-1", 35),
                ("021", 30), ("22-1", 25), ("130", 18), ("310", 22), ("40-1", 12)],
         note="Hydrated residual-lithium surface impurity; distinct from anhydrous tetragonal LiOH (P4/nmm)."),
    dict(id="anode_tno_tinb2o7", name="TiNb2O7 (TNO)", formula="TiNb2O7",
         category="battery anode", elements={"Ti", "Nb", "O"},
         lat=lattice("monoclinic", "C2/m", 20.351, b=3.801, c=11.882, beta=120.19),
         peaks=[("110", 100), ("003", 50), ("60-1", 45), ("310", 40), ("111", 20), ("204", 25), ("311", 30),
                ("51-2", 20), ("020", 35), ("40-1", 15), ("11-3", 15)],
         note="Wadsley-Roth shear-structure anode. The requested (011) violates C-centering (h+k=2n) and was "
              "replaced by (111)."),
    dict(id="catalyst_nife_ldh", name="NiFe-LDH", formula="Ni0.75Fe0.25(OH)2(CO3)0.125",
         category="oxyhydroxide", elements={"Ni", "Fe", "O", "H", "C"},
         lat=lattice("trigonal", "R-3m", 3.105, c=23.25),
         peaks=[("003", 100), ("006", 45), ("012", 20), ("015", 12), ("018", 10), ("110", 15), ("113", 12)],
         note="Carbonate-intercalated NiFe layered double hydroxide (OER catalyst; 3R polytype, d003 ~7.75 A)."),
    dict(id="catalyst_1t_mos2", name="1T-MoS2 (expanded)", formula="MoS2",
         category="transition metal sulfide", elements={"Mo", "S"},
         lat=lattice("hexagonal", "P-3m1 (expanded 2-layer cell)", 3.160, c=18.80),
         peaks=[("002", 100), ("004", 35), ("100", 25), ("102", 15), ("103", 12), ("110", 15), ("112", 8)],
         note="Interlayer-expanded metallic 1T-MoS2: stacked c/2 = 9.4 A basal spacing gives (002) ~9.4 deg and "
              "(004) ~18.9 deg, clearly shifted from 2H-MoS2 (002) at 14.4 deg."),
    dict(id="binder_ptfe", name="PTFE (Binder)", formula="CF2",
         category="polymer binder", elements={"C", "F"},
         lat=lattice("hexagonal", "P3_1 (15/7 helix, phase IV packing)", 5.660, c=19.50),
         peaks=[("100", 100), ("110", 8), ("200", 6), ("107", 5), ("108", 5), ("210", 5)],
         note="PTFE dry-electrode / cathode binder (semicrystalline; dominant (100) chain-packing line ~18.1 deg, "
              "weak broad higher-order lines)."),
]


def _meaning(name: str, rel: float) -> str:
    if rel >= 99.99:
        return f"Primary identification peak for {name}."
    if rel >= 40.0:
        return f"Strong supporting reflection for {name}."
    return f"Supporting reflection for {name}."


def _auto_index(lat: dict, targets: list[tuple[float, float]], hmax: int = 6) -> list[tuple[tuple[int, int, int], float]]:
    candidates: dict[float, tuple[int, int, int]] = {}
    for h in range(-hmax, hmax + 1):
        for k in range(-hmax, hmax + 1):
            for l in range(-hmax, hmax + 1):
                if (h, k, l) == (0, 0, 0):
                    continue
                first = next(v for v in (h, k, l) if v != 0)
                if first < 0:  # Friedel mate (-h-k-l) has the same d
                    continue
                d = d_spacing((h, k, l), lat)
                if CU_KALPHA1 / (2.0 * d) >= 1.0:  # beyond the Cu Kalpha limiting sphere
                    continue
                tt = round(two_theta(d), 4)
                if tt not in candidates:
                    candidates[tt] = (h, k, l)
    chosen: list[tuple[tuple[int, int, int], float]] = []
    used: set[tuple[int, int, int]] = set()
    for target, rel in targets:
        best = min((tt for tt, hkl in candidates.items() if hkl not in used), key=lambda tt: abs(tt - target))
        if abs(best - target) > 1.5:
            raise ValueError(f"no reflection near {target} deg (closest {best})")
        print(f"    auto-index target {target:6.2f} -> {candidates[best]} at {best:.4f} (delta {best - target:+.3f})")
        used.add(candidates[best])
        chosen.append((candidates[best], rel))
    return chosen


def build_phase(spec: dict) -> dict:
    lat = spec["lat"]
    parsed = extract_elements(spec["formula"])
    if parsed != spec["elements"]:
        raise ValueError(f"{spec['id']}: extract_elements({spec['formula']!r}) = {parsed} != {spec['elements']}")
    if "targets" in spec:
        rows = _auto_index(lat, spec["targets"])
    else:
        rows = [(H(t), rel) for t, rel in spec["peaks"]]
    # Merge reflections an instrument cannot resolve (< MERGE_WINDOW deg apart): keep the stronger
    # reflection's exact 2theta / hkl, sum the intensities and record the coincident hkl.
    exact = sorted(((two_theta(d_spacing(hkl, lat)), hkl, float(rel)) for hkl, rel in rows), key=lambda r: r[0])
    groups: list[list[tuple[float, tuple[int, int, int], float]]] = []
    for row in exact:
        if groups and row[0] - groups[-1][0][0] < MERGE_WINDOW:
            groups[-1].append(row)
        else:
            groups.append([row])
    merged = []
    for group in groups:
        lead = max(group, key=lambda r: r[2])
        others = [r[1] for r in group if r is not lead]
        merged.append((lead[1], sum(r[2] for r in group), others))
    top = max(rel for _, rel, _ in merged)
    peaks = []
    for hkl, rel, others in merged:
        d = d_spacing(hkl, lat)
        meaning = _meaning(spec["name"], 100.0 * rel / top)
        if others:
            meaning += " Unresolved overlap with " + ", ".join(
                "(" + " ".join(str(v) for v in o) + ")" for o in others) + "."
        peaks.append({
            "two_theta": round(two_theta(d), 4),
            "relative_intensity": round(100.0 * rel / top, 2),
            "hkl": " ".join(str(v) for v in hkl),
            "d_spacing": round(d, 5),
            "meaning": meaning,
        })
    peaks.sort(key=lambda p: p["two_theta"])
    if max(p["relative_intensity"] for p in peaks) != 100.0:
        raise ValueError(f"{spec['id']}: strongest peak is not 100.0")
    if len({p["hkl"] for p in peaks}) != len(peaks):
        raise ValueError(f"{spec['id']}: duplicate hkl")
    notes = (f"{spec['note']} Lattice: {lattice_text(lat)}. Peak positions are exact Cu Kalpha1 (1.5406 A) Bragg "
             f"angles computed from this lattice; relative intensities are representative literature-style values "
             f"(no structure-factor refinement).")
    return {
        "phase_id": spec["id"],
        "name": spec["name"],
        "formula": spec["formula"],
        "category": spec["category"],
        "notes": notes,
        "source_name": SOURCE_NAME,
        "lattice": {k: (round(v, 4) if isinstance(v, float) else v) for k, v in lat.items()},
        "peaks": peaks,
    }


def main() -> None:
    phases = [build_phase(spec) for spec in SPECS]
    ids = [p["phase_id"] for p in phases]
    if len(ids) != 28 or len(set(ids)) != 28:
        raise SystemExit(f"expected 28 unique phases, got {len(ids)} / {len(set(ids))}")
    library = {
        "metadata": {
            "name": "Next-Gen Curated Battery / SSE / SIB / Catalyst Library",
            "source_name": SOURCE_NAME,
            "wavelength_angstrom": CU_KALPHA1,
            "phase_count": len(phases),
            "notes": "Bragg-exact Cu Kalpha1 reference cards for sodium-ion cathodes, solid electrolytes, "
                     "next-gen Li-ion cathodes, precursors, anodes, electrocatalysts and binders.",
        },
        "phases": phases,
    }
    OUTPUT_PATH.write_text(json.dumps(library, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    for p in phases:
        top = max(p["peaks"], key=lambda q: q["relative_intensity"])
        print(f"{p['phase_id']:<24} n={len(p['peaks']):>2}  top=({top['hkl']}) {top['two_theta']:.3f}  "
              + " ".join(f"{q['two_theta']:.2f}" for q in p["peaks"]))
    print(f"wrote {OUTPUT_PATH.name}: {len(phases)} phases")


if __name__ == "__main__":
    main()
