from __future__ import annotations

import json
from pathlib import Path
import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[1]
EXAMPLES_DIR = PROJECT_ROOT / "examples"
DATA_DIR = PROJECT_ROOT / "data"


def _load_phase_peaks(filename: str, phase_id: str) -> list[tuple[float, float]]:
    payload = json.loads((DATA_DIR / filename).read_text(encoding="utf-8"))
    for phase in payload.get("phases", []):
        if phase.get("phase_id") == phase_id:
            return [(float(p["two_theta"]), float(p["relative_intensity"])) for p in phase.get("peaks", [])]
    raise KeyError(f"Phase {phase_id} not found in {filename}")


def _pseudo_voigt(x: np.ndarray, center: float, amplitude: float, fwhm: float, eta: float = 0.35) -> np.ndarray:
    sigma = fwhm / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    gamma = fwhm / 2.0
    gaussian = np.exp(-0.5 * ((x - center) / sigma) ** 2)
    lorentzian = 1.0 / (1.0 + ((x - center) / gamma) ** 2)
    return amplitude * ((1.0 - eta) * gaussian + eta * lorentzian)


def _synthesize_pattern(
    two_theta: np.ndarray,
    peaks: list[tuple[float, float, float]],
    bg_base: float,
    bg_slope: float,
    bg_amorphous: tuple[float, float, float] | None,
    seed: int,
    noise_level: float = 12.0,
) -> np.ndarray:
    rng = np.random.default_rng(seed)
    y = bg_base + bg_slope * np.exp(-(two_theta - 10.0) / 18.0)
    if bg_amorphous is not None:
        c0, amp0, w0 = bg_amorphous
        y = y + amp0 * np.exp(-0.5 * ((two_theta - c0) / w0) ** 2)
    for center, amp, fwhm in peaks:
        y = y + _pseudo_voigt(two_theta, center, amp, fwhm)
    y = y + rng.normal(0.0, noise_level, size=two_theta.shape)
    return np.clip(y, 10.0, None)


def _write_profile(path: Path, two_theta: np.ndarray, intensity: np.ndarray, header: str) -> None:
    lines = [f"# {header}"]
    for x_val, y_val in zip(two_theta, intensity):
        lines.append(f"{x_val:.2f}\t{y_val:.1f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    two_theta = np.round(np.arange(10.0, 80.001, 0.02), 2)

    ncm_ref = _load_phase_peaks("reference_library.curated_extended.json", "ncm622_layered")
    pristine_peaks = []
    for pos, rel_i in ncm_ref:
        if 10.0 <= pos <= 79.5:
            amp = rel_i * 45.0
            if abs(pos - 18.7) < 0.4:
                amp *= 1.38
            elif abs(pos - 44.4) < 0.4:
                amp *= 0.96
            pristine_peaks.append((pos, amp, 0.24 + 0.0012 * pos))

    y_pristine = _synthesize_pattern(
        two_theta,
        pristine_peaks,
        bg_base=110.0,
        bg_slope=180.0,
        bg_amorphous=None,
        seed=42,
    )
    _write_profile(
        EXAMPLES_DIR / "demo_ncm622_pristine.txt",
        two_theta,
        y_pristine,
        "Synthetic demo O3-NCM622 pristine cathode (Cu Kalpha 1.5406 A)",
    )

    cycled_peaks = []
    for pos, rel_i in ncm_ref:
        if 10.0 <= pos <= 79.5:
            shift = -0.14 if pos < 25.0 else (-0.07 if pos < 50.0 else -0.05)
            amp = rel_i * 40.0
            if abs(pos - 18.7) < 0.4:
                amp *= 1.08
            elif abs(pos - 44.4) < 0.4:
                amp *= 1.00
            cycled_peaks.append((pos + shift, amp, 0.34 + 0.0016 * pos))
    # Minor NiO rocksalt & Li2CO3 surface impurity peaks
    cycled_peaks.extend([(31.78, 520.0, 0.30), (43.30, 680.0, 0.32)])
    y_cycled = _synthesize_pattern(
        two_theta,
        cycled_peaks,
        bg_base=140.0,
        bg_slope=230.0,
        bg_amorphous=(22.0, 95.0, 4.5),
        seed=84,
    )
    _write_profile(
        EXAMPLES_DIR / "demo_ncm622_cycled.txt",
        two_theta,
        y_cycled,
        "Synthetic demo NCM622 cycled cathode with lattice shift and minor NiO/Li2CO3",
    )

    nco_ref = _load_phase_peaks("reference_library.na_cro2.json", "na_cro2_o3")
    nco_peaks = [
        (pos, rel_i * 42.0, 0.26 + 0.0014 * pos)
        for pos, rel_i in nco_ref
        if 10.0 <= pos <= 79.5
    ]
    y_nco = _synthesize_pattern(
        two_theta,
        nco_peaks,
        bg_base=130.0,
        bg_slope=160.0,
        bg_amorphous=(23.5, 220.0, 4.8),  # subtle rGO carbon hump around ~24 deg
        seed=126,
    )
    _write_profile(
        EXAMPLES_DIR / "demo_nacro2_rgo.txt",
        two_theta,
        y_nco,
        "Synthetic demo O3-NaCrO2-rGO composite cathode (Cu Kalpha 1.5406 A)",
    )

    print("Generated 3 demo XRD profiles in examples/.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
