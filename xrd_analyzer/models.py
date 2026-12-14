from __future__ import annotations

from dataclasses import asdict, dataclass, field
import math
from typing import Any


def two_theta_to_d_spacing(two_theta: float, wavelength: float) -> float:
    theta_radians = math.radians(two_theta / 2.0)
    sin_theta = math.sin(theta_radians)
    if sin_theta <= 0:
        return float("inf")
    return wavelength / (2.0 * sin_theta)


def _json_dict_factory(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    return {
        k: (sorted(v) if isinstance(v, frozenset) else v)
        for k, v in pairs
    }


@dataclass(slots=True)
class Peak:
    two_theta: float
    intensity: float
    relative_intensity: float
    d_spacing: float
    source: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self, dict_factory=_json_dict_factory)


@dataclass(slots=True)
class Measurement:
    kind: str
    wavelength: float
    raw_points: list[tuple[float, float]] = field(default_factory=list)
    peaks: list[Peak] = field(default_factory=list)
    metadata: dict[str, Any] = field(default_factory=dict)


@dataclass(slots=True)
class ReferencePeak:
    two_theta: float
    relative_intensity: float
    hkl: str | None = None
    meaning: str | None = None
    d_spacing: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self, dict_factory=_json_dict_factory)


@dataclass(slots=True)
class Phase:
    phase_id: str
    name: str
    formula: str | None = None
    category: str | None = None
    notes: str | None = None
    peaks: list[ReferencePeak] = field(default_factory=list)
    elements: frozenset[str] = field(default_factory=frozenset)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self, dict_factory=_json_dict_factory)


@dataclass(slots=True)
class PeakAlignment:
    observed_two_theta: float
    observed_relative_intensity: float
    observed_d_spacing: float
    reference_two_theta: float
    reference_relative_intensity: float
    reference_d_spacing: float
    delta_two_theta: float
    hkl: str | None
    meaning: str | None
    phase_id: str
    phase_name: str
    confidence: float

    def to_dict(self) -> dict[str, Any]:
        return asdict(self, dict_factory=_json_dict_factory)


@dataclass(slots=True)
class PhaseMatch:
    phase: Phase
    score: float
    coverage: float
    observed_support: float
    matched_peaks: list[PeakAlignment] = field(default_factory=list)
    unmatched_reference_peaks: list[ReferencePeak] = field(default_factory=list)
    # ---- Reference-first completeness (evaluated inside the measured 2theta range only) ----
    in_range_ref_count: int = 0
    major_ref_total: int = 0
    major_ref_matched: int = 0
    strongest_ref_matched: bool = True
    missing_major_peaks: list[ReferencePeak] = field(default_factory=list)
    # Impurity search only: reference peaks hidden under an already-assigned primary peak.
    overlapped_primary_peaks: list[ReferencePeak] = field(default_factory=list)
    role: str = "primary"  # "primary" | "impurity"
    # SNR-aware completeness: in-range reference peaks whose expected intensity in this pattern falls
    # below the local noise floor. They are not judged (excluded from coverage / major-peak counts).
    noise_buried_count: int = 0

    def to_dict(self) -> dict[str, Any]:
        return asdict(self, dict_factory=_json_dict_factory)


@dataclass(slots=True)
class PeakInterpretation:
    observed_peak: Peak
    candidate_matches: list[PeakAlignment] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self, dict_factory=_json_dict_factory)


@dataclass(slots=True)
class AnalysisReport:
    input_path: str
    measurement_kind: str
    wavelength: float
    detected_peaks: list[Peak]
    phase_matches: list[PhaseMatch]
    peak_interpretations: list[PeakInterpretation]
    raw_profile_points: list[tuple[float, float]] = field(default_factory=list)
    matching_peaks: list[Peak] = field(default_factory=list)
    impurity_phase_matches: list[PhaseMatch] = field(default_factory=list)
    unexplained_peaks: list[Peak] = field(default_factory=list)
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self, dict_factory=_json_dict_factory)
