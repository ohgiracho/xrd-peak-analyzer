from __future__ import annotations

from bisect import bisect_left
import math
from typing import Iterable

from .models import Peak, PeakAlignment, PeakInterpretation, Phase, PhaseMatch, ReferencePeak


def _reference_weight(peaks: list[ReferencePeak], min_reference_intensity: float) -> float:
    return sum(
        peak.relative_intensity for peak in peaks if peak.relative_intensity >= min_reference_intensity
    )


def _observed_weight(peaks: list[Peak], min_relative_intensity: float) -> float:
    return sum(
        peak.relative_intensity for peak in peaks if peak.relative_intensity >= min_relative_intensity
    )


def _best_observed_match(
    reference_peak: ReferencePeak,
    experimental_peaks: list[Peak],
    used_indexes: set[int],
    tolerance: float,
) -> tuple[int, Peak] | None:
    best_choice: tuple[int, Peak] | None = None
    best_delta = None

    for index, observed_peak in enumerate(experimental_peaks):
        if index in used_indexes:
            continue

        delta = abs(observed_peak.two_theta - reference_peak.two_theta)
        if delta > tolerance:
            continue

        if best_choice is None or best_delta is None or delta < best_delta:
            best_choice = (index, observed_peak)
            best_delta = delta

    return best_choice


def _intensity_cosine_similarity(alignments: list[PeakAlignment]) -> float:
    if not alignments:
        return 0.0
    num = sum(a.reference_relative_intensity * a.observed_relative_intensity for a in alignments)
    norm_ref = math.sqrt(sum(a.reference_relative_intensity ** 2 for a in alignments))
    norm_obs = math.sqrt(sum(a.observed_relative_intensity ** 2 for a in alignments))
    if norm_ref <= 0 or norm_obs <= 0:
        return 0.0
    return max(0.0, min(1.0, num / (norm_ref * norm_obs)))


def _evaluated_reference_peaks(
    phase: Phase,
    tolerance: float,
    min_reference_intensity: float,
    obs_range: tuple[float, float] | None,
) -> list[ReferencePeak]:
    """Reference peaks that can actually be judged: above the intensity floor and (when the scan
    range is known) inside ``obs_range ± tolerance``. Sorted strongest first."""
    peaks = [peak for peak in phase.peaks if peak.relative_intensity >= min_reference_intensity]
    if obs_range is not None:
        obs_min, obs_max = obs_range
        peaks = [peak for peak in peaks if obs_min - tolerance <= peak.two_theta <= obs_max + tolerance]
    return sorted(peaks, key=lambda peak: peak.relative_intensity, reverse=True)


NoiseCurve = tuple[list[float], list[float]]


def _noise_floor_at(two_theta: float, noise_threshold_curve: NoiseCurve) -> float:
    grid, floor = noise_threshold_curve
    if not grid:
        return 0.0
    if len(grid) == 1:
        return float(floor[0])
    # np.interp-equivalent (grid is ascending); constant extrapolation at the edges.
    if two_theta <= grid[0]:
        return float(floor[0])
    if two_theta >= grid[-1]:
        return float(floor[-1])
    index = bisect_left(grid, two_theta)
    x0, x1 = grid[index - 1], grid[index]
    y0, y1 = floor[index - 1], floor[index]
    if x1 <= x0:
        return float(y1)
    return float(y0 + (y1 - y0) * (two_theta - x0) / (x1 - x0))


def _noise_buried_indexes(
    evaluated: list[ReferencePeak],
    alignments_by_ref: dict[int, PeakAlignment],
    candidate_indexes: Iterable[int],
    noise_threshold_curve: NoiseCurve | None,
) -> set[int]:
    """Reference peaks (among ``candidate_indexes``) whose *expected* observed relative intensity
    is below the local noise floor (both in % of the pattern's strongest peak).

    Expected intensity scales the reference by the strongest matched reflection:
    ``I_exp = I_ref(rp) / I_ref(strongest matched) * I_obs(strongest matched)``.
    """
    if noise_threshold_curve is None or not alignments_by_ref:
        return set()
    grid, floor = noise_threshold_curve
    if not grid or len(grid) != len(floor):
        return set()
    anchor = max(alignments_by_ref.values(), key=lambda a: a.reference_relative_intensity)
    if anchor.reference_relative_intensity <= 0:
        return set()
    scale = anchor.observed_relative_intensity / anchor.reference_relative_intensity
    buried: set[int] = set()
    for index in candidate_indexes:
        ref_peak = evaluated[index]
        expected = ref_peak.relative_intensity * scale
        if expected < _noise_floor_at(ref_peak.two_theta, noise_threshold_curve):
            buried.add(index)
    return buried


def _completeness_stats(
    evaluated: list[ReferencePeak],
    covered_indexes: set[int],
    major_reference_intensity: float,
    buried_indexes: set[int] | None = None,
) -> tuple[int, int, list[ReferencePeak], bool]:
    """(major_total, major_matched, missing_major_peaks, strongest_matched) for in-range peaks.

    ``evaluated`` is sorted by intensity (descending), so index 0 is the strongest in-range peak and
    ``missing_major_peaks`` keeps that order. ``buried_indexes`` (noise-buried, never covered) are
    not judged at all.
    """
    buried = buried_indexes or set()
    major_indexes = [
        index for index, peak in enumerate(evaluated)
        if peak.relative_intensity >= major_reference_intensity and index not in buried
    ]
    missing = [evaluated[index] for index in major_indexes if index not in covered_indexes]
    strongest_matched = True if not evaluated else (0 in covered_indexes)
    return len(major_indexes), len(major_indexes) - len(missing), missing, strongest_matched


def _make_alignment(
    observed_peak: Peak,
    reference_peak: ReferencePeak,
    phase: Phase,
    delta: float,
    closeness: float,
) -> PeakAlignment:
    return PeakAlignment(
        observed_two_theta=observed_peak.two_theta,
        observed_relative_intensity=observed_peak.relative_intensity,
        observed_d_spacing=observed_peak.d_spacing,
        reference_two_theta=reference_peak.two_theta,
        reference_relative_intensity=reference_peak.relative_intensity,
        reference_d_spacing=reference_peak.d_spacing or 0.0,
        delta_two_theta=delta,
        hkl=reference_peak.hkl,
        meaning=reference_peak.meaning,
        phase_id=phase.phase_id,
        phase_name=phase.name,
        confidence=(reference_peak.relative_intensity / 100.0) * (0.6 + 0.4 * closeness),
    )


def match_phase(
    experimental_peaks: list[Peak],
    phase: Phase,
    tolerance: float,
    min_relative_intensity: float,
    min_reference_intensity: float = 5.0,
    obs_range: tuple[float, float] | None = None,
    major_reference_intensity: float = 20.0,
    noise_threshold_curve: NoiseCurve | None = None,
) -> PhaseMatch:
    used_indexes: set[int] = set()
    covered_ref_indexes: set[int] = set()
    alignments_by_ref: dict[int, PeakAlignment] = {}
    alignments: list[PeakAlignment] = []
    unmatched_pairs: list[tuple[int, ReferencePeak]] = []

    # Reference-first: only peaks the measurement could have recorded are judged.
    reference_peaks = _evaluated_reference_peaks(phase, tolerance, min_reference_intensity, obs_range)
    total_observed_weight = _observed_weight(experimental_peaks, min_relative_intensity)

    matched_reference_weight = 0.0
    matched_observed_weight = 0.0
    matched_closeness_total = 0.0

    for ref_index, reference_peak in enumerate(reference_peaks):
        best_match = _best_observed_match(
            reference_peak=reference_peak,
            experimental_peaks=experimental_peaks,
            used_indexes=used_indexes,
            tolerance=tolerance,
        )
        if best_match is None:
            unmatched_pairs.append((ref_index, reference_peak))
            continue

        observed_index, observed_peak = best_match
        used_indexes.add(observed_index)
        covered_ref_indexes.add(ref_index)
        delta = abs(observed_peak.two_theta - reference_peak.two_theta)
        closeness = max(0.0, 1.0 - (delta / tolerance)) if tolerance else 0.0

        matched_reference_weight += reference_peak.relative_intensity * (0.5 + 0.5 * closeness)
        matched_observed_weight += observed_peak.relative_intensity
        matched_closeness_total += closeness
        alignment = _make_alignment(observed_peak, reference_peak, phase, delta, closeness)
        alignments_by_ref[ref_index] = alignment
        alignments.append(alignment)

    buried_indexes = _noise_buried_indexes(
        reference_peaks,
        alignments_by_ref,
        (idx for idx, _ in unmatched_pairs),
        noise_threshold_curve,
    )
    unmatched_reference_peaks = [
        ref_peak for idx, ref_peak in unmatched_pairs if idx not in buried_indexes
    ]
    total_reference_weight = sum(
        peak.relative_intensity
        for idx, peak in enumerate(reference_peaks)
        if peak.relative_intensity >= min_reference_intensity and idx not in buried_indexes
    )

    matched_peak_count = len(alignments)
    reference_peak_count = max(0, len(reference_peaks) - len(buried_indexes))
    coverage = matched_reference_weight / total_reference_weight if total_reference_weight else 0.0
    observed_support = matched_observed_weight / total_observed_weight if total_observed_weight else 0.0
    mean_closeness = matched_closeness_total / matched_peak_count if matched_peak_count else 0.0
    intensity_corr = _intensity_cosine_similarity(alignments)

    major_total, major_matched, missing_major, strongest_matched = _completeness_stats(
        reference_peaks, covered_ref_indexes, major_reference_intensity, buried_indexes=buried_indexes
    )
    # The strongest in-range reference peak must be present (soft penalty here, hard gate in analysis).
    primary_peak_factor = 1.0 if strongest_matched else 0.74
    # Mild completeness multiplier: complete phases outrank partial dense-peak phases even in "relaxed".
    major_ratio = major_matched / major_total if major_total else 1.0
    completeness_factor = 0.55 + 0.45 * major_ratio

    # Harmonic balance between reference coverage and observed pattern support prevents
    # sparse 3-4 peak phases (e.g. Ag, Au, TiO2, H2) from outranking true multi-peak phases.
    f1_cov_sup = (
        (2.0 * coverage * observed_support) / (coverage + observed_support)
        if (coverage + observed_support) > 0.0
        else 0.0
    )
    count_factor = min(1.0, matched_peak_count / 3.0) if matched_peak_count else 0.0
    breadth_factor = min(1.0, matched_peak_count / max(1, min(reference_peak_count, 4)))

    base_score = (
        0.30 * coverage
        + 0.28 * observed_support
        + 0.16 * f1_cov_sup
        + 0.12 * mean_closeness
        + 0.14 * intensity_corr
    )
    intensity_alignment_factor = 0.72 + 0.28 * intensity_corr
    score = (
        base_score
        * primary_peak_factor
        * intensity_alignment_factor
        * (0.20 + 0.80 * count_factor)
        * (0.55 + 0.45 * breadth_factor)
        * completeness_factor
    )

    if matched_peak_count == 1 and coverage < 0.20:
        score *= 0.15
    elif matched_peak_count == 2 and coverage < 0.25:
        score *= 0.60

    alignments.sort(key=lambda alignment: alignment.observed_two_theta)
    unmatched_reference_peaks.sort(key=lambda peak: peak.relative_intensity, reverse=True)
    return PhaseMatch(
        phase=phase,
        score=score,
        coverage=coverage,
        observed_support=observed_support,
        matched_peaks=alignments,
        unmatched_reference_peaks=unmatched_reference_peaks,
        in_range_ref_count=reference_peak_count,
        major_ref_total=major_total,
        major_ref_matched=major_matched,
        strongest_ref_matched=strongest_matched,
        missing_major_peaks=missing_major,
        role="primary",
        noise_buried_count=len(buried_indexes),
    )


def _sort_matches(matches: list[PhaseMatch]) -> list[PhaseMatch]:
    return sorted(
        matches,
        key=lambda match: (match.score, len(match.matched_peaks), match.coverage),
        reverse=True,
    )


def rank_phases(
    experimental_peaks: list[Peak],
    phases: list[Phase],
    tolerance: float,
    min_relative_intensity: float,
    min_reference_intensity: float = 5.0,
    obs_range: tuple[float, float] | None = None,
    major_reference_intensity: float = 20.0,
    noise_threshold_curve: NoiseCurve | None = None,
) -> list[PhaseMatch]:
    phase_matches = [
        match_phase(
            experimental_peaks=experimental_peaks,
            phase=phase,
            tolerance=tolerance,
            min_relative_intensity=min_relative_intensity,
            min_reference_intensity=min_reference_intensity,
            obs_range=obs_range,
            major_reference_intensity=major_reference_intensity,
            noise_threshold_curve=noise_threshold_curve,
        )
        for phase in phases
    ]
    return _sort_matches(phase_matches)


# ----------------------------------------------------------------------------- Stage 2: impurities
def match_impurity_phase(
    residual_peaks: list[Peak],
    all_observed_peaks: list[Peak],
    primary_positions: list[float],
    phase: Phase,
    tolerance: float,
    min_relative_intensity: float,
    min_reference_intensity: float = 5.0,
    obs_range: tuple[float, float] | None = None,
    major_reference_intensity: float = 20.0,
    noise_threshold_curve: NoiseCurve | None = None,
) -> PhaseMatch:
    """Score ``phase`` as a minor phase against the residual (primary-subtracted) peaks only.

    ``residual_peaks`` are re-normalized to 100 % by the caller. A reference peak that finds no
    residual partner but sits within ``tolerance`` of an observed peak already explained by the
    primary phase is recorded in ``overlapped_primary_peaks``: it counts toward completeness
    (coverage at 0.75 weight, major/strongest-peak presence) but never toward ``matched_peaks``.
    """
    evaluated = _evaluated_reference_peaks(phase, tolerance, min_reference_intensity, obs_range)

    def _empty() -> PhaseMatch:
        major_total, _, missing, strongest = _completeness_stats(evaluated, set(), major_reference_intensity)
        return PhaseMatch(
            phase=phase, score=0.0, coverage=0.0, observed_support=0.0,
            unmatched_reference_peaks=list(evaluated), in_range_ref_count=len(evaluated),
            major_ref_total=major_total, major_ref_matched=0, strongest_ref_matched=strongest,
            missing_major_peaks=missing, role="impurity",
        )

    if not residual_peaks or not evaluated:
        return _empty()

    residual_keys = {round(peak.two_theta, 4) for peak in residual_peaks}
    # Observed positions already explained by the primary phase (not part of the residual pool).
    hidden_positions = [
        peak.two_theta for peak in all_observed_peaks if round(peak.two_theta, 4) not in residual_keys
    ]
    hidden_positions.extend(primary_positions)

    used_residual_indexes: set[int] = set()
    covered_ref_indexes: set[int] = set()
    alignments_by_ref: dict[int, PeakAlignment] = {}
    alignments: list[PeakAlignment] = []
    overlapped_primary_peaks: list[ReferencePeak] = []
    unmatched_pairs: list[tuple[int, ReferencePeak]] = []

    total_residual_weight = _observed_weight(residual_peaks, min_relative_intensity)
    matched_ref_weight = 0.0
    matched_obs_weight = 0.0
    matched_closeness_total = 0.0

    for ref_index, ref_peak in enumerate(evaluated):
        best_match = _best_observed_match(ref_peak, residual_peaks, used_residual_indexes, tolerance)
        if best_match is not None:
            residual_index, observed_peak = best_match
            used_residual_indexes.add(residual_index)
            covered_ref_indexes.add(ref_index)
            delta = abs(observed_peak.two_theta - ref_peak.two_theta)
            closeness = max(0.0, 1.0 - (delta / tolerance)) if tolerance else 0.0
            matched_ref_weight += ref_peak.relative_intensity * (0.5 + 0.5 * closeness)
            matched_obs_weight += observed_peak.relative_intensity
            matched_closeness_total += closeness
            alignment = _make_alignment(observed_peak, ref_peak, phase, delta, closeness)
            alignments_by_ref[ref_index] = alignment
            alignments.append(alignment)
        elif any(abs(pos - ref_peak.two_theta) <= tolerance for pos in hidden_positions):
            overlapped_primary_peaks.append(ref_peak)
            covered_ref_indexes.add(ref_index)
            matched_ref_weight += ref_peak.relative_intensity * 0.75
        else:
            unmatched_pairs.append((ref_index, ref_peak))

    residual_hits = len(alignments)
    if residual_hits == 0:
        return _empty()

    buried_indexes = _noise_buried_indexes(
        evaluated,
        alignments_by_ref,
        (idx for idx, _ in unmatched_pairs),
        noise_threshold_curve,
    )
    unmatched_reference_peaks = [
        ref_peak for idx, ref_peak in unmatched_pairs if idx not in buried_indexes
    ]
    total_ref_weight = sum(
        peak.relative_intensity for idx, peak in enumerate(evaluated) if idx not in buried_indexes
    )

    coverage = min(1.0, matched_ref_weight / total_ref_weight) if total_ref_weight else 0.0
    residual_support = (
        min(1.0, matched_obs_weight / total_residual_weight) if total_residual_weight else 0.0
    )
    mean_closeness = matched_closeness_total / residual_hits
    intensity_corr = _intensity_cosine_similarity(alignments)
    major_total, major_matched, missing_major, strongest_matched = _completeness_stats(
        evaluated, covered_ref_indexes, major_reference_intensity, buried_indexes=buried_indexes
    )
    major_ratio = major_matched / major_total if major_total else 1.0
    primary_peak_factor = 1.0 if strongest_matched else 0.74

    f1_cov_sup = (
        (2.0 * coverage * residual_support) / (coverage + residual_support)
        if (coverage + residual_support) > 0.0
        else 0.0
    )
    base_score = (
        0.32 * coverage
        + 0.26 * residual_support
        + 0.16 * f1_cov_sup
        + 0.12 * mean_closeness
        + 0.14 * intensity_corr
    )

    # Residual evidence breadth: a lone residual hit is only convincing when it is the whole residual
    # and the phase is otherwise complete; a single hit on a multi-peak residual is weak evidence.
    if residual_hits >= 3:
        hit_factor = 1.0
    elif residual_hits == 2:
        hit_factor = 0.90
    elif len(residual_peaks) == 1 and coverage >= 0.65 and strongest_matched:
        hit_factor = 0.85
    elif len(residual_peaks) >= 2 and major_total > 2:
        hit_factor = 0.45
    else:
        hit_factor = 0.65

    score = (
        base_score
        * primary_peak_factor
        * (0.72 + 0.28 * intensity_corr)
        * hit_factor
        * (0.55 + 0.45 * major_ratio)
    )

    alignments.sort(key=lambda alignment: alignment.observed_two_theta)
    overlapped_primary_peaks.sort(key=lambda peak: peak.relative_intensity, reverse=True)
    unmatched_reference_peaks.sort(key=lambda peak: peak.relative_intensity, reverse=True)
    return PhaseMatch(
        phase=phase,
        score=score,
        coverage=coverage,
        observed_support=residual_support,
        matched_peaks=alignments,
        unmatched_reference_peaks=unmatched_reference_peaks,
        in_range_ref_count=max(0, len(evaluated) - len(buried_indexes)),
        major_ref_total=major_total,
        major_ref_matched=major_matched,
        strongest_ref_matched=strongest_matched,
        missing_major_peaks=missing_major,
        overlapped_primary_peaks=overlapped_primary_peaks,
        role="impurity",
        noise_buried_count=len(buried_indexes),
    )


def rank_impurity_phases(
    residual_peaks: list[Peak],
    all_observed_peaks: list[Peak],
    primary_positions: list[float],
    phases: list[Phase],
    tolerance: float,
    min_relative_intensity: float,
    min_reference_intensity: float = 5.0,
    obs_range: tuple[float, float] | None = None,
    major_reference_intensity: float = 20.0,
    noise_threshold_curve: NoiseCurve | None = None,
) -> list[PhaseMatch]:
    """Rank phases against the residual peaks; phases with no residual hit are dropped early."""
    if not residual_peaks:
        return []
    residual_positions = sorted(peak.two_theta for peak in residual_peaks)

    def _touches_residual(phase: Phase) -> bool:
        for ref_peak in phase.peaks:
            if ref_peak.relative_intensity < min_reference_intensity:
                continue
            index = bisect_left(residual_positions, ref_peak.two_theta - tolerance)
            if index < len(residual_positions) and residual_positions[index] <= ref_peak.two_theta + tolerance:
                return True
        return False

    matches: list[PhaseMatch] = []
    for phase in phases:
        if not _touches_residual(phase):
            continue
        match = match_impurity_phase(
            residual_peaks=residual_peaks,
            all_observed_peaks=all_observed_peaks,
            primary_positions=primary_positions,
            phase=phase,
            tolerance=tolerance,
            min_relative_intensity=min_relative_intensity,
            min_reference_intensity=min_reference_intensity,
            obs_range=obs_range,
            major_reference_intensity=major_reference_intensity,
            noise_threshold_curve=noise_threshold_curve,
        )
        if match.score > 0.0 and match.matched_peaks:
            matches.append(match)
    return _sort_matches(matches)


def build_peak_interpretations(
    experimental_peaks: list[Peak],
    phase_matches: list[PhaseMatch],
    top_phase_count: int,
    interpretation_tolerance: float = 0.25,
    min_reference_intensity: float = 5.0,
    priority_phase_ids: list[str] | None = None,
) -> list[PeakInterpretation]:
    """Per-peak candidate hints. Phases in ``priority_phase_ids`` (gate-passing primary/impurity
    candidates) are listed before raw nearest-library candidates."""
    top_matches = phase_matches[:top_phase_count]
    phase_score_lookup: dict[str, float] = {}
    for phase_match in top_matches:
        phase_score_lookup.setdefault(phase_match.phase.phase_id, phase_match.score)
    priority = set(priority_phase_ids or [])
    interpretations: list[PeakInterpretation] = []

    for peak in experimental_peaks:
        candidate_matches: list[PeakAlignment] = []
        for phase_match in top_matches:
            for reference_peak in phase_match.phase.peaks:
                if reference_peak.relative_intensity < min_reference_intensity:
                    continue

                delta = abs(peak.two_theta - reference_peak.two_theta)
                if delta > interpretation_tolerance:
                    continue

                closeness = (
                    max(0.0, 1.0 - (delta / interpretation_tolerance))
                    if interpretation_tolerance
                    else 0.0
                )
                phase_score = phase_score_lookup.get(phase_match.phase.phase_id, 0.0)
                confidence = max(
                    0.0,
                    min(
                        1.0,
                        (reference_peak.relative_intensity / 100.0)
                        * (0.45 + 0.55 * closeness)
                        * (0.55 + 0.45 * min(1.0, phase_score / 0.5)),
                    ),
                )
                candidate_matches.append(
                    PeakAlignment(
                        observed_two_theta=peak.two_theta,
                        observed_relative_intensity=peak.relative_intensity,
                        observed_d_spacing=peak.d_spacing,
                        reference_two_theta=reference_peak.two_theta,
                        reference_relative_intensity=reference_peak.relative_intensity,
                        reference_d_spacing=reference_peak.d_spacing or 0.0,
                        delta_two_theta=delta,
                        hkl=reference_peak.hkl,
                        meaning=reference_peak.meaning,
                        phase_id=phase_match.phase.phase_id,
                        phase_name=phase_match.phase.name,
                        confidence=confidence,
                    )
                )

        candidate_matches.sort(
            key=lambda alignment: (
                alignment.phase_id in priority,
                phase_score_lookup.get(alignment.phase_id, 0.0),
                alignment.confidence,
                -alignment.delta_two_theta,
            ),
            reverse=True,
        )
        interpretations.append(
            PeakInterpretation(
                observed_peak=peak,
                candidate_matches=candidate_matches,
            )
        )

    return interpretations
