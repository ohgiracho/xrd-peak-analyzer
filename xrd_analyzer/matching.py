from __future__ import annotations

import math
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


def match_phase(
    experimental_peaks: list[Peak],
    phase: Phase,
    tolerance: float,
    min_relative_intensity: float,
    min_reference_intensity: float,
) -> PhaseMatch:
    used_indexes: set[int] = set()
    alignments: list[PeakAlignment] = []
    unmatched_reference_peaks: list[ReferencePeak] = []

    reference_peaks = sorted(
        phase.peaks,
        key=lambda peak: peak.relative_intensity,
        reverse=True,
    )
    total_reference_weight = _reference_weight(reference_peaks, min_reference_intensity)
    total_observed_weight = _observed_weight(experimental_peaks, min_relative_intensity)

    matched_reference_weight = 0.0
    matched_observed_weight = 0.0
    matched_closeness_total = 0.0

    for reference_peak in reference_peaks:
        if reference_peak.relative_intensity < min_reference_intensity:
            continue

        best_match = _best_observed_match(
            reference_peak=reference_peak,
            experimental_peaks=experimental_peaks,
            used_indexes=used_indexes,
            tolerance=tolerance,
        )
        if best_match is None:
            unmatched_reference_peaks.append(reference_peak)
            continue

        observed_index, observed_peak = best_match
        used_indexes.add(observed_index)
        delta = abs(observed_peak.two_theta - reference_peak.two_theta)
        closeness = max(0.0, 1.0 - (delta / tolerance)) if tolerance else 0.0
        confidence = (reference_peak.relative_intensity / 100.0) * (0.6 + 0.4 * closeness)

        matched_reference_weight += reference_peak.relative_intensity * (0.5 + 0.5 * closeness)
        matched_observed_weight += observed_peak.relative_intensity
        matched_closeness_total += closeness
        alignments.append(
            PeakAlignment(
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
                confidence=confidence,
            )
        )

    matched_peak_count = len(alignments)
    reference_peak_count = sum(
        1 for peak in reference_peaks if peak.relative_intensity >= min_reference_intensity
    )
    coverage = matched_reference_weight / total_reference_weight if total_reference_weight else 0.0
    observed_support = matched_observed_weight / total_observed_weight if total_observed_weight else 0.0
    mean_closeness = matched_closeness_total / matched_peak_count if matched_peak_count else 0.0
    intensity_corr = _intensity_cosine_similarity(alignments)

    # Check whether the strongest characteristic reference peak (I >= 90%) is present
    strongest_ref = reference_peaks[0] if reference_peaks else None
    strongest_matched = False
    if strongest_ref is not None:
        strongest_matched = any(
            abs(a.reference_two_theta - strongest_ref.two_theta) < 1e-4 for a in alignments
        )
    primary_peak_factor = 1.0 if (strongest_ref is None or strongest_matched) else 0.74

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
    )


def rank_phases(
    experimental_peaks: list[Peak],
    phases: list[Phase],
    tolerance: float,
    min_relative_intensity: float,
    min_reference_intensity: float = 5.0,
) -> list[PhaseMatch]:
    phase_matches = [
        match_phase(
            experimental_peaks=experimental_peaks,
            phase=phase,
            tolerance=tolerance,
            min_relative_intensity=min_relative_intensity,
            min_reference_intensity=min_reference_intensity,
        )
        for phase in phases
    ]
    return sorted(
        phase_matches,
        key=lambda match: (match.score, len(match.matched_peaks), match.coverage),
        reverse=True,
    )


def build_peak_interpretations(
    experimental_peaks: list[Peak],
    phase_matches: list[PhaseMatch],
    top_phase_count: int,
    interpretation_tolerance: float = 0.25,
    min_reference_intensity: float = 5.0,
) -> list[PeakInterpretation]:
    top_matches = phase_matches[:top_phase_count]
    phase_score_lookup = {
        phase_match.phase.phase_id: phase_match.score for phase_match in top_matches
    }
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
