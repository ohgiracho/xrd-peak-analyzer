from __future__ import annotations

import math
from statistics import median
from typing import Any

import numpy as np
from scipy.ndimage import gaussian_filter1d, minimum_filter1d

from .models import Peak, two_theta_to_d_spacing


def _moving_average(values: list[float], radius: int) -> list[float]:
    if radius <= 0:
        return list(values)

    smoothed: list[float] = []
    for index in range(len(values)):
        start = max(0, index - radius)
        end = min(len(values), index + radius + 1)
        window = values[start:end]
        smoothed.append(sum(window) / len(window))
    return smoothed


def _estimate_step_size(raw_points: list[tuple[float, float]]) -> float:
    step_sizes = [
        raw_points[index + 1][0] - raw_points[index][0]
        for index in range(len(raw_points) - 1)
        if raw_points[index + 1][0] > raw_points[index][0]
    ]
    if not step_sizes:
        return 0.02
    return median(step_sizes)


def estimate_background(raw_points: list[tuple[float, float]]) -> list[float]:
    """Estimate smooth non-negative XRD background using morphological rolling minimum + smoothing."""
    if len(raw_points) < 30:
        return [0.0 for _ in raw_points]

    y = np.asarray([pt[1] for pt in raw_points], dtype=float)
    step_size = max(_estimate_step_size(raw_points), 1e-4)
    # ~4.5 degree baseline window strips sharp Bragg peaks while tracking amorphous humps & low-angle rise
    win_pts = max(15, int(round(4.5 / step_size)))
    if win_pts % 2 == 0:
        win_pts += 1
    win_pts = min(win_pts, max(7, len(y) // 3))

    # Iterative clipped rolling minimum (morphological opening approximation)
    baseline = minimum_filter1d(y, size=win_pts, mode="nearest")
    smooth_sigma = max(4.0, win_pts / 3.5)
    baseline = gaussian_filter1d(baseline, sigma=smooth_sigma, mode="nearest")
    # Never let estimated baseline exceed raw signal by more than small noise floor
    baseline = np.minimum(baseline, y)
    # Also ensure a second gentle pass tracks upward curvature cleanly
    baseline = gaussian_filter1d(baseline, sigma=max(2.0, smooth_sigma * 0.5), mode="nearest")
    baseline = np.minimum(baseline, y)
    return [float(val) for val in baseline]


def _merge_candidate_indexes(
    candidate_indexes: list[int],
    scores: dict[int, float],
    minimum_index_separation: int,
) -> list[int]:
    if not candidate_indexes:
        return []

    merged: list[int] = [candidate_indexes[0]]
    for index in candidate_indexes[1:]:
        previous = merged[-1]
        if index - previous > minimum_index_separation:
            merged.append(index)
            continue
        if scores.get(index, 0.0) > scores.get(previous, 0.0):
            merged[-1] = index
    return merged


def _detect_peak_indexes(
    raw_points: list[tuple[float, float]],
    intensities: list[float],
    max_intensity: float,
    minimum_raw_intensity: float,
    smoothing_radius: int,
    neighborhood: int,
    baseline_window: int,
    prominence_threshold: float,
    merge_window: int,
) -> list[int]:
    smoothed = _moving_average(intensities, radius=smoothing_radius)
    candidate_indexes: list[int] = []
    candidate_scores: dict[int, float] = {}

    for index in range(baseline_window, len(raw_points) - baseline_window):
        current_raw = intensities[index]
        current_smoothed = smoothed[index]
        if current_raw < minimum_raw_intensity:
            continue

        left = smoothed[index - neighborhood : index]
        right = smoothed[index + 1 : index + neighborhood + 1]
        if current_smoothed < max(left) or current_smoothed < max(right):
            continue

        baseline_left = min(smoothed[index - baseline_window : index])
        baseline_right = min(smoothed[index + 1 : index + 1 + baseline_window])
        prominence = current_smoothed - max(baseline_left, baseline_right)
        if prominence < prominence_threshold:
            continue

        shoulder_threshold = max(baseline_left, baseline_right) + prominence * 0.25
        shoulder_support = sum(1 for value in left + right if value >= shoulder_threshold)
        if shoulder_support < max(2, neighborhood // 3):
            continue

        candidate_indexes.append(index)
        candidate_scores[index] = current_smoothed + prominence

    return _merge_candidate_indexes(
        candidate_indexes=candidate_indexes,
        scores=candidate_scores,
        minimum_index_separation=merge_window,
    )


def _indexes_to_peaks(
    candidate_indexes: list[int],
    raw_points: list[tuple[float, float]],
    net_intensities: list[float],
    wavelength: float,
    max_net_intensity: float,
) -> list[Peak]:
    peaks: list[Peak] = []
    for index in candidate_indexes:
        two_theta = raw_points[index][0]
        net_val = net_intensities[index]
        peaks.append(
            Peak(
                two_theta=two_theta,
                intensity=net_val,
                relative_intensity=100.0 * net_val / max_net_intensity if max_net_intensity > 0 else 0.0,
                d_spacing=two_theta_to_d_spacing(two_theta, wavelength),
                source="detected",
            )
        )
    peaks.sort(key=lambda peak: peak.two_theta)
    return peaks


def _should_use_broad_fallback(peaks: list[Peak]) -> bool:
    if len(peaks) < 20:
        return False

    if len(peaks) >= 45:
        all_seps = [
            peaks[index + 1].two_theta - peaks[index].two_theta
            for index in range(len(peaks) - 1)
        ]
        if all_seps and median(all_seps) <= 0.85:
            return True

    low_angle_peaks = [peak for peak in peaks if peak.two_theta <= 30.0]
    if len(low_angle_peaks) < max(10, int(len(peaks) * 0.35)):
        return False

    separations = [
        low_angle_peaks[index + 1].two_theta - low_angle_peaks[index].two_theta
        for index in range(len(low_angle_peaks) - 1)
    ]
    if not separations:
        return False

    return median(separations) <= 0.80


def select_peaks_for_matching(
    peaks: list[Peak],
    min_relative_intensity: float,
    min_prominence: float,
    min_separation: float,
    max_peak_count: int,
) -> list[Peak]:
    ordered_peaks = sorted(peaks, key=lambda peak: peak.two_theta)
    candidates = [
        peak for peak in ordered_peaks if peak.relative_intensity >= min_relative_intensity
    ]
    if not candidates:
        return []

    if len(candidates) > max_peak_count:
        strongest_relative_intensity = max(peak.relative_intensity for peak in candidates)
        dynamic_floor = max(
            min_relative_intensity,
            min(12.0, strongest_relative_intensity * 0.12),
        )
        strong_candidates = [
            peak for peak in candidates if peak.relative_intensity >= dynamic_floor
        ]
        if len(strong_candidates) >= 3:
            candidates = strong_candidates

    if len(candidates) > max_peak_count * 2:
        prominent_candidates: list[Peak] = []
        for index, peak in enumerate(candidates):
            left = candidates[max(0, index - 2) : index]
            right = candidates[index + 1 : index + 3]
            if not left or not right:
                continue
            neighbor_intensities = [neighbor.relative_intensity for neighbor in left + right]
            if peak.relative_intensity < max(neighbor_intensities):
                continue
            local_floor = max(
                min(neighbor.relative_intensity for neighbor in left),
                min(neighbor.relative_intensity for neighbor in right),
            )
            if peak.relative_intensity - local_floor < min_prominence:
                continue
            prominent_candidates.append(peak)

        if prominent_candidates:
            candidates = prominent_candidates

    candidates.sort(key=lambda peak: peak.relative_intensity, reverse=True)

    accepted: list[Peak] = []
    for candidate in candidates:
        if all(abs(candidate.two_theta - peak.two_theta) >= min_separation for peak in accepted):
            accepted.append(candidate)
        if len(accepted) >= max_peak_count:
            break

    accepted.sort(key=lambda peak: peak.two_theta)
    return accepted


def detect_peaks(
    raw_points: list[tuple[float, float]],
    wavelength: float,
    min_relative_intensity: float = 5.0,
    min_prominence: float = 3.0,
    neighborhood: int = 1,
    smoothing_radius: int = 1,
    subtract_background: bool = True,
) -> list[Peak]:
    if len(raw_points) < 3:
        raise ValueError("At least three profile points are needed to detect peaks.")

    raw_intensities = [intensity for _, intensity in raw_points]
    if subtract_background and len(raw_points) >= 30:
        background = estimate_background(raw_points)
        net_intensities = [max(0.0, y - bg) for y, bg in zip(raw_intensities, background)]
        if max(net_intensities) <= 0.0:
            net_intensities = list(raw_intensities)
    else:
        net_intensities = list(raw_intensities)

    step_size = _estimate_step_size(raw_points)
    adaptive_smoothing_radius = max(smoothing_radius, int(round(0.06 / max(step_size, 1e-6))))
    adaptive_neighborhood = max(neighborhood, int(round(0.16 / max(step_size, 1e-6))))
    baseline_window = max(adaptive_neighborhood * 2, int(round(0.70 / max(step_size, 1e-6))))
    merge_window = max(1, int(round(0.30 / max(step_size, 1e-6))))

    max_intensity = max(net_intensities)
    minimum_raw_intensity = max_intensity * (min_relative_intensity / 100.0)
    prominence_threshold = max_intensity * (min_prominence / 100.0)

    candidate_indexes = _detect_peak_indexes(
        raw_points=raw_points,
        intensities=net_intensities,
        max_intensity=max_intensity,
        minimum_raw_intensity=minimum_raw_intensity,
        smoothing_radius=adaptive_smoothing_radius,
        neighborhood=adaptive_neighborhood,
        baseline_window=baseline_window,
        prominence_threshold=prominence_threshold,
        merge_window=merge_window,
    )

    peaks = _indexes_to_peaks(
        candidate_indexes=candidate_indexes,
        raw_points=raw_points,
        net_intensities=net_intensities,
        wavelength=wavelength,
        max_net_intensity=max_intensity,
    )

    if _should_use_broad_fallback(peaks):
        broad_indexes = _detect_peak_indexes(
            raw_points=raw_points,
            intensities=net_intensities,
            max_intensity=max_intensity,
            minimum_raw_intensity=minimum_raw_intensity,
            smoothing_radius=max(adaptive_smoothing_radius, int(round(0.16 / max(step_size, 1e-6)))),
            neighborhood=max(adaptive_neighborhood, int(round(0.20 / max(step_size, 1e-6)))),
            baseline_window=max(baseline_window, int(round(1.00 / max(step_size, 1e-6)))),
            prominence_threshold=max(prominence_threshold, max_intensity * 0.03),
            merge_window=max(merge_window, int(round(0.90 / max(step_size, 1e-6)))),
        )
        broad_peaks = _indexes_to_peaks(
            candidate_indexes=broad_indexes,
            raw_points=raw_points,
            net_intensities=net_intensities,
            wavelength=wavelength,
            max_net_intensity=max_intensity,
        )
        if 2 <= len(broad_peaks) < len(peaks):
            peaks = broad_peaks

    return peaks


def compute_peak_fwhm_and_scherrer(
    raw_points: list[tuple[float, float]],
    peaks: list[Peak],
    wavelength: float,
    background: list[float] | None = None,
    scherrer_k: float = 0.9,
    instrumental_fwhm_deg: float = 0.08,
) -> list[dict[str, Any]]:
    """Compute local FWHM (deg) and Scherrer crystallite size (nm) for each peak."""
    if len(raw_points) < 10 or not peaks:
        return []

    x = np.asarray([pt[0] for pt in raw_points], dtype=float)
    y = np.asarray([pt[1] for pt in raw_points], dtype=float)
    if background is not None and len(background) == len(raw_points):
        net_y = np.maximum(0.0, y - np.asarray(background, dtype=float))
    else:
        net_y = np.maximum(0.0, y - np.min(y))

    results: list[dict[str, Any]] = []
    for peak in peaks:
        center_idx = int(np.argmin(np.abs(x - peak.two_theta)))
        window_mask = np.abs(x - peak.two_theta) <= 1.5
        if np.sum(window_mask) < 5:
            continue

        # Refine local maximum within +-0.20 deg around peak
        local_mask = np.abs(x - peak.two_theta) <= 0.20
        if np.any(local_mask):
            local_indices = np.where(local_mask)[0]
            center_idx = int(local_indices[int(np.argmax(net_y[local_indices]))])

        peak_val = float(net_y[center_idx])
        if peak_val <= 0:
            continue

        # Estimate local pedestal as minimum in +-1.2 deg wings
        left_wing = net_y[max(0, center_idx - 35) : center_idx]
        right_wing = net_y[center_idx + 1 : min(len(net_y), center_idx + 36)]
        local_base = 0.0
        if len(left_wing) > 0 and len(right_wing) > 0:
            local_base = 0.5 * (float(np.min(left_wing)) + float(np.min(right_wing)))
        half_height = local_base + 0.5 * (peak_val - local_base)
        if peak_val - local_base <= 0:
            continue

        # Search left half-max crossing, stopping at an adjacent peak valley
        left_x = None
        min_seen = peak_val
        for idx in range(center_idx - 1, max(0, center_idx - 60), -1):
            val = float(net_y[idx])
            if val <= half_height:
                y0, y1 = val, float(net_y[idx + 1])
                frac = (half_height - y0) / (y1 - y0) if y1 != y0 else 0.5
                left_x = float(x[idx] + frac * (x[idx + 1] - x[idx]))
                break
            if val > min_seen * 1.08 and idx < center_idx - 2:
                # Reached rising flank of a neighboring peak; mirror right side if available
                break
            if val < min_seen:
                min_seen = val

        # Search right half-max crossing, stopping at an adjacent peak valley
        right_x = None
        min_seen_r = peak_val
        for idx in range(center_idx + 1, min(len(net_y), center_idx + 60)):
            val = float(net_y[idx])
            if val <= half_height:
                y0, y1 = float(net_y[idx - 1]), val
                frac = (half_height - y0) / (y1 - y0) if y1 != y0 else 0.5
                right_x = float(x[idx - 1] + frac * (x[idx] - x[idx - 1]))
                break
            if val > min_seen_r * 1.08 and idx > center_idx + 2:
                break
            if val < min_seen_r:
                min_seen_r = val

        center_x = float(x[center_idx])
        if left_x is None and right_x is not None and right_x > center_x:
            left_x = center_x - (right_x - center_x)
        elif right_x is None and left_x is not None and center_x > left_x:
            right_x = center_x + (center_x - left_x)

        if left_x is None or right_x is None or right_x <= left_x:
            continue

        fwhm_deg = round(right_x - left_x, 4)
        net_fwhm_sq = max(0.0, fwhm_deg**2 - instrumental_fwhm_deg**2)
        net_fwhm_deg = round(math.sqrt(net_fwhm_sq), 4)

        crystallite_nm: float | None = None
        if net_fwhm_deg > 0.015:
            beta_rad = math.radians(net_fwhm_deg)
            cos_theta = math.cos(math.radians(peak.two_theta / 2.0))
            if beta_rad > 0 and cos_theta > 0:
                # wavelength is in Angstrom; divide by 10 to convert to nm
                crystallite_nm = round((scherrer_k * wavelength) / (beta_rad * cos_theta) / 10.0, 1)

        results.append(
            {
                "two_theta": round(peak.two_theta, 3),
                "fwhm_deg": fwhm_deg,
                "net_fwhm_deg": net_fwhm_deg,
                "crystallite_size_nm": crystallite_nm,
            }
        )

    return results
