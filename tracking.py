"""Identification and tracking of intermediate-scale convective elements.

Candidate objects are supplied at 20 min intervals. Matching follows Sect.
2.7 and Eqs. (13)-(14): intensity-squared overlap, a linearly extrapolated
centroid, and area similarity are combined in one score.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping, Sequence

import numpy as np
from scipy import ndimage
from scipy.optimize import linear_sum_assignment

from config import (
    DIAGNOSTIC_INTERVAL_MINUTES,
    GRID_SPACING_KM,
    MCE_CANDIDATE_THRESHOLD_KG_M2,
)


@dataclass(frozen=True)
class TrackingConfig:
    """MCE score weights and eligibility thresholds from Sect. 2.7."""

    overlap_weight: float = 0.50
    distance_weight: float = 0.30
    area_weight: float = 0.20
    centroid_sigma_km: float = 20.0
    max_centroid_distance_km: float = 40.0
    min_weighted_overlap: float = 0.05
    min_lifetime_steps: int = 3


def identify_mces(
    original_column_mass: np.ndarray,
    intermediate_component: np.ndarray,
    *,
    threshold_kg_m2: float = MCE_CANDIDATE_THRESHOLD_KG_M2,
) -> list[dict[str, Any]]:
    """Label eight-connected candidates on the original hydrometeor field.

    The original field defines the >=1 kg m-2 mask. The DCT intermediate-scale
    component supplies intensity weights for centroids and temporal matching.
    No unpublished area or precipitation filter is applied.
    """
    original = np.asarray(original_column_mass, dtype=float)
    intensity = np.asarray(intermediate_component, dtype=float)
    if original.shape != intensity.shape or original.ndim != 2:
        raise ValueError("MCE fields must be same-shaped two-dimensional arrays")
    labels, count = ndimage.label(
        original >= threshold_kg_m2, structure=np.ones((3, 3), dtype=int)
    )
    objects: list[dict[str, Any]] = []
    for label in range(1, count + 1):
        mask = labels == label
        objects.append(
            {
                "object_id": str(label),
                "mask": mask,
                "intensity": np.where(mask, np.maximum(intensity, 0.0), 0.0),
                "area_km2": float(mask.sum() * GRID_SPACING_KM**2),
            }
        )
    return objects


def _normalize_object(obj: Mapping[str, Any], index: int) -> dict[str, Any]:
    mask = np.asarray(obj["mask"], dtype=bool)
    intensity = np.asarray(obj.get("intensity", mask), dtype=float)
    if mask.ndim != 2 or intensity.shape != mask.shape or not mask.any():
        raise ValueError("Each MCE must contain a non-empty 2-D mask and intensity field")
    weights = np.square(np.maximum(intensity, 0.0)) * mask
    if weights.sum() > 0:
        coordinates = np.indices(mask.shape, dtype=float)
        centroid = tuple(
            float((coordinates[axis] * weights).sum() / weights.sum()) for axis in range(2)
        )
    else:
        centroid = tuple(float(value) for value in np.argwhere(mask).mean(axis=0))
    return {
        "object_id": str(obj.get("object_id", index)),
        "mask": mask,
        "intensity": intensity,
        "area": int(mask.sum()),
        "area_km2": float(obj.get("area_km2", mask.sum() * GRID_SPACING_KM**2)),
        "centroid": centroid,
    }


def _weighted_iou(left: Mapping[str, Any], right: Mapping[str, Any]) -> float:
    left_weight = np.square(np.maximum(left["intensity"], 0.0)) * left["mask"]
    right_weight = np.square(np.maximum(right["intensity"], 0.0)) * right["mask"]
    intersection = np.minimum(left_weight, right_weight).sum()
    union = np.maximum(left_weight, right_weight).sum()
    return float(intersection / union) if union > 0 else 0.0


def _pair_score(
    previous: Mapping[str, Any],
    current: Mapping[str, Any],
    config: TrackingConfig,
    grid_spacing_km: float,
) -> tuple[float, float, float, float]:
    overlap = _weighted_iou(previous, current)
    predicted = np.asarray(previous.get("predicted_centroid", previous["centroid"]))
    distance_km = float(
        np.linalg.norm(predicted - np.asarray(current["centroid"])) * grid_spacing_km
    )
    distance_score = float(
        np.exp(-(distance_km**2) / (2.0 * config.centroid_sigma_km**2))
    )
    area_similarity = float(
        min(previous["area"], current["area"])
        / max(previous["area"], current["area"])
    )
    score = (
        config.overlap_weight * overlap
        + config.distance_weight * distance_score
        + config.area_weight * area_similarity
    )
    return score, overlap, distance_km, area_similarity


def _global_matches(previous, current, config, grid_spacing_km):
    scores = np.full((len(previous), len(current)), -np.inf, dtype=float)
    details: dict[tuple[int, int], tuple[float, float, float, float]] = {}
    for old_index, old in enumerate(previous):
        for new_index, new in enumerate(current):
            detail = _pair_score(old, new, config, grid_spacing_km)
            score, overlap, distance, _ = detail
            details[(old_index, new_index)] = detail
            if (
                distance <= config.max_centroid_distance_km
                and overlap >= config.min_weighted_overlap
            ):
                scores[old_index, new_index] = score
    if not scores.size or not np.isfinite(scores).any():
        return [], details
    rows, columns = linear_sum_assignment(
        np.where(np.isfinite(scores), -scores, 1.0e9)
    )
    return [
        (int(row), int(column), float(scores[row, column]))
        for row, column in zip(rows, columns)
        if np.isfinite(scores[row, column])
    ], details


def track_objects(
    frames: Sequence[Sequence[Mapping[str, Any]]],
    *,
    grid_spacing_km: float = GRID_SPACING_KM,
    config: TrackingConfig = TrackingConfig(),
) -> list[dict[str, Any]]:
    """Track MCEs with global score matching and a highest-score primary branch."""
    tracks: list[dict[str, Any]] = []
    active: dict[int, int] = {}
    next_track_id = 0
    for time_index, frame in enumerate(frames):
        objects = [_normalize_object(obj, index) for index, obj in enumerate(frame)]
        if time_index == 0:
            for object_index, obj in enumerate(objects):
                tracks.append({"track_id": next_track_id, "nodes": [{**obj, "time_index": 0}]})
                active[object_index] = next_track_id
                next_track_id += 1
            continue

        active_tracks = [track for track in tracks if track["track_id"] in active.values()]
        previous = []
        previous_ids = []
        for track in active_tracks:
            node = dict(track["nodes"][-1])
            if len(track["nodes"]) >= 2:
                older = np.asarray(track["nodes"][-2]["centroid"])
                latest = np.asarray(node["centroid"])
                node["predicted_centroid"] = tuple(2.0 * latest - older)
            previous.append(node)
            previous_ids.append(track["track_id"])

        matches, details = _global_matches(previous, objects, config, grid_spacing_km)
        matched = {new: (old, score) for old, new, score in matches}
        eligible_successors = {
            old: [new for (candidate_old, new), detail in details.items()
                  if candidate_old == old and detail[2] <= config.max_centroid_distance_km
                  and detail[1] >= config.min_weighted_overlap]
            for old in range(len(previous))
        }
        new_active: dict[int, int] = {}
        for object_index, obj in enumerate(objects):
            if object_index in matched:
                old_index, score = matched[object_index]
                track_id = previous_ids[old_index]
                branch = "split_primary" if len(eligible_successors[old_index]) > 1 else None
                track = next(item for item in tracks if item["track_id"] == track_id)
                track["nodes"].append(
                    {**obj, "time_index": time_index, "score": score, "branch_event": branch}
                )
                new_active[object_index] = track_id
            else:
                tracks.append(
                    {"track_id": next_track_id, "nodes": [{**obj, "time_index": time_index}]}
                )
                new_active[object_index] = next_track_id
                next_track_id += 1
        active = new_active

    retained = [track for track in tracks if len(track["nodes"]) >= config.min_lifetime_steps]
    for track in retained:
        first = track["nodes"][0]["time_index"]
        last = track["nodes"][-1]["time_index"]
        track["duration_minutes"] = (last - first) * DIAGNOSTIC_INTERVAL_MINUTES
    return retained
