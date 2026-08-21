"""Deterministic tracking of intermediate-scale convective elements.

The tracker is intentionally independent of WRF I/O.  Callers provide one
list of detected objects per 20-minute frame; each object contains a boolean
``mask`` and a non-negative ``intensity`` field on the same grid.  The score
and branching rules are explicit so Supplementary Figure 5 can be audited or
reproduced without notebook state.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.optimize import linear_sum_assignment


@dataclass(frozen=True)
class TrackingConfig:
    """Matching thresholds and score weights used by the MCE tracker."""

    iou_weight: float = 0.50
    distance_weight: float = 0.30
    area_weight: float = 0.20
    centroid_sigma_km: float = 20.0
    max_centroid_distance_km: float = 40.0
    min_score: float = 0.05
    min_lifetime_steps: int = 3

    def __post_init__(self) -> None:
        weights = (self.iou_weight, self.distance_weight, self.area_weight)
        if any(weight < 0 for weight in weights) or not np.isclose(sum(weights), 1.0):
            raise ValueError("Tracking score weights must be non-negative and sum to one")
        if self.centroid_sigma_km <= 0 or self.max_centroid_distance_km <= 0:
            raise ValueError("Centroid distance scales must be positive")
        if not 0 <= self.min_score <= 1:
            raise ValueError("min_score must be between zero and one")


def _as_object(obj: Mapping[str, Any], index: int) -> dict[str, Any]:
    mask = np.asarray(obj["mask"], dtype=bool)
    intensity = np.asarray(obj.get("intensity", mask), dtype=float)
    if mask.ndim != 2 or intensity.shape != mask.shape:
        raise ValueError("Each object must provide same-shaped two-dimensional mask and intensity")
    area = int(mask.sum())
    if area == 0:
        raise ValueError("Detected objects must contain at least one grid cell")
    weights = np.square(np.maximum(intensity, 0.0)) * mask
    total_weight = float(weights.sum())
    if total_weight > 0:
        coordinates = np.indices(mask.shape, dtype=float)
        centroid = tuple(float((coordinates[axis] * weights).sum() / total_weight) for axis in range(2))
    else:
        centroid = tuple(float(value) for value in np.argwhere(mask).mean(axis=0))
    return {
        "object_id": str(obj.get("object_id", index)),
        "mask": mask,
        "intensity": intensity,
        "area": area,
        "centroid": centroid,
    }


def _weighted_iou(left: Mapping[str, Any], right: Mapping[str, Any]) -> float:
    """Return the intensity-squared weighted Jaccard overlap."""
    left_weights = np.square(np.maximum(left["intensity"], 0.0)) * left["mask"]
    right_weights = np.square(np.maximum(right["intensity"], 0.0)) * right["mask"]
    intersection = np.minimum(left_weights, right_weights).sum()
    union = np.maximum(left_weights, right_weights).sum()
    return float(intersection / union) if union else 0.0


def _centroid_distance_km(left: Mapping[str, Any], right: Mapping[str, Any], grid_spacing_km: float) -> float:
    delta = np.subtract(left.get("predicted_centroid", left["centroid"]), right["centroid"])
    return float(np.linalg.norm(delta) * grid_spacing_km)


def _score(left: Mapping[str, Any], right: Mapping[str, Any], config: TrackingConfig, grid_spacing_km: float) -> tuple[float, float, float, float]:
    iou = _weighted_iou(left, right)
    distance = _centroid_distance_km(left, right, grid_spacing_km)
    distance_score = float(np.exp(-distance / config.centroid_sigma_km))
    area_score = float(min(left["area"], right["area"]) / max(left["area"], right["area"]))
    score = config.iou_weight * iou + config.distance_weight * distance_score + config.area_weight * area_score
    return score, iou, distance, area_score


def _match(
    previous: Sequence[Mapping[str, Any]],
    current: Sequence[Mapping[str, Any]],
    config: TrackingConfig,
    grid_spacing_km: float,
) -> tuple[list[tuple[int, int, float]], dict[tuple[int, int], tuple[float, float, float, float]]]:
    if not previous or not current:
        return [], {}
    scores = np.full((len(previous), len(current)), -np.inf, dtype=float)
    details: dict[tuple[int, int], tuple[float, float, float, float]] = {}
    for i, old in enumerate(previous):
        for j, new in enumerate(current):
            detail = _score(old, new, config, grid_spacing_km)
            score, iou, distance, _ = detail
            if distance <= config.max_centroid_distance_km and score >= config.min_score:
                # Stable perturbation makes equal-score assignments deterministic
                # while leaving the reported score unchanged at practical precision.
                scores[i, j] = score - 1e-12 * (i * len(current) + j)
                details[(i, j)] = detail
    if not np.isfinite(scores).any():
        return [], details
    row_indices, column_indices = linear_sum_assignment(np.where(np.isfinite(scores), -scores, 1e9))
    matches = [
        (int(i), int(j), float(details[(int(i), int(j))][0]))
        for i, j in zip(row_indices, column_indices)
        if np.isfinite(scores[i, j])
    ]
    return matches, details


def track_objects(
    frames: Sequence[Sequence[Mapping[str, Any]]],
    *,
    grid_spacing_km: float = 1.0,
    config: TrackingConfig = TrackingConfig(),
) -> list[dict[str, Any]]:
    """Track detected objects with explicit tie and split/merge handling.

    At each transition, global maximum-score matching assigns at most one
    predecessor to each successor.  For a split or merge, the highest-scoring
    branch keeps the existing track; every other branch starts a new track (or
    remains unmatched) with a recorded ``branch_event``.  This makes the
    primary-branch policy deterministic and preserves all detected objects for
    later audit.
    """
    if grid_spacing_km <= 0:
        raise ValueError("grid_spacing_km must be positive")
    tracks: list[dict[str, Any]] = []
    active: dict[int, int] = {}
    next_track_id = 0

    for time_index, frame in enumerate(frames):
        objects = [_as_object(obj, index) for index, obj in enumerate(frame)]
        if time_index == 0:
            for current_index, obj in enumerate(objects):
                track = {"track_id": next_track_id, "nodes": [], "branch_events": []}
                track["nodes"].append({"time_index": time_index, "object_id": obj["object_id"], "score": np.nan, **obj})
                tracks.append(track)
                active[current_index] = next_track_id
                next_track_id += 1
            continue

        active_tracks = [track for track in tracks if track["track_id"] in active.values()]
        previous_objects = []
        previous_track_ids = []
        for track in active_tracks:
            previous = dict(track["nodes"][-1])
            if len(track["nodes"]) >= 2:
                earlier_centroid = np.asarray(track["nodes"][-2]["centroid"], dtype=float)
                latest_centroid = np.asarray(previous["centroid"], dtype=float)
                previous["predicted_centroid"] = tuple(2.0 * latest_centroid - earlier_centroid)
            previous_objects.append(previous)
            previous_track_ids.append(track["track_id"])
        matches, details = _match(previous_objects, objects, config, grid_spacing_km)
        predecessor_to_successors: dict[int, list[int]] = {i: [] for i in range(len(previous_objects))}
        successor_to_predecessors: dict[int, list[int]] = {j: [] for j in range(len(objects))}
        for (i, j), detail in details.items():
            if detail[2] <= config.max_centroid_distance_km and detail[0] >= config.min_score:
                predecessor_to_successors[i].append(j)
                successor_to_predecessors[j].append(i)
        matched_successors = {j: (i, score) for i, j, score in matches}
        new_active: dict[int, int] = {}

        for current_index, obj in enumerate(objects):
            if current_index in matched_successors:
                previous_index, score = matched_successors[current_index]
                track_id = previous_track_ids[previous_index]
                event = None
                if len(predecessor_to_successors[previous_index]) > 1:
                    event = "split_primary" if current_index == max(predecessor_to_successors[previous_index], key=lambda j: (details[(previous_index, j)][0], -j)) else "split_branch"
                if len(successor_to_predecessors[current_index]) > 1:
                    event = "merge_primary" if previous_index == max(successor_to_predecessors[current_index], key=lambda i: (details[(i, current_index)][0], -i)) else "merge_branch"
                node = {"time_index": time_index, "object_id": obj["object_id"], "score": score, "branch_event": event, **obj}
                next(track for track in tracks if track["track_id"] == track_id)["nodes"].append(node)
                if event:
                    next(track for track in tracks if track["track_id"] == track_id)["branch_events"].append(event)
                new_active[current_index] = track_id
            else:
                track = {"track_id": next_track_id, "nodes": [], "branch_events": []}
                event = "split_branch" if successor_to_predecessors[current_index] else "new_object"
                track["nodes"].append({"time_index": time_index, "object_id": obj["object_id"], "score": np.nan, "branch_event": event, **obj})
                tracks.append(track)
                new_active[current_index] = next_track_id
                next_track_id += 1
        active = new_active

    return [track for track in tracks if len(track["nodes"]) >= config.min_lifetime_steps]
