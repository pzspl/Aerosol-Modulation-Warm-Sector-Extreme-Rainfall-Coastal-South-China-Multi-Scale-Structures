"""Build the manuscript MCE objects, tracks, and stage statistics from WRF."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from netCDF4 import Dataset

from common import wrf_files, wrf_time
from config import (
    DCT_BOX, DIAGNOSTIC_END_UTC, EXPERIMENTS, GRID_SPACING_KM,
    MCE_AREA_CLASSES_KM2, MCE_WINDOWS, experiment_dir,
)
from scale_separation import column_hydrometeor_mass, decompose
from tracking import identify_mces, track_objects


@dataclass
class MCESequence:
    """Twenty-minute MCE detections and coordinates for one experiment."""

    times: pd.DatetimeIndex
    frames: list[list[dict]]
    tracks: list[dict]
    latitude: np.ndarray
    longitude: np.ndarray


def load_mce_sequence(experiment: str) -> MCESequence:
    """Identify and track MCEs using the exact Sect. 2.7 fields and thresholds."""
    start = min(window[0] for window in MCE_WINDOWS.values())
    paths = [
        path for path in wrf_files(experiment_dir(experiment), "d03")
        if start <= wrf_time(path) <= DIAGNOSTIC_END_UTC
    ]
    y0, y1, x0, x1 = DCT_BOX
    frames: list[list[dict]] = []
    latitude = longitude = None
    for path in paths:
        with Dataset(path) as dataset:
            field = column_hydrometeor_mass(dataset, slice(y0, y1), slice(x0, x1))
            if latitude is None:
                latitude = np.asarray(dataset["XLAT"][0, y0:y1, x0:x1])
                longitude = np.asarray(dataset["XLONG"][0, y0:y1, x0:x1])
        components = decompose(field)
        frames.append(identify_mces(field, components.intermediate))
    tracks = track_objects(frames, grid_spacing_km=GRID_SPACING_KM)
    return MCESequence(
        times=pd.DatetimeIndex([wrf_time(path) for path in paths]),
        frames=frames,
        tracks=tracks,
        latitude=latitude,
        longitude=longitude,
    )


def stage_counts(sequence: MCESequence, experiment: str) -> pd.DataFrame:
    """Return mean MCE counts for the five Fig. 7 periods and four area classes."""
    records = []
    for stage, (start, end) in MCE_WINDOWS.items():
        indices = np.flatnonzero((sequence.times >= start) & (sequence.times < end))
        for area_class, (lower, upper) in MCE_AREA_CLASSES_KM2.items():
            counts = []
            for index in indices:
                areas = [obj["area_km2"] for obj in sequence.frames[index]]
                counts.append(sum(lower <= area < upper for area in areas))
            records.append(
                {
                    "stage": stage,
                    "experiment": experiment,
                    "area_class": area_class,
                    "mean_mce_count": float(np.mean(counts)) if counts else np.nan,
                    "sample_count": int(len(counts)),
                }
            )
    return pd.DataFrame.from_records(records)


def all_stage_counts() -> pd.DataFrame:
    """Return the complete Fig. 7 table in memory without an intermediate file."""
    return pd.concat(
        [stage_counts(load_mce_sequence(experiment), experiment) for experiment in EXPERIMENTS],
        ignore_index=True,
    )
