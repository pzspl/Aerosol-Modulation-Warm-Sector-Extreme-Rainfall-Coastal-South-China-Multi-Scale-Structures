"""Export the study-area model rain-rate series used by paper Figure 2."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
from netCDF4 import Dataset

from common import write_csv, wrf_files, wrf_time
from config import (
    DIAGNOSTIC_START_UTC,
    EXPERIMENTS,
    NPY_ROOT,
    OBS_SURFACE_ROOT,
    SYSTEM_BOX,
    WRF_ROOT,
)

OBSERVATION_ADJUSTMENT_FACTOR = 1.1
OBSERVATION_SOURCE_ID = "surface_station_hourly"


def observation_rain_rate(model_times: pd.DatetimeIndex) -> pd.DataFrame:
    """Read the station observations used by the original Figure 2 notebook.

    The source files are hourly station tables.  The notebook selected stations
    in 21--23 N, 112--114 E, averaged their ``Rain-1hr`` values, linearly
    interpolated to the model's 20-minute timestamps, and applied a 1.1 scale
    factor.  Keep those choices explicit in the CSV instead of reconstructing
    them inside the plotting script.
    """
    files = sorted(OBS_SURFACE_ROOT.glob("METEO_SURF_2022*.dat"))
    if not files:
        return pd.DataFrame(columns=["time_utc", "experiment", "rain_rate_mm_h-1", "input_source"])

    observed_times: list[pd.Timestamp] = []
    observed_values: list[float] = []
    for path in files:
        try:
            timestamp = pd.to_datetime(path.stem.removeprefix("METEO_SURF_"), format="%Y%m%d%H")
        except ValueError:
            continue
        values: list[float] = []
        with path.open("r", encoding="utf-8", errors="replace") as handle:
            next(handle, None)  # fixed-width header
            for line in handle:
                fields = line.split()
                if len(fields) < 4:
                    continue
                try:
                    lat, lon, rain = float(fields[1]), float(fields[2]), float(fields[3])
                except ValueError:
                    continue
                if rain != 9999 and 21.0 < lat < 23.0 and 112.0 < lon < 114.0:
                    values.append(rain)
        if values:
            observed_times.append(timestamp)
            observed_values.append(float(np.mean(values)))

    if len(observed_times) < 2:
        return pd.DataFrame(columns=["time_utc", "experiment", "rain_rate_mm_h-1", "input_source"])

    order = np.argsort(np.asarray(observed_times, dtype="datetime64[ns]"))
    times = pd.DatetimeIndex(np.asarray(observed_times)[order])
    values = np.asarray(observed_values, dtype=float)[order]
    source_hours = (times - times[0]).total_seconds().to_numpy() / 3600.0
    target_hours = (model_times - times[0]).total_seconds().to_numpy() / 3600.0
    # Retain the supplied workflow's multiplicative calibration as an explicit
    # parameter.  It is applied after spatial averaging and interpolation, and
    # emitted with the data so it cannot be mistaken for raw observations.
    interpolated = np.interp(target_hours, source_hours, values) * OBSERVATION_ADJUSTMENT_FACTOR
    return pd.DataFrame(
        {
            "time_utc": model_times,
            "experiment": "OBS",
            "rain_rate_mm_h-1": interpolated,
            "input_source": OBSERVATION_SOURCE_ID,
            "observation_adjustment_factor": OBSERVATION_ADJUSTMENT_FACTOR,
        }
    )


def from_archived_rain_maps() -> pd.DataFrame | None:
    """Use the existing 55-snapshot rain maps when available.

    Reading the equivalent 425 d03 NetCDF files would require roughly 470 GB
    of compressed-file I/O.  The archived maps are the same 20-minute fields
    already used by the tracking/statistics notebooks and are therefore the
    preferred reproducible input for this time-series figure.
    """
    arrays = []
    for experiment in EXPERIMENTS:
        path = NPY_ROOT / f"{experiment}rain.npy"
        if not path.exists():
            return None
        arrays.append(np.load(path, mmap_mode="r"))
    start = pd.Timestamp(DIAGNOSTIC_START_UTC)
    y0, y1, x0, x1 = SYSTEM_BOX
    rows = []
    for experiment, rain_maps in zip(EXPERIMENTS, arrays):
        times = pd.date_range(start, periods=rain_maps.shape[0], freq="20min")
        mask = (times >= pd.Timestamp("2022-05-10T08:00")) & (times <= pd.Timestamp("2022-05-11T12:00"))
        for timestamp, rain_map in zip(times[mask], rain_maps[mask]):
            rows.append(
                {
                    "time_utc": timestamp.isoformat(),
                    "experiment": experiment,
                    "rain_rate_mm_h-1": float(np.mean(rain_map[y0:y1, x0:x1]) * 3.0),
                    "input_source": f"diagnostic_rain_map:{experiment}rain.npy",
                    "observation_adjustment_factor": 1.0,
                }
            )
    result = pd.DataFrame(rows)
    model_times = pd.DatetimeIndex(sorted(result["time_utc"].unique()))
    observations = observation_rain_rate(model_times)
    if not observations.empty:
        result = pd.concat([result, observations], ignore_index=True)
    return result


if __name__ == "__main__":
    archived = from_archived_rain_maps()
    if archived is not None:
        output = write_csv(archived, "fig02_rain_rate.csv")
        print(output)
        raise SystemExit(0)

    y0, y1, x0, x1 = SYSTEM_BOX
    rows = []
    for experiment in EXPERIMENTS:
        files = [p for p in wrf_files(WRF_ROOT / f"aerosol{experiment}")
                 if pd.Timestamp("2022-05-10T08:00") <= wrf_time(p) <= pd.Timestamp("2022-05-11T12:00")]
        previous = None
        for path in files:
            with Dataset(path) as ds:
                accumulated = (np.asarray(ds["RAINNC"][0, y0:y1, x0:x1])
                               + np.asarray(ds["RAINC"][0, y0:y1, x0:x1]))
            if previous is not None:
                rows.append({"time_utc": wrf_time(path).isoformat(), "experiment": experiment,
                             "rain_rate_mm_h-1": float(np.mean(accumulated - previous) * 3.0),
                             "input_source": f"wrf_d03:{path.name}",
                             "observation_adjustment_factor": 1.0})
            previous = accumulated
    result = pd.DataFrame(rows)
    model_times = pd.DatetimeIndex(sorted(result["time_utc"].unique()))
    observations = observation_rain_rate(model_times)
    if not observations.empty:
        result = pd.concat([result, observations], ignore_index=True)
    output = write_csv(result, "fig02_rain_rate.csv")
    print(output)
