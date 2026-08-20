"""Export every grid/station value used by paper Figure 1 to CSV."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
from netCDF4 import Dataset

from common import write_csv, wrf_files, wrf_time
from config import EXPERIMENTS, OBS_RAIN_FILE, WRF_ROOT


def nearest_output(by_time: dict, target, *, maximum_offset_minutes: float = 30.0):
    """Return the WRF output nearest a paper endpoint, with an audit check.

    The AVE d02 archive ends at 11:40:12 rather than 12:00:00.  Selecting the
    closest output explicitly, and recording it in the CSV, is preferable to
    aborting or silently using a positional file index.
    """
    actual = min(by_time, key=lambda timestamp: abs(timestamp - target))
    offset_minutes = abs((actual - target).total_seconds()) / 60.0
    if offset_minutes > maximum_offset_minutes:
        raise RuntimeError(
            f"No d02 output within {maximum_offset_minutes:g} minutes of {target}; "
            f"nearest is {actual}."
        )
    return actual, by_time[actual]


def model_rows() -> list[pd.DataFrame]:
    frames = []
    for experiment in EXPERIMENTS:
        files = wrf_files(WRF_ROOT / f"aerosol{experiment}", "d02")
        by_time = {wrf_time(p): p for p in files}
        start = pd.Timestamp("2022-05-10T12:00:00").to_pydatetime()
        end = pd.Timestamp("2022-05-11T12:00:00").to_pydatetime()
        actual_start, start_path = nearest_output(by_time, start)
        actual_end, end_path = nearest_output(by_time, end)
        with Dataset(end_path) as ds1, Dataset(start_path) as ds0:
            rain = (np.asarray(ds1["RAINNC"][0]) + np.asarray(ds1["RAINC"][0])
                    - np.asarray(ds0["RAINNC"][0]) - np.asarray(ds0["RAINC"][0]))
            lat = np.asarray(ds1["XLAT"][0])
            lon = np.asarray(ds1["XLONG"][0])
        frames.append(pd.DataFrame({"source": "model", "experiment": experiment,
                                    "y_index": np.repeat(np.arange(rain.shape[0]), rain.shape[1]),
                                    "x_index": np.tile(np.arange(rain.shape[1]), rain.shape[0]),
                                    "latitude": lat.ravel(), "longitude": lon.ravel(),
                                    "precipitation_mm": rain.ravel(),
                                    "requested_start_utc": start.isoformat(),
                                    "requested_end_utc": end.isoformat(),
                                    "actual_start_utc": actual_start.isoformat(),
                                    "actual_end_utc": actual_end.isoformat()}))
    return frames


def observation_rows() -> pd.DataFrame:
    rows = []
    for line in OBS_RAIN_FILE.read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if len(parts) >= 4:
            try:
                rows.append({"source": "observation", "experiment": "OBS", "y_index": np.nan,
                             "x_index": np.nan, "longitude": float(parts[1]),
                             "latitude": float(parts[2]), "precipitation_mm": float(parts[3]),
                             "requested_start_utc": "2022-05-10T12:00:00",
                             "requested_end_utc": "2022-05-11T12:00:00",
                             "actual_start_utc": "observation_product",
                             "actual_end_utc": "observation_product"})
            except ValueError:
                continue
    return pd.DataFrame(rows)


if __name__ == "__main__":
    output = write_csv(pd.concat([*model_rows(), observation_rows()], ignore_index=True),
                       "fig01_accumulated_precip.csv")
    print(output)
