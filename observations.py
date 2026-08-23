"""Observation readers used by manuscript Figs. 3 and 4."""
from __future__ import annotations

import numpy as np
import pandas as pd

from config import OBS_RAIN_FILE, OBS_SURFACE_ROOT


def accumulated_precipitation() -> pd.DataFrame:
    """Read station longitude, latitude, and 24 h accumulated precipitation."""
    records = []
    for line in OBS_RAIN_FILE.read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if len(fields) < 4:
            continue
        try:
            records.append(
                {"longitude": float(fields[1]), "latitude": float(fields[2]),
                 "precipitation_mm": float(fields[3])}
            )
        except ValueError:
            continue
    return pd.DataFrame.from_records(records)


def area_mean_hourly_rain_rate(target_times: pd.DatetimeIndex) -> pd.DataFrame:
    """Average unscaled hourly stations in 21-23 N, 112-114 E and interpolate.

    The manuscript comparison uses the station mean on its native scale. No
    empirical multiplicative adjustment is applied.
    """
    times: list[pd.Timestamp] = []
    values: list[float] = []
    for path in sorted(OBS_SURFACE_ROOT.glob("METEO_SURF_2022*.dat")):
        try:
            timestamp = pd.to_datetime(path.stem.removeprefix("METEO_SURF_"), format="%Y%m%d%H")
        except ValueError:
            continue
        samples = []
        with path.open("r", encoding="utf-8", errors="replace") as handle:
            next(handle, None)
            for line in handle:
                fields = line.split()
                if len(fields) < 4:
                    continue
                try:
                    latitude, longitude, rainfall = map(float, fields[1:4])
                except ValueError:
                    continue
                if rainfall != 9999 and 21.0 < latitude < 23.0 and 112.0 < longitude < 114.0:
                    samples.append(rainfall)
        if samples:
            times.append(timestamp)
            values.append(float(np.mean(samples)))
    source_times = pd.DatetimeIndex(times)
    source_hours = (source_times - source_times[0]).total_seconds().to_numpy() / 3600.0
    target_hours = (target_times - source_times[0]).total_seconds().to_numpy() / 3600.0
    return pd.DataFrame(
        {"time_utc": target_times, "rain_rate_mm_h": np.interp(target_hours, source_hours, values)}
    )
