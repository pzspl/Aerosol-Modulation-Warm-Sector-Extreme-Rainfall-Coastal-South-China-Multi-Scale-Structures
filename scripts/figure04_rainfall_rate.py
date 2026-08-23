"""Reproduce Fig. 4: study-area-mean rainfall-rate evolution."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from netCDF4 import Dataset

from common import apply_manuscript_style, save_figure, wrf_files, wrf_time
from config import (
    DIAGNOSTIC_END_UTC, DIAGNOSTIC_RATE_FACTOR, DIAGNOSTIC_START_UTC,
    EXPERIMENTS, EXPERIMENT_COLORS, PAPER_WINDOWS, STUDY_BOX, experiment_dir,
)
from observations import area_mean_hourly_rain_rate


def model_series(experiment: str) -> pd.DataFrame:
    y0, y1, x0, x1 = STUDY_BOX
    paths = [path for path in wrf_files(experiment_dir(experiment), "d03")
             if DIAGNOSTIC_START_UTC <= wrf_time(path) <= DIAGNOSTIC_END_UTC]
    previous = None
    records = []
    for path in paths:
        with Dataset(path) as dataset:
            accumulated = (
                np.asarray(dataset["RAINNC"][0, y0:y1, x0:x1])
                + np.asarray(dataset["RAINC"][0, y0:y1, x0:x1])
            )
        if previous is not None:
            records.append(
                {"time_utc": wrf_time(path),
                 "rain_rate_mm_h": float(np.mean(accumulated - previous) * DIAGNOSTIC_RATE_FACTOR)}
            )
        previous = accumulated
    return pd.DataFrame.from_records(records)


if __name__ == "__main__":
    apply_manuscript_style()
    model = {experiment: model_series(experiment) for experiment in EXPERIMENTS}
    times = pd.DatetimeIndex(sorted(set().union(*(frame.time_utc for frame in model.values()))))
    observed = area_mean_hourly_rain_rate(times)
    fig, ax = plt.subplots(figsize=(6.0, 2.8))
    stage_colors = ("#f08080", "#8080e8")
    for color, (_, (start, end)) in zip(stage_colors, PAPER_WINDOWS.items()):
        ax.axvspan(start, end, color=color, alpha=0.12)
    for experiment, frame in model.items():
        ax.plot(frame.time_utc, frame.rain_rate_mm_h, label=experiment,
                color=EXPERIMENT_COLORS[experiment], linewidth=1.7)
    ax.plot(observed.time_utc, observed.rain_rate_mm_h, label="OBS",
            color="#3e0c4b", linewidth=2.0)
    ax.xaxis.set_major_locator(mdates.HourLocator(interval=4))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d:%H"))
    ax.set(xlabel="Time (day:hour, UTC)", ylabel="Rain rate (mm h$^{-1}$)")
    ax.legend(frameon=False, ncol=2)
    save_figure(fig, "figure04_rainfall_rate")
