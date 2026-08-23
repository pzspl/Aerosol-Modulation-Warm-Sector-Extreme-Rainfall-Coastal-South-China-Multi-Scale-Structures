"""Reproduce Fig. 6: DCT spectral-power evolution at three spatial scales."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import pandas as pd
from netCDF4 import Dataset

from common import apply_manuscript_style, save_figure, wrf_files, wrf_time
from config import (
    DCT_BOX, DIAGNOSTIC_END_UTC, DIAGNOSTIC_START_UTC, EXPERIMENTS,
    EXPERIMENT_COLORS, PAPER_WINDOWS, experiment_dir,
)
from scale_separation import column_hydrometeor_mass, decompose, spectral_power


def power_series(experiment: str) -> pd.DataFrame:
    y0, y1, x0, x1 = DCT_BOX
    records = []
    for path in wrf_files(experiment_dir(experiment), "d03"):
        if not DIAGNOSTIC_START_UTC <= wrf_time(path) <= DIAGNOSTIC_END_UTC:
            continue
        with Dataset(path) as dataset:
            field = column_hydrometeor_mass(dataset, slice(y0, y1), slice(x0, x1))
        for scale, power in spectral_power(decompose(field)).items():
            records.append({"time_utc": wrf_time(path), "scale": scale, "power": power})
    return pd.DataFrame.from_records(records)


if __name__ == "__main__":
    apply_manuscript_style()
    series = {experiment: power_series(experiment) for experiment in EXPERIMENTS}
    fig, axes = plt.subplots(3, 1, figsize=(5.0, 6.4), sharex=True)
    for ax, scale in zip(axes, ("system", "intermediate", "convective")):
        for _, (start, end) in PAPER_WINDOWS.items():
            ax.axvspan(start, end, alpha=0.10)
        for experiment, frame in series.items():
            selected = frame[frame.scale == scale]
            ax.plot(selected.time_utc, selected.power, color=EXPERIMENT_COLORS[experiment],
                    label=experiment, linewidth=1.6)
        ax.set_ylabel(f"{scale.capitalize()}\npower (kg$^2$ m$^{{-4}}$)")
    axes[-1].xaxis.set_major_locator(mdates.HourLocator(interval=4))
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%d:%H"))
    axes[-1].set_xlabel("Time (day:hour, UTC)")
    axes[0].legend(frameon=False, ncol=5, fontsize=7)
    save_figure(fig, "figure06_spectral_power")
