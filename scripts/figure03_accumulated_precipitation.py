"""Reproduce Fig. 3: simulated and observed 24 h accumulated precipitation."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import BoundaryNorm, ListedColormap
from netCDF4 import Dataset

from common import apply_manuscript_style, save_figure, select_wrf_file, wrf_files
from config import (
    ACCUMULATION_END_UTC, ACCUMULATION_START_UTC, EXPERIMENTS, experiment_dir,
)
from observations import accumulated_precipitation


def simulated_accumulation(experiment: str):
    paths = wrf_files(experiment_dir(experiment), "d02")
    start = select_wrf_file(paths, ACCUMULATION_START_UTC, tolerance_minutes=30)
    end = select_wrf_file(paths, ACCUMULATION_END_UTC, tolerance_minutes=30)
    with Dataset(start) as first, Dataset(end) as last:
        accumulation = (
            np.asarray(last["RAINNC"][0]) + np.asarray(last["RAINC"][0])
            - np.asarray(first["RAINNC"][0]) - np.asarray(first["RAINC"][0])
        )
        latitude = np.asarray(last["XLAT"][0])
        longitude = np.asarray(last["XLONG"][0])
    return latitude, longitude, accumulation


if __name__ == "__main__":
    apply_manuscript_style()
    levels = (0, 1, 10, 25, 50, 100, 250, 5000)
    cmap = ListedColormap(("#ffffff", "#edfac2", "#99f0b2", "#53bd9f",
                           "#3296b4", "#0570b0", "#0a1f96"))
    norm = BoundaryNorm(levels, cmap.N)
    fig, axes = plt.subplots(2, 3, figsize=(8.0, 5.3),
                             subplot_kw={"projection": ccrs.PlateCarree()})
    artist = None
    for ax, experiment in zip(axes.ravel()[:5], EXPERIMENTS):
        latitude, longitude, rain = simulated_accumulation(experiment)
        artist = ax.contourf(longitude, latitude, rain, levels=levels, cmap=cmap,
                             norm=norm, transform=ccrs.PlateCarree())
        ax.set_title(experiment)
    observed = accumulated_precipitation()
    artist = axes.ravel()[5].scatter(
        observed.longitude, observed.latitude, c=observed.precipitation_mm,
        s=4, cmap=cmap, norm=norm, transform=ccrs.PlateCarree(),
    )
    axes.ravel()[5].set_title("Observations")
    for ax in axes.ravel():
        ax.coastlines(linewidth=0.45)
        ax.set_extent((111, 115.2, 21, 25))
    fig.colorbar(artist, ax=axes, orientation="horizontal", fraction=0.05,
                 pad=0.08, label="Accumulated precipitation (mm)")
    save_figure(fig, "figure03_accumulated_precipitation")
