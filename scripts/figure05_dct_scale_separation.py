"""Reproduce Fig. 5: AVE 2-D DCT decomposition at 02:00 UTC 11 May."""
from __future__ import annotations

import sys
from datetime import datetime, timedelta
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset

from common import apply_manuscript_style, save_figure, select_wrf_file, wrf_files
from config import DCT_BOX, experiment_dir
from scale_separation import column_hydrometeor_mass, decompose


TARGET_TIME = datetime(2022, 5, 11, 2)


if __name__ == "__main__":
    apply_manuscript_style()
    paths = wrf_files(experiment_dir("AVE"), "d03")
    current = select_wrf_file(paths, TARGET_TIME)
    previous = select_wrf_file(paths, TARGET_TIME - timedelta(minutes=20))
    y0, y1, x0, x1 = DCT_BOX
    with Dataset(current) as dataset, Dataset(previous) as prior:
        field = column_hydrometeor_mass(dataset, slice(y0, y1), slice(x0, x1))
        latitude = np.asarray(dataset["XLAT"][0, y0:y1, x0:x1])
        longitude = np.asarray(dataset["XLONG"][0, y0:y1, x0:x1])
        rain = (
            np.asarray(dataset["RAINNC"][0, y0:y1, x0:x1])
            + np.asarray(dataset["RAINC"][0, y0:y1, x0:x1])
            - np.asarray(prior["RAINNC"][0, y0:y1, x0:x1])
            - np.asarray(prior["RAINC"][0, y0:y1, x0:x1])
        )
    separated = decompose(field)
    fields = (separated.original, separated.system, separated.intermediate, separated.convective)
    titles = ("(a) Original", "(b) System (>150 km)",
              "(c) Intermediate (50-150 km)", "(d) Convective (<50 km)")
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.5),
                             subplot_kw={"projection": ccrs.PlateCarree()})
    artist = None
    limit = max(abs(np.nanpercentile(item, (1, 99))).max() for item in fields[1:])
    for index, (ax, values, title) in enumerate(zip(axes.ravel(), fields, titles)):
        levels = np.linspace(0, np.nanpercentile(values, 99), 17) if index == 0 else np.linspace(-limit, limit, 21)
        artist = ax.contourf(longitude, latitude, values, levels=levels,
                             cmap="Reds" if index == 0 else "RdBu_r", extend="both")
        ax.contour(longitude, latitude, rain, levels=(10, 20), colors="green",
                   linewidths=(0.8, 0.8), linestyles=("-", "--"))
        ax.coastlines(linewidth=0.45)
        ax.set_title(title, loc="left")
    fig.colorbar(artist, ax=axes, orientation="horizontal", fraction=0.05,
                 pad=0.08, label="Column-integrated hydrometeor mass (kg m$^{-2}$)")
    save_figure(fig, "figure05_dct_scale_separation")
