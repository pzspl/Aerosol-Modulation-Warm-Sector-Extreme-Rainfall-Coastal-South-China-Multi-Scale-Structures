"""Reproduce Fig. 2: NWFA surface fluxes and vertical number profiles."""
from __future__ import annotations

import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset
from wrf import getvar

from common import apply_manuscript_style, save_figure, select_wrf_file, wrf_files
from config import EXPERIMENTS, EXPERIMENT_COLORS, experiment_dir


INITIAL_FIELD_TIME = datetime(2022, 5, 9, 13)


if __name__ == "__main__":
    apply_manuscript_style()
    fig = plt.figure(figsize=(8.2, 6.4))
    surface_artist = None
    profiles = []
    for panel, experiment in enumerate(EXPERIMENTS):
        path = select_wrf_file(wrf_files(experiment_dir(experiment), "d02"), INITIAL_FIELD_TIME)
        with Dataset(path) as dataset:
            surface_flux = np.asarray(dataset["QNWFA2D"][0], dtype=float) / 1.0e6
            number_mixing_ratio = np.asarray(dataset["QNWFA"][0], dtype=float) / 1.0e6
            height_km = np.asarray(getvar(dataset, "z"), dtype=float) / 1000.0
            latitude = np.asarray(dataset["XLAT"][0])
            longitude = np.asarray(dataset["XLONG"][0])
        profiles.append((number_mixing_ratio.mean(axis=(1, 2)), height_km.mean(axis=(1, 2))))
        ax = fig.add_subplot(2, 3, panel + 1, projection=ccrs.PlateCarree())
        surface_artist = ax.contourf(longitude, latitude, surface_flux,
                                     levels=np.arange(0, 3.01, 0.2), cmap="RdYlBu_r")
        ax.coastlines(linewidth=0.45)
        ax.set_extent((111, 115.2, 21, 25))
        ax.set_title(f"({chr(97 + panel)}) {experiment}", loc="left")

    profile_ax = fig.add_subplot(2, 3, 6)
    for experiment, (number, height) in zip(EXPERIMENTS, profiles):
        profile_ax.plot(number, height, label=experiment,
                        color=EXPERIMENT_COLORS[experiment], linewidth=1.8)
    profile_ax.set(xlabel="NWFA number mixing ratio ($10^6$ kg$^{-1}$)",
                   ylabel="Height (km)", ylim=(0, 20))
    profile_ax.legend(frameon=False, fontsize=8)
    fig.colorbar(surface_artist, ax=fig.axes[:5], orientation="horizontal", fraction=0.04,
                 pad=0.07, label="Surface NWFA number flux ($10^6$ kg$^{-1}$ s$^{-1}$)")
    fig.subplots_adjust(wspace=0.18, hspace=0.22, bottom=0.16)
    save_figure(fig, "figure02_aerosol_initial_fields")
