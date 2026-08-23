"""Reproduce Fig. S1: 850 hPa thermodynamics and 925 hPa winds."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset
from wrf import getvar, interplevel, latlon_coords, to_np

from common import apply_manuscript_style, save_figure, select_wrf_file, wrf_files
from config import BACKGROUND_TIMES_UTC, experiment_dir


if __name__ == "__main__":
    apply_manuscript_style()
    paths = wrf_files(experiment_dir("AVE"), "d03")
    fig, axes = plt.subplots(2, 4, figsize=(10.0, 5.4),
                             subplot_kw={"projection": ccrs.PlateCarree()})
    upper_artist = lower_artist = None
    for column, target in enumerate(BACKGROUND_TIMES_UTC):
        path = select_wrf_file(paths, target)
        with Dataset(path) as dataset:
            pressure = getvar(dataset, "pressure")
            theta_e = interplevel(getvar(dataset, "eth"), pressure, 850)
            height = interplevel(getvar(dataset, "z"), pressure, 850)
            u850 = interplevel(getvar(dataset, "ua"), pressure, 850)
            v850 = interplevel(getvar(dataset, "va"), pressure, 850)
            u925 = interplevel(getvar(dataset, "ua"), pressure, 925)
            v925 = interplevel(getvar(dataset, "va"), pressure, 925)
            latitude, longitude = latlon_coords(theta_e)
        lat, lon = to_np(latitude), to_np(longitude)
        upper = axes[0, column]
        upper_artist = upper.contourf(lon, lat, to_np(theta_e), levels=np.arange(325, 365, 4), cmap="YlOrBr")
        upper.contour(lon, lat, to_np(height), levels=np.arange(0, 10000, 20), colors="yellow", linewidths=0.5)
        upper.barbs(lon[::20, ::20], lat[::20, ::20], to_np(u850)[::20, ::20], to_np(v850)[::20, ::20], length=3)
        lower = axes[1, column]
        wind_speed = np.hypot(to_np(u925), to_np(v925))
        lower_artist = lower.contourf(lon, lat, wind_speed, levels=np.arange(0, 25, 2), cmap="BuGn")
        lower.barbs(lon[::20, ::20], lat[::20, ::20], to_np(u925)[::20, ::20], to_np(v925)[::20, ::20], length=3)
        for row, axis in enumerate((upper, lower)):
            axis.coastlines(linewidth=0.45)
            axis.set_extent((107, 117, 18, 27.4))
            axis.set_title(f"({chr(97 + row * 4 + column)}) {target:%d %H:%M UTC}", loc="left", fontsize=8)
    fig.colorbar(upper_artist, ax=axes[0], orientation="horizontal", fraction=0.05, pad=0.06,
                 label="850 hPa pseudoequivalent potential temperature (K)")
    fig.colorbar(lower_artist, ax=axes[1], orientation="horizontal", fraction=0.05, pad=0.06,
                 label="925 hPa wind speed (m s$^{-1}$)")
    save_figure(fig, "supplement_figure_s01_background_fields")
