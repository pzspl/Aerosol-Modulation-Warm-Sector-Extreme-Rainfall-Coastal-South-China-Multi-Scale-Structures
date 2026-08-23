"""Shared WRF composite-reflectivity renderer for Figs. S3-S7."""
from __future__ import annotations

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset
from wrf import getvar, latlon_coords, to_np

from common import apply_manuscript_style, save_figure, select_wrf_file, wrf_files
from config import REFLECTIVITY_TIMES_UTC, experiment_dir


def render_reflectivity_figure(experiment: str, supplement_number: int):
    """Render six manuscript times for one aerosol experiment."""
    apply_manuscript_style()
    paths = wrf_files(experiment_dir(experiment), "d03")
    fig, axes = plt.subplots(2, 3, figsize=(9.3, 5.8),
                             subplot_kw={"projection": ccrs.PlateCarree()})
    artist = None
    for panel, (axis, target) in enumerate(zip(axes.ravel(), REFLECTIVITY_TIMES_UTC)):
        path = select_wrf_file(paths, target)
        with Dataset(path) as dataset:
            reflectivity = getvar(dataset, "mdbz")
            latitude, longitude = latlon_coords(reflectivity)
        artist = axis.contourf(to_np(longitude), to_np(latitude), to_np(reflectivity),
                               levels=np.arange(0, 71, 10), cmap="turbo")
        axis.coastlines(linewidth=0.45)
        axis.set_extent((111, 114.7, 21.7, 24.3))
        axis.set_title(f"({chr(97 + panel)}) {target:%H:%M UTC %d %b}", loc="left", fontsize=8)
    fig.colorbar(artist, ax=axes, orientation="horizontal", fraction=0.05,
                 pad=0.07, label="Simulated maximum composite reflectivity (dBZ)")
    return save_figure(fig, f"supplement_figure_s{supplement_number:02d}_{experiment.lower()}_reflectivity")
