"""Reproduce Fig. S11: convective-scale power and selected 10 km cores."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset

from common import apply_manuscript_style, save_figure, select_wrf_file, wrf_files, wrf_time
from config import CONVECTIVE_CORE_BOXES, EXPERIMENTS, PAPER_WINDOWS, experiment_dir
from scale_separation import column_hydrometeor_mass, decompose


def stage_fields(experiment, stage, start, end):
    paths = wrf_files(experiment_dir(experiment), "d03")
    selected = [path for path in paths if start <= wrf_time(path) < end]
    power = None
    latitude = longitude = None
    for path in selected:
        with Dataset(path) as dataset:
            field = column_hydrometeor_mass(dataset)
            if latitude is None:
                latitude = np.asarray(dataset["XLAT"][0])
                longitude = np.asarray(dataset["XLONG"][0])
        component = decompose(field).convective
        power = component**2 if power is None else power + component**2
    first = select_wrf_file(paths, start)
    last = select_wrf_file(paths, end)
    with Dataset(first) as ds0, Dataset(last) as ds1:
        precipitation = (np.asarray(ds1["RAINNC"][0]) + np.asarray(ds1["RAINC"][0])
                         - np.asarray(ds0["RAINNC"][0]) - np.asarray(ds0["RAINC"][0]))
    return latitude, longitude, power, precipitation


if __name__ == "__main__":
    apply_manuscript_style()
    fig, axes = plt.subplots(5, 2, figsize=(7.4, 11.0),
                             subplot_kw={"projection": ccrs.PlateCarree()})
    artist = None
    for row, experiment in enumerate(EXPERIMENTS):
        for column, (stage, (start, end)) in enumerate(PAPER_WINDOWS.items()):
            latitude, longitude, power, rain = stage_fields(experiment, stage, start, end)
            axis = axes[row, column]
            artist = axis.contourf(longitude, latitude, power, levels=np.arange(0, 501, 50),
                                   cmap="afmhot_r", extend="max")
            axis.contour(longitude, latitude, rain, levels=(100,), colors="green", linewidths=0.8)
            y0, y1, x0, x1 = CONVECTIVE_CORE_BOXES[stage][experiment]
            axis.plot([longitude[y0, x0], longitude[y0, x1 - 1], longitude[y1 - 1, x1 - 1],
                       longitude[y1 - 1, x0], longitude[y0, x0]],
                      [latitude[y0, x0], latitude[y0, x1 - 1], latitude[y1 - 1, x1 - 1],
                       latitude[y1 - 1, x0], latitude[y0, x0]], color="blue", linewidth=0.9)
            axis.coastlines(linewidth=0.45)
            axis.set_extent((112.299, 113.801, 21.37, 22.60))
            axis.set_title(f"{experiment} - {stage}")
    fig.colorbar(artist, ax=axes, orientation="horizontal", fraction=0.035, pad=0.04,
                 label="Accumulated convective-scale power (kg$^2$ m$^{-4}$)")
    save_figure(fig, "supplement_figure_s11_convective_psd")
