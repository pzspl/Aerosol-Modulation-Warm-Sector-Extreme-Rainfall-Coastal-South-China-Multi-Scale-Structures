"""Plot Figure 8 only from its long-form gridded CSV."""
from __future__ import annotations

import sys
from pathlib import Path

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import read_csv, save_figure
from config import EXPERIMENTS


if __name__ == "__main__":
    data = read_csv("fig08_convective_psd.csv")
    fig, axes = plt.subplots(5, 2, figsize=(9, 15), subplot_kw={"projection": ccrs.PlateCarree()})
    levels = np.arange(0, 501, 50)
    mappable = None
    for row_index, experiment in enumerate(EXPERIMENTS):
        for col_index, stage in enumerate(("development", "adjustment")):
            ax = axes[row_index, col_index]
            frame = data[(data.experiment == experiment) & (data.stage == stage)].sort_values(["y_index", "x_index"])
            ny = int(frame.y_index.max()) + 1
            nx = int(frame.x_index.max()) + 1
            lat = frame.latitude.to_numpy().reshape(ny, nx)
            lon = frame.longitude.to_numpy().reshape(ny, nx)
            psd = frame.convective_psd_kg2_m4.to_numpy().reshape(ny, nx)
            precipitation = frame.stage_precipitation_mm.to_numpy().reshape(ny, nx)
            core = frame.is_representative_core.to_numpy().reshape(ny, nx)
            mappable = ax.contourf(lon, lat, psd, levels=levels, cmap="afmhot_r", extend="max", transform=ccrs.PlateCarree())
            ax.contour(lon, lat, precipitation, levels=[100], colors="green", linewidths=0.8, transform=ccrs.PlateCarree())
            ax.contour(lon, lat, core.astype(int), levels=[0.5], colors="blue", linewidths=0.9, transform=ccrs.PlateCarree())
            ax.coastlines(linewidth=0.45)
            ax.set_extent((112.299, 113.801, 21.37, 22.60))
            ax.set_title(f"{experiment} - {stage}", fontsize=8)
    fig.colorbar(mappable, ax=axes, orientation="horizontal", fraction=0.035, pad=0.04, label="Total convective-scale PSD (kg2 m-4)")
    fig.suptitle("Figure 8. Convective-scale hydrometeor PSD and representative cores", fontsize=11)
    fig.tight_layout(rect=(0, 0.04, 1, 0.97))
    save_figure(fig, "fig08_convective_psd")
