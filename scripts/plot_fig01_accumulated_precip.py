"""Plot paper Figure 1 exclusively from fig01_accumulated_precip.csv."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import BoundaryNorm, ListedColormap

from common import read_csv, save_figure
from config import EXPERIMENTS


if __name__ == "__main__":
    data = read_csv("fig01_accumulated_precip.csv")
    levels = [0, 1, 10, 25, 50, 100, 250, 5000]
    cmap = ListedColormap(["#ffffff", "#edfac2", "#99f0b2", "#53bd9f",
                           "#3296b4", "#0570b0", "#0a1f96"])
    norm = BoundaryNorm(levels, cmap.N)
    fig, axes = plt.subplots(2, 3, figsize=(8.0, 5.3), subplot_kw={"projection": ccrs.PlateCarree()})
    mappable = None
    for ax, label in zip(axes.ravel(), (*EXPERIMENTS, "OBS")):
        frame = data[data.experiment == label]
        if label == "OBS":
            mappable = ax.scatter(frame.longitude, frame.latitude, c=frame.precipitation_mm,
                                  s=4, cmap=cmap, norm=norm, transform=ccrs.PlateCarree())
        else:
            ny = int(frame.y_index.max()) + 1
            nx = int(frame.x_index.max()) + 1
            lon = frame.longitude.to_numpy().reshape(ny, nx)
            lat = frame.latitude.to_numpy().reshape(ny, nx)
            rain = frame.precipitation_mm.to_numpy().reshape(ny, nx)
            mappable = ax.contourf(lon, lat, rain, levels=levels, cmap=cmap, norm=norm,
                                   transform=ccrs.PlateCarree())
        ax.coastlines(linewidth=0.5)
        ax.set_extent((111, 115.2, 21, 25))
        ax.set_title(label, fontsize=9)
    fig.colorbar(mappable, ax=axes, orientation="horizontal", fraction=0.05, pad=0.08,
                 label="Accumulated precipitation (mm)")
    save_figure(fig, "fig01_accumulated_precip")
