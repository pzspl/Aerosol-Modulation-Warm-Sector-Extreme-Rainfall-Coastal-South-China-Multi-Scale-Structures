"""Reproduce Fig. 1: three WRF domains and terrain-height distribution."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
from netCDF4 import Dataset

from common import apply_manuscript_style, save_figure
from config import GEO_ROOT


def domain(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    with Dataset(path) as dataset:
        latitude = np.asarray(dataset["XLAT_M"][0])
        longitude = np.asarray(dataset["XLONG_M"][0])
        terrain = np.asarray(dataset["HGT_M"][0])
    return latitude, longitude, terrain


def add_domain_box(ax, latitude, longitude, label, color):
    west, east = float(longitude.min()), float(longitude.max())
    south, north = float(latitude.min()), float(latitude.max())
    ax.add_patch(
        patches.Rectangle(
            (west, south), east - west, north - south, fill=False,
            edgecolor=color, linewidth=1.2, transform=ccrs.PlateCarree(),
        )
    )
    ax.text(west + 0.1, north - 0.4, label, color=color, weight="bold",
            transform=ccrs.PlateCarree())


if __name__ == "__main__":
    apply_manuscript_style()
    d01 = domain(GEO_ROOT / "geo_em.d01.nc")
    d02 = domain(GEO_ROOT / "geo_em.d02.nc")
    d03 = domain(GEO_ROOT / "geo_em.d03.nc")
    fig, ax = plt.subplots(figsize=(7.2, 6.2), subplot_kw={"projection": ccrs.PlateCarree()})
    levels = np.arange(0, 5001, 250)
    terrain = ax.contourf(d01[1], d01[0], d01[2], levels=levels, cmap="terrain",
                          extend="max", transform=ccrs.PlateCarree())
    ax.coastlines(linewidth=0.6)
    add_domain_box(ax, d01[0], d01[1], "d01", "#c51b8a")
    add_domain_box(ax, d02[0], d02[1], "d02", "#d7301f")
    add_domain_box(ax, d03[0], d03[1], "d03", "#238b45")
    ax.set_extent((float(d01[1].min()), float(d01[1].max()),
                   float(d01[0].min()), float(d01[0].max())))
    fig.colorbar(terrain, ax=ax, orientation="horizontal", pad=0.05,
                 label="Terrain height (m)")
    save_figure(fig, "figure01_domains_and_terrain")
