"""Reproduce Fig. S2: MCE centroid tracks with lifetimes exceeding 1 h."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np

from common import apply_manuscript_style, save_figure
from config import DIAGNOSTIC_INTERVAL_MINUTES, EXPERIMENTS
from mce_analysis import load_mce_sequence


if __name__ == "__main__":
    apply_manuscript_style()
    fig, axes = plt.subplots(3, 2, figsize=(7.4, 9.0),
                             subplot_kw={"projection": ccrs.PlateCarree()})
    axes = axes.ravel()
    scatter = None
    for panel, experiment in enumerate(EXPERIMENTS):
        sequence = load_mce_sequence(experiment)
        ax = axes[panel]
        for track in sequence.tracks:
            if track["duration_minutes"] <= 60:
                continue
            row = np.asarray([node["centroid"][0] for node in track["nodes"]]).round().astype(int)
            column = np.asarray([node["centroid"][1] for node in track["nodes"]]).round().astype(int)
            latitude = sequence.latitude[row, column]
            longitude = sequence.longitude[row, column]
            elapsed = np.asarray([node["time_index"] for node in track["nodes"]]) * DIAGNOSTIC_INTERVAL_MINUTES
            ax.plot(longitude, latitude, linewidth=0.8, alpha=0.8)
            scatter = ax.scatter(longitude, latitude, c=elapsed, cmap="viridis", s=10,
                                 edgecolor="black", linewidth=0.2)
            ax.text(longitude[0], latitude[0], str(track["track_id"]), fontsize=6)
        ax.coastlines(linewidth=0.45)
        ax.set_extent((112.1, 114.0, 21.58, 22.9))
        ax.set_title(f"({chr(97 + panel)}) {experiment}", loc="left")
    axes[-1].axis("off")
    fig.colorbar(scatter, ax=axes[:5], orientation="horizontal", fraction=0.04,
                 pad=0.05, label="Time since 18:00 UTC 10 May (min)")
    save_figure(fig, "supplement_figure_s02_mce_tracks")
