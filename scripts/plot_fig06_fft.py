"""Plot the latest 8-6 Figure 6 FFT curves from CSV."""
from __future__ import annotations

import sys
from datetime import timedelta
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.transforms import Bbox
from matplotlib.ticker import FormatStrFormatter

from common import read_csv
from config import FIGURE_DIR


EXPERIMENTS = ["MIN", "025", "AVE", "075", "MAX"]
COLORS = ["#f6e61f", "#72d054", "#23a684", "#2b758e", "#414187"]
SCALES = ["low", "mid", "high"]


if __name__ == "__main__":
    data = read_csv("fig06_fft_spectral_power.csv")
    data["time_utc"] = pd.to_datetime(data.time_utc, format="mixed")
    plt.rcParams.update({"font.family": "Arial", "axes.unicode_minus": False})
    fig = plt.figure(figsize=(9 / 2.54, 14 / 2.54), dpi=300)
    shadow_regions = [
        (pd.Timestamp("2022-05-10 21:00"), pd.Timestamp("2022-05-11 05:00"), "#f08080"),
        (pd.Timestamp("2022-05-11 05:00"), pd.Timestamp("2022-05-11 12:00"), "#8080e8"),
    ]
    for panel, scale in enumerate(SCALES):
        ax = fig.add_subplot(3, 1, panel + 1)
        for start, end, color in shadow_regions:
            ax.axvspan(start, end, color=color, alpha=0.12, linewidth=0, zorder=0)
        ax.axvline(pd.Timestamp("2022-05-11 05:00"), color="gray", linewidth=0.8,
                   alpha=0.85, zorder=1)
        for experiment, color in zip(EXPERIMENTS, COLORS):
            frame = data[(data.scale == scale) & (data.experiment == experiment)].sort_values("time_utc")
            values = frame["diagnostic_amplitude_kg_m-2"].to_numpy(float)
            window = 3
            smoothed = np.convolve(values, np.ones(window) / window, mode="valid")
            times = frame.time_utc.iloc[window // 2:len(frame) - window // 2]
            ax.plot(times, smoothed, label=experiment, linewidth=2, color=color)
        ax.text(0.95, 0.95, f"({chr(ord('a') + panel)})", transform=ax.transAxes,
                fontsize=9, va="top", ha="right", bbox={"boxstyle": "round,pad=0.3",
                "facecolor": "white", "alpha": 0.8, "edgecolor": "none"})
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.xaxis.set_major_locator(mdates.HourLocator(interval=4))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%d:%H"))
        if panel < 2:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("Time(Day:Hour)", fontsize=9)
        ax.tick_params(axis="both", direction="out", length=3, width=1, labelsize=9)
        if panel == 1:
            ax.set_ylabel("Filtered hydrometeor mass (kg m$^{-2}$)", fontsize=9)
        ax.legend(fontsize=9, labelspacing=0.2, edgecolor="none", handlelength=1.0,
                  facecolor="none", loc="upper right", bbox_to_anchor=(0.27, 1.05))
    fig.align_ylabels()
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    tight_bbox = fig.get_tightbbox(fig.canvas.get_renderer())
    fixed_width_bbox = Bbox.from_extents(
        0,
        tight_bbox.y0 - 0.02,
        9 / 2.54,
        tight_bbox.y1 + 0.02,
    )
    for suffix in ("png", "pdf"):
        fig.savefig(FIGURE_DIR / f"fig06_fft_spectral_power.{suffix}", dpi=300,
                    bbox_inches=fixed_width_bbox, pad_inches=0, facecolor="white")
    plt.close(fig)
