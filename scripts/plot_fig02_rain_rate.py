"""Plot paper Figure 2 exclusively from fig02_rain_rate.csv."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import pandas as pd

from common import read_csv
from config import COLORS, EXPERIMENTS, FIGURE_DIR


if __name__ == "__main__":
    data = read_csv("fig02_rain_rate.csv")
    data["time_utc"] = pd.to_datetime(data.time_utc, format="mixed")
    fig, ax = plt.subplots(figsize=(14 / 2.54, 6 / 2.54), dpi=300)
    ax.axvspan(pd.Timestamp("2022-05-10T21:00"), pd.Timestamp("2022-05-11T05:00"),
               color="#d95f02", alpha=0.10)
    ax.axvspan(pd.Timestamp("2022-05-11T05:00"), pd.Timestamp("2022-05-11T12:00"),
               color="#1b9e77", alpha=0.10)
    for experiment, color in zip(EXPERIMENTS, COLORS):
        frame = data[data.experiment == experiment]
        ax.plot(frame.time_utc, frame["rain_rate_mm_h-1"], label=experiment, color=color, linewidth=1.8)
    observed = data[data.experiment == "OBS"]
    if not observed.empty:
        ax.plot(observed.time_utc, observed["rain_rate_mm_h-1"], label="OBS",
                color="#3e0c4b", linewidth=2.0, zorder=5)
    ax.xaxis.set_major_locator(mdates.HourLocator(interval=6))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d:%H"))
    ax.set_ylim(-0.1, 10.5)
    ax.set_xlim(data.time_utc.min(), data.time_utc.max())
    ax.set(xlabel="Time(Day:Hour)", ylabel="Rainrate(mm h$^{-1}$)")
    ax.tick_params(axis="both", direction="out", length=3, width=1, labelsize=10)
    ax.legend(fontsize=10, labelspacing=0.2, edgecolor="none", handlelength=1.0,
              facecolor="none", loc="upper right", bbox_to_anchor=(0.27, 1.05))
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURE_DIR / "fig02_rain_rate.png", dpi=300, bbox_inches="tight",
                pad_inches=0.02, facecolor="white")
    fig.savefig(FIGURE_DIR / "fig02_rain_rate.pdf", dpi=300, bbox_inches="tight",
                pad_inches=0.02, facecolor="white")
    plt.close(fig)
