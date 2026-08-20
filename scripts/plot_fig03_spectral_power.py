"""Plot paper Figure 3 from the DCT spectral-power CSV."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import pandas as pd
from common import read_csv, save_figure
from config import COLORS, EXPERIMENTS

if __name__ == "__main__":
    data = read_csv("fig03_spectral_power.csv")
    data["time_utc"] = pd.to_datetime(data.time_utc)
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 6.4), sharex=True)
    for ax, scale in zip(axes, ("system", "intermediate", "convective")):
        for experiment, color in zip(EXPERIMENTS, COLORS):
            frame = data[(data.scale == scale) & (data.experiment == experiment)]
            ax.plot(frame.time_utc, frame.spectral_power_kg2_m-4, color=color, label=experiment)
        ax.axvspan(pd.Timestamp("2022-05-10T21:00"), pd.Timestamp("2022-05-11T05:00"), color="#d95f02", alpha=.1)
        ax.axvspan(pd.Timestamp("2022-05-11T05:00"), pd.Timestamp("2022-05-11T12:00"), color="#1b9e77", alpha=.1)
        ax.set_ylabel(f"{scale}\npower")
        ax.grid(alpha=.2)
    axes[-1].xaxis.set_major_locator(mdates.HourLocator(interval=4))
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%d:%H"))
    axes[0].legend(ncol=5, frameon=False, fontsize=8)
    save_figure(fig, "fig03_spectral_power")
