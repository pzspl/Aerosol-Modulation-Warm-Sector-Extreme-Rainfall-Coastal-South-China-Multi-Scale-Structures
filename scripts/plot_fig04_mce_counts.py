"""Plot Figure 4 using the latest 8-6 stage-comparison layout."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import matplotlib.pyplot as plt
import numpy as np
from common import read_csv
from config import COLORS, EXPERIMENTS, FIGURE_DIR

STAGES = [
    ("initiation", "19-22"),
    ("development", "22-01"),
    ("peak", "01-04"),
    ("maintenance", "04-08"),
    ("decay", "08-12"),
]
AREA_ORDER = ["total", "small", "medium", "large"]
AREA_TITLES = ["Total", "<250 km$^2$", "250-500 km$^2$", "500-1000 km$^2$"]

if __name__ == "__main__":
    data = read_csv("fig04_mce_counts.csv")
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Microsoft YaHei", "DejaVu Sans"],
        "font.size": 9,
        "axes.titlesize": 9,
        "axes.labelsize": 9,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "axes.linewidth": 1.0,
        "xtick.major.width": 1.0,
        "ytick.major.width": 1.0,
    })
    fig, axes = plt.subplots(5, 4, figsize=(15.8 / 2.54, 10.3 / 2.54), dpi=300)
    x = np.arange(len(EXPERIMENTS))
    for row, (stage, period_label) in enumerate(STAGES):
        for col, (area_class, title) in enumerate(zip(AREA_ORDER, AREA_TITLES)):
            ax = axes[row, col]
            frame = data[(data.stage == stage) & (data.area_class == area_class)]
            values = (frame.set_index("experiment").reindex(EXPERIMENTS)["mean_mce_count"]
                      .fillna(0.0).to_numpy(float))
            bars = ax.bar(x, values, width=0.62, color=list(COLORS),
                          edgecolor="black", linewidth=0.8, alpha=0.90)
            ax.set_ylim(0, 10.8)
            ax.set_yticks([0, 5, 10])
            ax.set_xticks(x)
            ax.set_xticklabels(EXPERIMENTS if row == 4 else [])
            ax.tick_params(axis="x", pad=1.5)
            ax.tick_params(axis="y", pad=1.5)
            if row == 0:
                ax.set_title(title, pad=4)
            if col == 0:
                ax.set_ylabel(period_label, rotation=90, labelpad=3, fontsize=8)
            else:
                ax.tick_params(labelleft=False)
            for bar, value in zip(bars, values):
                if value > 0.05:
                    ax.text(bar.get_x() + bar.get_width() / 2, value + 0.10,
                            f"{value:.2f}", ha="center", va="bottom",
                            fontsize=6, fontweight="bold")
    fig.supylabel("Average Number", x=0.014, fontsize=9)
    fig.supxlabel("Experiment Group", y=0.025, fontsize=9)
    fig.subplots_adjust(left=0.092, right=0.990, top=0.950, bottom=0.115,
                        wspace=0.085, hspace=0.105)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURE_DIR / "fig04_mce_counts.png", dpi=300, facecolor="white")
    fig.savefig(FIGURE_DIR / "fig04_mce_counts.pdf", dpi=300, facecolor="white")
    plt.close(fig)
