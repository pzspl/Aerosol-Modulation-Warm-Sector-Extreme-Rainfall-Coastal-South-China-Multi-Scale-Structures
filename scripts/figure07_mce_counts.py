"""Reproduce Fig. 7: stage-mean MCE numbers by area class."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np

from common import apply_manuscript_style, save_figure
from config import EXPERIMENTS, EXPERIMENT_COLORS, MCE_WINDOWS
from mce_analysis import all_stage_counts


AREA_ORDER = ("small", "medium", "large", "total")
AREA_TITLES = ("<250 km$^2$", "250-500 km$^2$", "500-1000 km$^2$", "Total")


if __name__ == "__main__":
    apply_manuscript_style()
    data = all_stage_counts()
    fig, axes = plt.subplots(5, 4, figsize=(6.4, 8.5), sharey=True)
    x = np.arange(len(EXPERIMENTS))
    for row, stage in enumerate(MCE_WINDOWS):
        for column, (area_class, title) in enumerate(zip(AREA_ORDER, AREA_TITLES)):
            ax = axes[row, column]
            selected = data[(data.stage == stage) & (data.area_class == area_class)]
            values = selected.set_index("experiment").reindex(EXPERIMENTS).mean_mce_count
            bars = ax.bar(x, values, color=[EXPERIMENT_COLORS[item] for item in EXPERIMENTS],
                          edgecolor="black", linewidth=0.6)
            for bar, value in zip(bars, values):
                if value > 0:
                    ax.text(bar.get_x() + bar.get_width() / 2, value, f"{value:.2f}",
                            ha="center", va="bottom", fontsize=6)
            if row == 0:
                ax.set_title(title)
            if column == 0:
                ax.set_ylabel(stage.capitalize())
            ax.set_xticks(x, EXPERIMENTS if row == 4 else ())
    fig.supxlabel("Experiment")
    fig.supylabel("Mean number of MCEs")
    fig.tight_layout()
    save_figure(fig, "figure07_mce_counts")
