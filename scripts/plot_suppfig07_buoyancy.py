"""Plot Supplementary Figure 7 only from its processed CSV."""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import read_csv, save_figure
from config import EXPERIMENTS


if __name__ == "__main__":
    data = read_csv("suppfig07_buoyancy.csv")
    components = ("temperature", "water_vapor", "hydrometeor_loading")
    labels = ("temperature", "water vapor", "hydrometeor loading")
    changes = tuple(experiment for experiment in EXPERIMENTS if experiment != "MIN")
    fig, axes = plt.subplots(2, 2, figsize=(8.4, 5.8), sharey="row")
    for row_index, band in enumerate(("below_5_km", "above_5_km")):
        for col_index, stage in enumerate(("development", "adjustment")):
            ax = axes[row_index, col_index]
            subset = data[(data.height_band == band) & (data.stage == stage)]
            x = np.arange(len(changes))
            width = 0.22
            for component_index, component in enumerate(components):
                vals = [subset[(subset.experiment == experiment) & (subset.component == component)].difference_from_min_m_s2.iloc[0] for experiment in changes]
                ax.bar(x + (component_index - 1) * width, vals, width=width, label=labels[component_index])
            total = [subset[(subset.experiment == experiment) & (subset.component == "total_buoyancy")].difference_from_min_m_s2.iloc[0] for experiment in changes]
            ax.plot(x, total, color="black", marker="o", linewidth=1.1, label="total buoyancy")
            ax.axhline(0, color="black", linewidth=0.55)
            ax.set_xticks(x, changes)
            ax.grid(axis="y", alpha=0.2)
            if row_index == 0:
                ax.set_title(stage)
            if col_index == 0:
                ax.set_ylabel(f"{band.replace('_', ' ')}\nDifference (m s$^{{-2}}$)")
    axes[0, 1].legend(loc="center left", bbox_to_anchor=(1.02, 0.5), fontsize=8, frameon=False)
    fig.suptitle("Supplementary Figure 7. Buoyancy-component differences relative to MIN", fontsize=11)
    fig.tight_layout(rect=(0, 0, 0.82, 0.96))
    save_figure(fig, "suppfig07_buoyancy")
