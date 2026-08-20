"""Plot Supplementary Figure 6 only from its processed CSV."""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import read_csv, save_figure
from config import COLORS, EXPERIMENTS


ROWS = (
    ("droplet_diameter_um", "Mean cloud-droplet diameter (um)"),
    ("relative_supersaturation_percent", "Relative supersaturation (%)"),
    ("cloud_droplet_number_kg-1", "Cloud-droplet number (kg-1)"),
)
COLUMNS = (("evaporation_region", "S > 0"), ("condensation_region", "S < 0"))


if __name__ == "__main__":
    data = read_csv("suppfig06_cloud_microphysics.csv")
    stages = ("development", "adjustment")
    fig, axes = plt.subplots(3, 2, figsize=(8.3, 8.0))
    x = np.arange(len(stages))
    width = 0.14
    for row_index, (variable, ylabel) in enumerate(ROWS):
        for col_index, (region, title) in enumerate(COLUMNS):
            ax = axes[row_index, col_index]
            subset = data[(data.variable == variable) & (data.region == region)]
            for experiment_index, experiment in enumerate(EXPERIMENTS):
                mean = [subset[(subset.stage == stage) & (subset.experiment == experiment) & (subset.statistic == "mean")].value.iloc[0] for stage in stages]
                p20 = [subset[(subset.stage == stage) & (subset.experiment == experiment) & (subset.statistic == "p20")].value.iloc[0] for stage in stages]
                p80 = [subset[(subset.stage == stage) & (subset.experiment == experiment) & (subset.statistic == "p80")].value.iloc[0] for stage in stages]
                position = x + (experiment_index - 2) * width
                ax.bar(position, mean, width=width, color=COLORS[experiment_index], label=experiment)
                # A skewed temporal distribution can put its arithmetic mean
                # outside the 20th-80th percentile interval.  Draw whichever
                # side of that interval is meaningful instead of passing a
                # negative error length to matplotlib.
                lower = np.maximum(np.asarray(mean) - np.asarray(p20), 0.0)
                upper = np.maximum(np.asarray(p80) - np.asarray(mean), 0.0)
                ax.errorbar(position, mean, yerr=[lower, upper], fmt="none", ecolor="black", capsize=2, linewidth=0.7)
            ax.set_xticks(x, stages)
            ax.grid(axis="y", alpha=0.2)
            if col_index == 0:
                ax.set_ylabel(ylabel)
            if row_index == 0:
                ax.set_title(title)
    axes[0, 1].legend(loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False, fontsize=8)
    fig.suptitle("Supplementary Figure 6. Cloud microphysical statistics", fontsize=11)
    fig.tight_layout(rect=(0, 0, 0.88, 0.96))
    save_figure(fig, "suppfig06_cloud_microphysics")
