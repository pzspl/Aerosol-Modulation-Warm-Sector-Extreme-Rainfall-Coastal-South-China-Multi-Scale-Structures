"""Reproduce Fig. S10 from the manuscript's versioned process-rate input."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import apply_manuscript_style, save_figure
from config import EXPERIMENT_COLORS, FIGURE_S10_REFERENCE


PERIODS = ("Period 1 21:00-05:00", "Period 2 05:00-12:00")
GROUPS = {
    "Warm rain": ("VCD+", "VCD-", "REV+", "WAU", "RCW"),
    "Snow": ("SDE+", "SDE-", "SCW-S", "RCS-S", "SML"),
    "Graupel": ("GCW", "SCW-G", "RCI-G", "RCS-G", "RCG", "GML"),
}
CASES = ("025", "AVE", "075", "MAX")


if __name__ == "__main__":
    apply_manuscript_style()
    data = pd.read_csv(FIGURE_S10_REFERENCE)
    fig, axes = plt.subplots(2, 3, figsize=(7.6, 5.3))
    for row, period in enumerate(PERIODS):
        for column, (group, processes) in enumerate(GROUPS.items()):
            axis = axes[row, column]
            subset = data[(data.period == period) & (data.group == group)]
            x = np.arange(len(processes))
            width = 0.2
            for case_index, case in enumerate(CASES):
                values = subset[subset.case == case].set_index("process").reindex(processes).delta_vs_MIN
                axis.bar(x + (case_index - 1.5) * width, values, width=width,
                         color=EXPERIMENT_COLORS[case], label=case)
            axis.axhline(0, color="black", linewidth=0.6)
            axis.set_xticks(x, processes, rotation=45, ha="right")
            axis.set_title(f"{period.replace('Period ', 'Stage ')}\n{group}")
            if column == 0:
                axis.set_ylabel("Difference (kg m$^{-2}$ h$^{-1}$)")
    axes[0, 0].legend(frameon=False, ncol=4, fontsize=7)
    fig.tight_layout()
    save_figure(fig, "supplement_figure_s10_process_rates", dpi=600)
