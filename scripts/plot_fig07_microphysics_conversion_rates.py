"""Plot Figure 7 with the latest 8-6 bar layout and palette."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np

from common import read_csv
from config import FIGURE_DIR


PERIODS = ["Period 1 21:00-05:00", "Period 2 05:00-12:00"]
PERIOD_TITLES = {
    "Period 1 21:00-05:00": "Period 1\n21:00-05:00",
    "Period 2 05:00-12:00": "Period 2\n05:00-12:00",
}
GROUPS = {
    "Warm rain": ["VCD+", "VCD-", "REV+", "WAU", "RCW"],
    "Snow": ["SDE+", "SDE-", "SCW-S", "RCS-S", "SML"],
    "Graupel": ["GCW", "SCW-G", "RCI-G", "RCS-G", "RCG", "GML"],
}
CASES = ["025", "AVE", "075", "MAX"]
COLORS = {"025": "#72d054", "AVE": "#23a684", "075": "#2b758e", "MAX": "#414187"}
BAR_WIDTH = 0.21
GROUP_GAP_BAR_WIDTHS = 1.5


if __name__ == "__main__":
    data = read_csv("fig07_microphysics_conversion_rates.csv")
    plt.rcParams.update({
        "font.family": "Arial",
        "axes.unicode_minus": False,
        "font.size": 10,
        "axes.linewidth": 0.6,
    })
    fig, axes = plt.subplots(2, 3, figsize=(16.0 / 2.54, (5.35 * 2.54) / 2.54),
                             dpi=300, constrained_layout=False)

    for row, period in enumerate(PERIODS):
        for col, (group, processes) in enumerate(GROUPS.items()):
            ax = axes[row, col]
            labels = [label for label in processes
                      if not data[(data.period == period) & (data.group == group) &
                                  (data.process == label)].empty]
            group_step = BAR_WIDTH * (len(CASES) + GROUP_GAP_BAR_WIDTHS)
            x = np.arange(len(labels), dtype=float) * group_step
            offsets = (np.arange(len(CASES)) - (len(CASES) - 1) / 2) * BAR_WIDTH
            all_values: list[float] = []
            for index, case in enumerate(CASES):
                subset = data[(data.period == period) & (data.case == case) &
                              (data.group == group)].set_index("process")
                values = np.asarray([float(subset.loc[label, "delta_vs_MIN"]) for label in labels])
                all_values.extend(values.tolist())
                ax.bar(x + offsets[index], values, width=BAR_WIDTH, label=case if row == 0 and col == 0 else None,
                       color=COLORS[case], edgecolor="black", linewidth=0.25)
            ymax = max((abs(value) for value in all_values if np.isfinite(value)), default=1.0)
            ax.set_ylim(-1.18 * max(ymax, 1e-12), 1.18 * max(ymax, 1e-12))
            ax.axhline(0, color="0.2", linewidth=0.55)
            ax.set_xticks(x)
            ax.set_xticklabels(labels, rotation=45, ha="right", rotation_mode="anchor")
            ax.tick_params(length=2.4, width=0.5, pad=1.5)
            ax.grid(axis="y", color="0.88", linewidth=0.45)
            ax.set_title(f"{PERIOD_TITLES[period]}  {group}", fontsize=10, pad=1.5)
            ax.text(0.02, 0.96, f"({chr(ord('a') + row * 3 + col)})",
                    transform=ax.transAxes, ha="left", va="top", fontsize=10, fontweight="bold")
            if col == 0:
                ax.set_ylabel("Delta rate\n(kg m$^{-2}$ h$^{-1}$)")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.subplots_adjust(left=0.09, right=0.995, bottom=0.19, top=0.86,
                        hspace=0.66, wspace=0.28)
    fig.legend(handles, labels, ncol=4, frameon=False, loc="lower center",
               bbox_to_anchor=(0.5, 0.015), handlelength=1.2,
               columnspacing=1.2, fontsize=10)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURE_DIR / "fig07_microphysics_conversion_rates.png", dpi=600,
                facecolor="white")
    fig.savefig(FIGURE_DIR / "fig07_microphysics_conversion_rates.pdf", dpi=600,
                facecolor="white")
    plt.close(fig)
