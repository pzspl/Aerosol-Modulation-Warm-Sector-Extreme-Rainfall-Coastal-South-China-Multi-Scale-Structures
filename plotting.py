"""Small, CSV-only plotting helpers for the maintained reproduction scripts."""
from __future__ import annotations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from config import COLORS, EXPERIMENTS


EXPERIMENT_COLORS = dict(zip(EXPERIMENTS, COLORS))


def plot_budget_grid(
    data: pd.DataFrame,
    rows: list[tuple[str, tuple[str, ...], str]],
    *,
    title: str,
) -> plt.Figure:
    """Draw a 3x2 baseline-relative budget grid from an aggregated CSV."""
    stages = ("development", "adjustment")
    fig, axes = plt.subplots(len(rows), len(stages), figsize=(9.8, 8.3), sharey="row")
    fig.suptitle(title, fontsize=11)
    changes = [experiment for experiment in EXPERIMENTS if experiment != "MIN"]

    for row_index, (row_title, terms, line_term) in enumerate(rows):
        for col_index, stage in enumerate(stages):
            ax = axes[row_index, col_index]
            stage_data = data[data.stage == stage]
            subset = stage_data[stage_data.term.isin(terms)]
            x = np.arange(len(changes))
            width = 0.72 / len(terms)
            for term_index, term in enumerate(terms):
                values = [
                    subset[(subset.experiment == experiment) & (subset.term == term)]["difference_from_min_kg_m2_h"].iloc[0]
                    for experiment in changes
                ]
                offset = (term_index - (len(terms) - 1) / 2) * width
                ax.bar(x + offset, values, width=width, label=term.replace("_", " "))
            if line_term:
                line = [
                    stage_data[(stage_data.experiment == experiment) & (stage_data.term == line_term)]["difference_from_min_kg_m2_h"].iloc[0]
                    for experiment in changes
                ]
                ax.plot(x, line, color="black", marker="o", linewidth=1.2, label=line_term.replace("_", " "))
            ax.axhline(0, color="black", linewidth=0.55)
            ax.set_xticks(x, changes)
            ax.grid(axis="y", alpha=0.2)
            if row_index == 0:
                ax.set_title(stage)
            if col_index == 0:
                ax.set_ylabel(f"{row_title}\nkg m$^{{-2}}$ h$^{{-1}}$")
            if row_index == 0 and col_index == 1:
                ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), fontsize=7, frameon=False)
    fig.tight_layout(rect=(0, 0, 0.86, 0.96))
    return fig
