"""Plotting helpers shared by the four mass-budget figures."""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from config import EXPERIMENTS, EXPERIMENT_COLORS


def plot_budget_grid(
    data: pd.DataFrame,
    rows: list[tuple[str, tuple[str, ...], str]],
) -> plt.Figure:
    """Draw development and adjustment differences relative to MIN."""
    stages = ("development", "adjustment")
    cases = tuple(case for case in EXPERIMENTS if case != "MIN")
    fig, axes = plt.subplots(len(rows), 2, figsize=(9.8, 8.3), sharey="row")
    for row_index, (row_label, terms, line_term) in enumerate(rows):
        for column_index, stage in enumerate(stages):
            ax = axes[row_index, column_index]
            selected = data[data.stage == stage]
            x = np.arange(len(cases))
            width = 0.72 / len(terms)
            for term_index, term in enumerate(terms):
                values = [
                    selected[(selected.experiment == case) & (selected.term == term)]
                    .difference_from_min_kg_m2_h.iloc[0]
                    for case in cases
                ]
                offset = (term_index - (len(terms) - 1) / 2) * width
                ax.bar(x + offset, values, width=width, label=term.replace("_", " "))
            line = [
                selected[(selected.experiment == case) & (selected.term == line_term)]
                .difference_from_min_kg_m2_h.iloc[0]
                for case in cases
            ]
            ax.plot(x, line, color="black", marker="o", linewidth=1.2, label=line_term)
            ax.axhline(0, color="black", linewidth=0.6)
            ax.set_xticks(x, cases)
            ax.grid(axis="y", alpha=0.2)
            if row_index == 0:
                ax.set_title(stage.capitalize())
            if column_index == 0:
                ax.set_ylabel(f"{row_label}\nkg m$^{{-2}}$ h$^{{-1}}$")
            if column_index == 1:
                ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False, fontsize=7)
    fig.tight_layout(rect=(0, 0, 0.86, 1))
    return fig
