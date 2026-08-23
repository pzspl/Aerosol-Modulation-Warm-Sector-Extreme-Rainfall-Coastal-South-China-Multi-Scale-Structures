"""Reproduce Fig. S8: rainwater mass-budget closure for all experiments."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.dates as mdates
import matplotlib.pyplot as plt

from common import apply_manuscript_style, save_figure
from config import EXPERIMENTS, EXPERIMENT_COLORS, PAPER_WINDOWS
from diagnostics import (
    RAIN_BUDGET_TERMS, budget_rows, load_study_area_diagnostics, rain_budget_closure,
)


if __name__ == "__main__":
    apply_manuscript_style()
    closure = rain_budget_closure(
        budget_rows(load_study_area_diagnostics(), scope="study_area", selected_terms=RAIN_BUDGET_TERMS)
    )
    fig, axes = plt.subplots(5, 3, figsize=(7.2, 9.0), sharex=True)
    for row, experiment in enumerate(EXPERIMENTS):
        frame = closure[closure.experiment == experiment].sort_values("time_utc")
        color = EXPERIMENT_COLORS[experiment]
        axes[row, 0].plot(frame.time_utc, frame.surface_precipitation, color="black", label="Precipitation")
        axes[row, 0].plot(frame.time_utc, frame.budget_sum_kg_m2_h, color=color, linestyle="--", label="Budget sum")
        axes[row, 1].plot(frame.time_utc, frame.closure_residual_kg_m2_h, color=color)
        axes[row, 1].axhline(0, color="black", linewidth=0.5)
        axes[row, 2].plot(frame.time_utc, frame.normalized_closure_error, color=color)
        axes[row, 2].axhline(frame.normalized_closure_error.mean(), color="black", linestyle=":", linewidth=0.7)
        axes[row, 0].set_ylabel(experiment)
        for axis in axes[row]:
            axis.axvline(PAPER_WINDOWS["adjustment"][0], color="gray", linestyle=":", linewidth=0.7)
            axis.xaxis.set_major_locator(mdates.HourLocator(interval=4))
            axis.xaxis.set_major_formatter(mdates.DateFormatter("%d:%H"))
    axes[0, 0].set_title("Precipitation and budget sum")
    axes[0, 1].set_title("Closure residual")
    axes[0, 2].set_title("Normalized error ($E_{norm}$)")
    axes[0, 0].legend(frameon=False, fontsize=7)
    axes[-1, 0].set_xlabel("Time (UTC)")
    axes[2, 0].set_ylabel("AVE\nkg m$^{-2}$ h$^{-1}$")
    save_figure(fig, "supplement_figure_s08_budget_closure")
