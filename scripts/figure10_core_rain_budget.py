"""Reproduce Fig. 10: representative-core rainwater budgets."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import apply_manuscript_style, save_figure
from core_budgets import representative_core_summary
from diagnostics import RAIN_BUDGET_TERMS
from plotting import plot_budget_grid


if __name__ == "__main__":
    apply_manuscript_style()
    data = representative_core_summary(RAIN_BUDGET_TERMS)
    figure = plot_budget_grid(
        data,
        [
            ("Rainwater budget", ("rain_generation", "rain_loss", "rain_advection", "rain_storage"), "surface_precipitation"),
            ("Rainwater generation", ("warm_rain", "cold_rain"), "rain_generation"),
            ("Warm-rain budget", ("warm_condensation", "warm_evaporation", "warm_riming_freezing", "warm_advection_storage"), "warm_rain"),
        ],
    )
    save_figure(figure, "figure10_core_rain_budget")
