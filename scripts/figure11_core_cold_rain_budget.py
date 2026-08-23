"""Reproduce Fig. 11: representative-core cold-rain source budgets."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import apply_manuscript_style, save_figure
from core_budgets import representative_core_summary
from diagnostics import COLD_BUDGET_TERMS
from plotting import plot_budget_grid


if __name__ == "__main__":
    apply_manuscript_style()
    data = representative_core_summary(COLD_BUDGET_TERMS)
    figure = plot_budget_grid(
        data,
        [
            ("Cold-rain source", ("ice_to_rain", "snow_to_rain", "graupel_to_rain"), "cold_rain"),
            ("Snow contribution", ("snow_riming", "snow_deposition_minus_sublimation", "snow_advection_storage"), "snow_to_rain"),
            ("Graupel contribution", ("graupel_riming", "graupel_deposition_minus_sublimation", "graupel_advection_storage"), "graupel_to_rain"),
        ],
    )
    save_figure(figure, "figure11_core_cold_rain_budget")
