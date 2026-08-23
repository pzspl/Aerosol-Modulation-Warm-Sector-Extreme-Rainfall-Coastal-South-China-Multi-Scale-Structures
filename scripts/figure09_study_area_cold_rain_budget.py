"""Reproduce Fig. 9: study-area cold-rain source budget differences from MIN."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import apply_manuscript_style, save_figure
from diagnostics import (
    COLD_BUDGET_TERMS, budget_rows, load_study_area_diagnostics, stage_summary,
)
from plotting import plot_budget_grid


if __name__ == "__main__":
    apply_manuscript_style()
    data = stage_summary(
        budget_rows(
            load_study_area_diagnostics(),
            scope="study_area",
            selected_terms=COLD_BUDGET_TERMS,
        )
    )
    figure = plot_budget_grid(
        data,
        [
            ("Cold-rain source", ("ice_to_rain", "snow_to_rain", "graupel_to_rain"), "cold_rain"),
            ("Snow contribution", ("snow_riming", "snow_deposition_minus_sublimation", "snow_advection_storage"), "snow_to_rain"),
            ("Graupel contribution", ("graupel_riming", "graupel_deposition_minus_sublimation", "graupel_advection_storage"), "graupel_to_rain"),
        ],
    )
    save_figure(figure, "figure09_study_area_cold_rain_budget")
