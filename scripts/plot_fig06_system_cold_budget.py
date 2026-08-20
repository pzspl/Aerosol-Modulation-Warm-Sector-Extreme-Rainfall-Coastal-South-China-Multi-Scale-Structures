"""Plot Figure 6 exclusively from its processed stage-summary CSV."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import read_csv, save_figure
from plotting import plot_budget_grid


if __name__ == "__main__":
    data = read_csv("fig06_system_cold_budget.csv")
    fig = plot_budget_grid(
        data,
        [
            ("Cold-rain source", ("snow_to_rain", "graupel_to_rain", "ice_to_rain"), "cold_rain"),
            ("Snow budget", ("snow_riming", "snow_deposition_minus_sublimation", "snow_advection_storage"), "snow_to_rain"),
            ("Graupel budget", ("graupel_riming", "graupel_deposition_minus_sublimation", "graupel_advection_storage"), "graupel_to_rain"),
        ],
        title="Figure 6. Study-area cold-rain-source budget differences relative to MIN",
    )
    save_figure(fig, "fig06_system_cold_budget")
