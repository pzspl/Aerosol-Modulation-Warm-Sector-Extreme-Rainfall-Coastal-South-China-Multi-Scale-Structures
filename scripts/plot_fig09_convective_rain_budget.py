"""Plot Figure 9 exclusively from its processed stage-summary CSV."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import read_csv, save_figure
from plotting import plot_budget_grid


if __name__ == "__main__":
    data = read_csv("fig09_convective_rain_budget.csv")
    fig = plot_budget_grid(
        data,
        [
            ("Rainwater budget", ("rain_generation", "rain_loss", "rain_advection", "rain_storage"), "surface_precipitation"),
            ("Rain source", ("warm_rain", "cold_rain"), "surface_precipitation"),
            ("Warm-rain budget", ("warm_condensation", "warm_evaporation", "warm_riming_freezing", "warm_advection_storage"), "warm_rain"),
        ],
        title="Figure 9. Representative convective-core rainwater-budget differences",
    )
    save_figure(fig, "fig09_convective_rain_budget")
