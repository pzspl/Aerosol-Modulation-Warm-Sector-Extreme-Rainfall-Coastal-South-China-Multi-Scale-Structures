"""Export Figure 5 study-area rainwater-budget data before plotting."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import write_csv
from diagnostics import RAIN_BUDGET_TERMS, budget_rows, load_system_diagnostics, stage_summary


if __name__ == "__main__":
    rows = budget_rows(
        load_system_diagnostics(),
        scope="study_area",
        selected_terms=RAIN_BUDGET_TERMS,
    )
    write_csv(rows, "fig05_system_rain_budget_timeseries.csv")
    output = write_csv(stage_summary(rows), "fig05_system_rain_budget.csv")
    print(output)
