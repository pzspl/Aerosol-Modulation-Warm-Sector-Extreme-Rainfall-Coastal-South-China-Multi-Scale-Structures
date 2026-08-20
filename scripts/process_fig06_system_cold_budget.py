"""Export Figure 6 study-area cold-rain-source budget data before plotting."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import write_csv
from diagnostics import COLD_BUDGET_TERMS, budget_rows, load_system_diagnostics, stage_summary


if __name__ == "__main__":
    rows = budget_rows(
        load_system_diagnostics(),
        scope="study_area",
        selected_terms=COLD_BUDGET_TERMS,
    )
    write_csv(rows, "fig06_system_cold_budget_timeseries.csv")
    output = write_csv(stage_summary(rows), "fig06_system_cold_budget.csv")
    print(output)
