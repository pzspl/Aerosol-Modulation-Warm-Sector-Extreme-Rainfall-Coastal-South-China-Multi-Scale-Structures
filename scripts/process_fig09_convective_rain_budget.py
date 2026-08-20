"""Export Figure 9 representative-core rainwater-budget plot data."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import write_csv
from diagnostics import RAIN_BUDGET_TERMS, budget_rows, load_core_diagnostics, stage_summary


if __name__ == "__main__":
    all_rows = []
    for core in ("development_core", "adjustment_core"):
        all_rows.append(
            budget_rows(load_core_diagnostics(core), scope=core, selected_terms=RAIN_BUDGET_TERMS)
        )
    rows = pd.concat(all_rows, ignore_index=True)
    write_csv(rows, "fig09_convective_rain_budget_timeseries.csv")

    summary = stage_summary(rows)
    summary = summary[
        ((summary.scope == "development_core") & (summary.stage == "development"))
        | ((summary.scope == "adjustment_core") & (summary.stage == "adjustment"))
    ].copy()
    summary["scope"] = "representative_convective_core"
    output = write_csv(summary, "fig09_convective_rain_budget.csv")
    print(output)
