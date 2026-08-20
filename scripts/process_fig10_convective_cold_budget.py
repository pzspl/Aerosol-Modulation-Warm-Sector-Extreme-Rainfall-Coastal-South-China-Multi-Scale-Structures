"""Export Figure 10 representative-core cold-rain-source plot data."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import write_csv
from diagnostics import COLD_BUDGET_TERMS, budget_rows, load_core_diagnostics, stage_summary


if __name__ == "__main__":
    all_rows = []
    for core in ("development_core", "adjustment_core"):
        all_rows.append(
            budget_rows(load_core_diagnostics(core), scope=core, selected_terms=COLD_BUDGET_TERMS)
        )
    rows = pd.concat(all_rows, ignore_index=True)
    write_csv(rows, "fig10_convective_cold_budget_timeseries.csv")

    summary = stage_summary(rows)
    summary = summary[
        ((summary.scope == "development_core") & (summary.stage == "development"))
        | ((summary.scope == "adjustment_core") & (summary.stage == "adjustment"))
    ].copy()
    summary["scope"] = "representative_convective_core"
    output = write_csv(summary, "fig10_convective_cold_budget.csv")
    print(output)
