"""Audit rain-budget closure from the generated time-series CSV files."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import read_csv, write_csv
from diagnostics import closure_summary, rain_budget_closure


def audit_file(name: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    closure = rain_budget_closure(read_csv(name))
    closure.insert(0, "source_budget", Path(name).stem)
    summary = closure_summary(closure)
    summary.insert(0, "source_budget", Path(name).stem)
    return closure, summary


if __name__ == "__main__":
    time_series: list[pd.DataFrame] = []
    summaries: list[pd.DataFrame] = []
    for name in ("fig05_system_rain_budget_timeseries.csv", "fig09_convective_rain_budget_timeseries.csv"):
        closure, summary = audit_file(name)
        if name == "fig09_convective_rain_budget_timeseries.csv":
            summary = summary[
                ((summary["scope"] == "development_core") & (summary["stage"] == "development"))
                | ((summary["scope"] == "adjustment_core") & (summary["stage"] == "adjustment"))
            ].copy()
        time_series.append(closure)
        summaries.append(summary)

    write_csv(pd.concat(time_series, ignore_index=True), "rain_budget_closure_timeseries.csv")
    output = write_csv(pd.concat(summaries, ignore_index=True), "rain_budget_closure_summary.csv")
    print(output)
