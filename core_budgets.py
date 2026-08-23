"""In-memory stage summaries for the representative convective cores."""
from __future__ import annotations

import pandas as pd

from diagnostics import budget_rows, load_core_diagnostics, stage_summary


def representative_core_summary(selected_terms) -> pd.DataFrame:
    """Select development from the first core archive and adjustment from the second."""
    rows = pd.concat(
        [
            budget_rows(
                load_core_diagnostics("development_core"),
                scope="development_core",
                selected_terms=selected_terms,
            ),
            budget_rows(
                load_core_diagnostics("adjustment_core"),
                scope="adjustment_core",
                selected_terms=selected_terms,
            ),
        ],
        ignore_index=True,
    )
    summary = stage_summary(rows)
    selected = summary[
        ((summary.scope == "development_core") & (summary.stage == "development"))
        | ((summary.scope == "adjustment_core") & (summary.stage == "adjustment"))
    ].copy()
    selected["scope"] = "representative_convective_core"
    return selected
