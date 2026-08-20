"""Normalize the Figure 7 microphysical-conversion table into project data.

The WRF budget reduction was completed in the supplied workflow.  Its input
table is retained as a versioned project reference and becomes the processing
artifact consumed by the independent plotting script.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd

from common import write_csv
from config import REFERENCE_DIR


# This immutable input is distributed with the code release because the
# corresponding WRF budget reduction had already been completed upstream.
SOURCE_CSV = REFERENCE_DIR / "system_microphysics_conversion_rates.csv"
SOURCE_ID = "data/reference/system_microphysics_conversion_rates.csv"


if __name__ == "__main__":
    if not SOURCE_CSV.exists():
        raise FileNotFoundError(f"Missing Figure 7 reference table: {SOURCE_CSV}")
    data = pd.read_csv(SOURCE_CSV)
    data.insert(0, "processing_source", SOURCE_ID)
    output = write_csv(data, "fig07_microphysics_conversion_rates.csv")
    print(output)
