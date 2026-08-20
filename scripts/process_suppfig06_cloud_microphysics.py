"""Export Supplementary Figure 6 regional cloud-microphysics statistics."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import write_csv
from config import CLOUD_DIAGNOSTIC_DIR, EXPERIMENTS, PAPER_WINDOWS
from diagnostics import diagnostic_times


SOURCES = {
    ("evaporation_region", "droplet_diameter_um"): ("aerosol_Dm_evap.npy", 1.0e6),
    ("condensation_region", "droplet_diameter_um"): ("aerosol_Dm_cond.npy", 1.0e6),
    ("evaporation_region", "relative_supersaturation_percent"): ("aerosol_sw_evap.npy", 100.0),
    ("condensation_region", "relative_supersaturation_percent"): ("aerosol_sw_cond.npy", 100.0),
    ("evaporation_region", "cloud_droplet_number_kg-1"): ("aerosol_Nw_evap.npy", 1.0),
    ("condensation_region", "cloud_droplet_number_kg-1"): ("aerosol_Nw_cond.npy", 1.0),
}
ZERO_VALUE_POLICY = "exclude_zero_encoded_mask_cells"


def temporal_nonzero_means(values: np.ndarray) -> np.ndarray:
    """Mean fields while excluding the archive's zero-valued mask sentinel.

    In these diagnostic arrays, zero encodes a cell outside the selected
    region. The exclusion is an input-format convention, not a claim that a
    physical zero is invalid. Update this function for archives that retain
    genuine zero-valued sampled cells.
    """
    flattened = values.reshape(values.shape[0], -1)
    counts = np.count_nonzero(flattened, axis=1)
    sums = flattened.sum(axis=1, dtype=np.float64)
    return np.divide(sums, counts, out=np.full(counts.shape, np.nan), where=counts > 0)


if __name__ == "__main__":
    rows: list[dict[str, object]] = []
    for (region, variable), (filename, multiplier) in SOURCES.items():
        source = CLOUD_DIAGNOSTIC_DIR / filename
        values = np.load(source, mmap_mode="r")
        times = diagnostic_times(values.shape[1])
        for stage, (start, end) in PAPER_WINDOWS.items():
            time_mask = (times >= pd.Timestamp(start)) & (times < pd.Timestamp(end))
            for experiment_index, experiment in enumerate(EXPERIMENTS):
                means = temporal_nonzero_means(values[experiment_index, time_mask]) * multiplier
                valid = means[np.isfinite(means) & (means != 0)]
                for statistic, statistic_value in (
                    ("mean", float(np.mean(valid)) if valid.size else np.nan),
                    ("p20", float(np.percentile(valid, 20)) if valid.size else np.nan),
                    ("p80", float(np.percentile(valid, 80)) if valid.size else np.nan),
                ):
                    rows.append(
                        {
                            "stage": stage,
                            "start_utc": start,
                            "end_utc": end,
                            "region": region,
                            "variable": variable,
                            "experiment": experiment,
                            "statistic": statistic,
                            "value": statistic_value,
                            "temporal_sample_count": int(valid.size),
                            "source_file": f"cloud_diagnostic:{filename}",
                            "zero_value_policy": ZERO_VALUE_POLICY,
                        }
                    )
    output = write_csv(pd.DataFrame(rows), "suppfig06_cloud_microphysics.csv")
    print(output)
