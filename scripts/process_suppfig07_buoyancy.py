"""Export Supplementary Figure 7 buoyancy-component differences before plotting."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import write_csv
from config import EXPERIMENTS, NPY_ROOT, PAPER_WINDOWS
from diagnostics import diagnostic_times


INPUTS = {
    "development": ("100-120aerosol_B.npy", "100-120aerosol_z.npy"),
    "adjustment": ("120-144aerosol_B.npy", "120-144aerosol_z.npy"),
}
COMPONENTS = ("total_buoyancy", "temperature", "water_vapor", "hydrometeor_loading")


def band_means(buoyancy: np.ndarray, height: np.ndarray, *, below_5_km: bool) -> np.ndarray:
    """Return (experiment, time, component) means at the requested height band."""
    mask = height < 5000.0 if below_5_km else height >= 5000.0
    expanded_mask = mask[:, :, None, :, :, :]
    masked = np.where(expanded_mask, buoyancy, np.nan)
    return np.nanmean(masked, axis=(3, 4, 5))


if __name__ == "__main__":
    rows: list[dict[str, object]] = []
    for stage, (buoyancy_name, height_name) in INPUTS.items():
        buoyancy = np.load(NPY_ROOT / buoyancy_name, mmap_mode="r")
        height = np.load(NPY_ROOT / height_name, mmap_mode="r")
        times = diagnostic_times(buoyancy.shape[1])
        start, end = PAPER_WINDOWS[stage]
        time_mask = (times >= pd.Timestamp(start)) & (times < pd.Timestamp(end))
        for band, below_5_km in (("below_5_km", True), ("above_5_km", False)):
            values = band_means(buoyancy, height, below_5_km=below_5_km)
            baseline = np.nanmean(values[0, time_mask], axis=0)
            for experiment_index, experiment in enumerate(EXPERIMENTS):
                mean_values = np.nanmean(values[experiment_index, time_mask], axis=0)
                for component_index, component in enumerate(COMPONENTS):
                    rows.append(
                        {
                            "stage": stage,
                            "start_utc": start,
                            "end_utc": end,
                            "height_band": band,
                            "experiment": experiment,
                            "component": component,
                            "value_m_s2": float(mean_values[component_index]),
                            "baseline_min_m_s2": float(baseline[component_index]),
                            "difference_from_min_m_s2": float(mean_values[component_index] - baseline[component_index]),
                            "temporal_sample_count": int(time_mask.sum()),
                        }
                    )
    output = write_csv(pd.DataFrame(rows), "suppfig07_buoyancy.csv")
    print(output)
