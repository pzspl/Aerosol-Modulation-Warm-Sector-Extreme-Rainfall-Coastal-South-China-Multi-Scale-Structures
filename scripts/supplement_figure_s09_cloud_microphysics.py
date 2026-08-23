"""Reproduce Fig. S9: cloud statistics for S > 0 and S < 0 regions.

``S = qv/qvs - 1`` is relative supersaturation. Cloud-droplet number mixing
ratio is multiplied by air density before plotting, so the manuscript unit is
number per cubic metre rather than number per kilogram.
"""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import apply_manuscript_style, save_figure
from config import CLOUD_DIAGNOSTIC_DIR, EXPERIMENTS, EXPERIMENT_COLORS, PAPER_WINDOWS
from diagnostics import diagnostic_times


REGION_INPUTS = {
    "condensation": {
        "diameter": "aerosol_Dm_cond.npy",
        "supersaturation": "aerosol_sw_cond.npy",
        "number_mixing_ratio": "aerosol_Nw_cond.npy",
        "air_density": "aerosol_rho_cond.npy",
    },
    "evaporation": {
        "diameter": "aerosol_Dm_evap.npy",
        "supersaturation": "aerosol_sw_evap.npy",
        "number_mixing_ratio": "aerosol_Nw_evap.npy",
        "air_density": "aerosol_rho_evap.npy",
    },
}


def spatial_means(values: np.ndarray) -> np.ndarray:
    """Return a mean for each experiment and time over finite sampled cells."""
    axes = tuple(range(2, values.ndim))
    return np.nanmean(np.where(np.isfinite(values), values, np.nan), axis=axes)


def statistics() -> pd.DataFrame:
    records = []
    for region, names in REGION_INPUTS.items():
        diameter = np.load(CLOUD_DIAGNOSTIC_DIR / names["diameter"], mmap_mode="r") * 1.0e6
        supersaturation = np.load(CLOUD_DIAGNOSTIC_DIR / names["supersaturation"], mmap_mode="r") * 100.0
        number_mixing_ratio = np.load(CLOUD_DIAGNOSTIC_DIR / names["number_mixing_ratio"], mmap_mode="r")
        air_density = np.load(CLOUD_DIAGNOSTIC_DIR / names["air_density"], mmap_mode="r")
        variables = {
            "diameter_um": diameter,
            "supersaturation_percent": supersaturation,
            "number_m3": number_mixing_ratio * air_density,
        }
        times = diagnostic_times(diameter.shape[1])
        for stage, (start, end) in PAPER_WINDOWS.items():
            time_mask = (times >= start) & (times < end)
            for variable, values in variables.items():
                means = spatial_means(values)[:, time_mask]
                for experiment_index, experiment in enumerate(EXPERIMENTS):
                    sample = means[experiment_index]
                    sample = sample[np.isfinite(sample)]
                    records.append(
                        {
                            "region": region, "stage": stage, "variable": variable,
                            "experiment": experiment, "mean": float(np.mean(sample)),
                            "p20": float(np.percentile(sample, 20)),
                            "p80": float(np.percentile(sample, 80)),
                            "sample_count": int(sample.size),
                        }
                    )
    return pd.DataFrame.from_records(records)


if __name__ == "__main__":
    apply_manuscript_style()
    data = statistics()
    variables = (
        ("diameter_um", "$D_c$ ($\mu$m)"),
        ("supersaturation_percent", "$S$ (%)"),
        ("number_m3", "$N_c$ (m$^{-3}$)"),
    )
    regions = (("condensation", "$S > 0$"), ("evaporation", "$S < 0$"))
    stages = ("development", "adjustment")
    fig, axes = plt.subplots(3, 2, figsize=(7.6, 7.6))
    x = np.arange(2)
    width = 0.15
    for row, (variable, ylabel) in enumerate(variables):
        for column, (region, title) in enumerate(regions):
            axis = axes[row, column]
            subset = data[(data.variable == variable) & (data.region == region)]
            for case_index, experiment in enumerate(EXPERIMENTS):
                selected = subset[subset.experiment == experiment].set_index("stage").reindex(stages)
                means = selected["mean"].to_numpy()
                lower = np.maximum(means - selected.p20.to_numpy(), 0)
                upper = np.maximum(selected.p80.to_numpy() - means, 0)
                positions = x + (case_index - 2) * width
                axis.bar(positions, means, width=width, color=EXPERIMENT_COLORS[experiment], label=experiment)
                axis.errorbar(positions, means, yerr=[lower, upper], fmt="none", ecolor="black", capsize=2)
            axis.set_xticks(x, ("21:00-05:00", "05:00-12:00"))
            axis.set_ylabel(ylabel)
            if row == 0:
                axis.set_title(title)
    axes[-1, 0].set_xlabel("Time window (UTC)")
    axes[-1, 1].set_xlabel("Time window (UTC)")
    axes[0, 1].legend(frameon=False, fontsize=7)
    save_figure(fig, "supplement_figure_s09_cloud_microphysics")
