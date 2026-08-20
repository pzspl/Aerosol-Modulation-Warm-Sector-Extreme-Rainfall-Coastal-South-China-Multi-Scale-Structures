"""Structured readers and calculations for archived WRF diagnostic arrays.

The legacy notebooks mix file I/O, term definitions, stage averaging, and
plotting.  This module makes those operations explicit so each figure script
can write a plot-data CSV before any matplotlib call is made.
"""
from __future__ import annotations

from collections.abc import Iterable, Mapping
from pathlib import Path

import numpy as np
import pandas as pd

from config import (
    CORE_DIAGNOSTIC_PREFIXES,
    DIAGNOSTIC_INTERVAL_MINUTES,
    DIAGNOSTIC_RATE_FACTOR,
    DIAGNOSTIC_START_UTC,
    EXPERIMENTS,
    NPY_ROOT,
    PAPER_WINDOWS,
    SYSTEM_DIAGNOSTIC_FILES,
)


def diagnostic_times(count: int) -> pd.DatetimeIndex:
    """Return the 20-minute UTC timestamps represented by a diagnostic array."""
    return pd.date_range(
        DIAGNOSTIC_START_UTC,
        periods=count,
        freq=f"{DIAGNOSTIC_INTERVAL_MINUTES}min",
    )


def _load(path: Path, mmap_mode: str | None = None) -> np.ndarray:
    if not path.exists():
        raise FileNotFoundError(f"Required diagnostic input is missing: {path}")
    return np.load(path, mmap_mode=mmap_mode)


def load_system_diagnostics(mmap_mode: str | None = None) -> dict[str, np.ndarray]:
    """Load the archived study-area diagnostics with their original filenames."""
    return {
        key: _load(NPY_ROOT / filename, mmap_mode)
        for key, filename in SYSTEM_DIAGNOSTIC_FILES.items()
    }


def load_core_diagnostics(core: str, mmap_mode: str | None = None) -> dict[str, np.ndarray]:
    """Load diagnostics for the representative core used in Figures 9 and 10."""
    try:
        prefix = CORE_DIAGNOSTIC_PREFIXES[core]
    except KeyError as exc:
        raise ValueError(f"Unknown representative core: {core}") from exc
    names = {
        "surface_precipitation": "aerosol_arr_ps_list.npy",
        "microphysics": "aerosol_mic_list.npy",
        "storage": "aerosol_Qphi_list.npy",
        "advection": "aerosol_Qdiv_list.npy",
    }
    return {
        key: _load(NPY_ROOT / f"{prefix}{filename}", mmap_mode)
        for key, filename in names.items()
    }


def _terms(microphysics: np.ndarray, storage: np.ndarray, advection: np.ndarray) -> dict[str, np.ndarray]:
    """Calculate signed mass-budget terms from the archived channel layout.

    Values remain at their native 20-minute increment here.  ``budget_rows``
    converts them to kg m-2 h-1, matching the paper captions and legacy plots.

    ``m[:, index]``, ``qphi[:, index]``, and ``qdiv[:, index]`` preserve the
    producer's channel order exactly.  The signed algebra below is the
    reproducible budget definition; it must not be applied to arrays with a
    different channel layout.  Derived-term identities are documented in
    ``docs/methods.md`` so that a reviewer can audit the calculation without
    reverse-engineering these index expressions.
    """
    m = microphysics
    qphi = storage
    qdiv = advection

    # Preserve source signs verbatim; do not replace these sums with inferred
    # process labels because the archive, rather than a generic scheme, defines
    # the channel order.
    rain_generation = m[:, 0] + m[:, 1] + m[:, 2] + m[:, 3] - m[:, 4] + m[:, 5] + m[:, 6] - m[:, 7] - m[:, 8] - m[:, 9] - m[:, 10]
    warm_rain = m[:, 12] + m[:, 13] - m[:, 14] - m[:, 15] - m[:, 16] - m[:, 17] - qphi[:, 1] + qdiv[:, 1]
    snow_to_rain = m[:, 2] + m[:, 4]
    graupel_to_rain = m[:, 3] + m[:, 5] + m[:, 6]
    ice_to_rain = m[:, 30] + m[:, 31] + m[:, 14] + m[:, 32] + m[:, 33] - m[:, 18] - m[:, 21] + m[:, 35] - qphi[:, 4] + qdiv[:, 4]
    cold_rain = snow_to_rain + graupel_to_rain + ice_to_rain
    snow_budget = m[:, 18] + m[:, 19] + m[:, 20] + m[:, 21] + m[:, 15] + m[:, 22] + m[:, 23] - qphi[:, 2] + qdiv[:, 2]
    graupel_budget = m[:, 16] + m[:, 25] + m[:, 26] + m[:, 17] + m[:, 29] + m[:, 28] - qphi[:, 3] + qdiv[:, 3]

    return {
        "rain_generation": rain_generation,
        "rain_loss": -m[:, 11],
        "rain_advection": qdiv[:, 0],
        "rain_storage": -qphi[:, 0],
        "warm_rain": warm_rain,
        "cold_rain": cold_rain,
        "warm_condensation": m[:, 12],
        "warm_evaporation": m[:, 13],
        "warm_riming_freezing": -(m[:, 14] + m[:, 15] + m[:, 16] + m[:, 17]),
        "warm_advection_storage": qdiv[:, 1] - qphi[:, 1],
        "snow_to_rain": snow_to_rain,
        "graupel_to_rain": graupel_to_rain,
        "ice_to_rain": ice_to_rain,
        "snow_riming": m[:, 21] + m[:, 15] + m[:, 22] + m[:, 23],
        "snow_deposition_minus_sublimation": m[:, 18] + m[:, 19] + m[:, 20],
        "snow_advection_storage": qdiv[:, 2] - qphi[:, 2],
        "graupel_riming": m[:, 16] + m[:, 17] + m[:, 29] + m[:, 28],
        "graupel_deposition_minus_sublimation": m[:, 25] + m[:, 26],
        "graupel_advection_storage": qdiv[:, 3] - qphi[:, 3],
        "rain_budget_residual": rain_generation - m[:, 11] + qdiv[:, 0] - qphi[:, 0],
        "snow_budget": snow_budget,
        "graupel_budget": graupel_budget,
    }


RAIN_BUDGET_TERMS = (
    "surface_precipitation",
    "rain_generation",
    "rain_loss",
    "rain_advection",
    "rain_storage",
    "warm_rain",
    "cold_rain",
    "warm_condensation",
    "warm_evaporation",
    "warm_riming_freezing",
    "warm_advection_storage",
)
COLD_BUDGET_TERMS = (
    "cold_rain",
    "snow_to_rain",
    "graupel_to_rain",
    "ice_to_rain",
    "snow_riming",
    "snow_deposition_minus_sublimation",
    "snow_advection_storage",
    "graupel_riming",
    "graupel_deposition_minus_sublimation",
    "graupel_advection_storage",
)


def budget_rows(
    diagnostics: Mapping[str, np.ndarray],
    *,
    scope: str,
    selected_terms: Iterable[str],
) -> pd.DataFrame:
    """Return long, time-resolved, baseline-relative plot data for one scope."""
    microphysics = diagnostics["microphysics"]
    storage = diagnostics["storage"]
    advection = diagnostics["advection"]
    precipitation = diagnostics["surface_precipitation"]
    count = precipitation.shape[1]
    values = _terms(microphysics[:, :, :count], storage[:, :, :count], advection[:, :, :count])
    values["surface_precipitation"] = precipitation[:, :count]
    times = diagnostic_times(count)

    frames: list[pd.DataFrame] = []
    for term in selected_terms:
        if term not in values:
            raise ValueError(f"Unknown budget term: {term}")
        term_values = np.asarray(values[term], dtype=np.float64) * DIAGNOSTIC_RATE_FACTOR
        baseline = term_values[0]
        for experiment_index, experiment in enumerate(EXPERIMENTS):
            frames.append(
                pd.DataFrame(
                    {
                        "scope": scope,
                        "experiment": experiment,
                        "time_utc": times.strftime("%Y-%m-%dT%H:%M:%S"),
                        "term": term,
                        "value_kg_m2_h": term_values[experiment_index],
                        "baseline_min_kg_m2_h": baseline,
                        "difference_from_min_kg_m2_h": term_values[experiment_index] - baseline,
                    }
                )
            )
    return pd.concat(frames, ignore_index=True)


def stage_summary(rows: pd.DataFrame) -> pd.DataFrame:
    """Aggregate exact paper UTC windows, retaining sample counts for audit."""
    working = rows.copy()
    working["time_utc"] = pd.to_datetime(working["time_utc"])
    staged: list[pd.DataFrame] = []
    for stage, (start, end) in PAPER_WINDOWS.items():
        mask = (working["time_utc"] >= pd.Timestamp(start)) & (working["time_utc"] < pd.Timestamp(end))
        group = working.loc[mask].groupby(["scope", "experiment", "term"], as_index=False).agg(
            value_kg_m2_h=("value_kg_m2_h", "mean"),
            difference_from_min_kg_m2_h=("difference_from_min_kg_m2_h", "mean"),
            sample_count=("time_utc", "size"),
        )
        group.insert(1, "stage", stage)
        group.insert(2, "start_utc", start)
        group.insert(3, "end_utc", end)
        staged.append(group)
    return pd.concat(staged, ignore_index=True)
