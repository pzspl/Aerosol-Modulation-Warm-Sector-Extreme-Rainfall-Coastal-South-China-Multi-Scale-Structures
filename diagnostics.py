"""Hydrometeor mass-budget diagnostics used in Figs. 8-11 and Fig. S8."""
from __future__ import annotations

from collections.abc import Iterable, Mapping
from pathlib import Path

import numpy as np
import pandas as pd

from config import (
    CORE_DIAGNOSTIC_PREFIXES, DIAGNOSTIC_INTERVAL_MINUTES,
    DIAGNOSTIC_RATE_FACTOR, DIAGNOSTIC_START_UTC, EXPERIMENTS, NPY_ROOT,
    PAPER_WINDOWS, SYSTEM_DIAGNOSTIC_FILES,
)


def diagnostic_times(count: int) -> pd.DatetimeIndex:
    """Return UTC times for archived 20 min diagnostic arrays."""
    return pd.date_range(
        DIAGNOSTIC_START_UTC, periods=count, freq=f"{DIAGNOSTIC_INTERVAL_MINUTES}min"
    )


def _load(path: Path, mmap_mode: str | None = None) -> np.ndarray:
    if not path.exists():
        raise FileNotFoundError(f"Required manuscript diagnostic is missing: {path}")
    return np.load(path, mmap_mode=mmap_mode)


def load_study_area_diagnostics(mmap_mode: str | None = None) -> dict[str, np.ndarray]:
    """Load the fixed 200 km x 170 km study-area budget arrays."""
    return {
        key: _load(NPY_ROOT / filename, mmap_mode)
        for key, filename in SYSTEM_DIAGNOSTIC_FILES.items()
    }


def load_core_diagnostics(core: str, mmap_mode: str | None = None) -> dict[str, np.ndarray]:
    """Load the stage-specific 10 km x 10 km core arrays used in Figs. 10-11."""
    try:
        prefix = CORE_DIAGNOSTIC_PREFIXES[core]
    except KeyError as exc:
        raise ValueError(f"Unknown manuscript core: {core}") from exc
    suffixes = {
        "surface_precipitation": "aerosol_arr_ps_list.npy",
        "microphysics": "aerosol_mic_list.npy",
        "storage": "aerosol_Qphi_list.npy",
        "advection": "aerosol_Qdiv_list.npy",
    }
    return {
        key: _load(NPY_ROOT / f"{prefix}{suffix}", mmap_mode)
        for key, suffix in suffixes.items()
    }


def paper_terms(
    microphysics: np.ndarray, storage: np.ndarray, advection: np.ndarray
) -> dict[str, np.ndarray]:
    """Evaluate Eqs. (5)-(11) from the archived Thompson-channel layout.

    All process channels are signed as stored in the diagnostic archive. The
    paper identity ``Rgen = Rwarm + Rcold`` is applied directly, so the source
    decomposition cannot drift away from the total rainwater generation term.
    """
    m = microphysics
    qphi = storage
    qdiv = advection

    warm_condensation = m[:, 12]
    warm_evaporation = m[:, 13]
    warm_riming_freezing = -(m[:, 14] + m[:, 15] + m[:, 16] + m[:, 17])
    warm_advection_storage = qdiv[:, 1] - qphi[:, 1]
    warm_rain = (
        warm_condensation + warm_evaporation
        + warm_riming_freezing + warm_advection_storage
    )

    snow_to_rain = m[:, 2] + m[:, 4]
    graupel_to_rain = m[:, 3] + m[:, 5] + m[:, 6]
    ice_to_rain = (
        m[:, 30] + m[:, 31] + m[:, 14] + m[:, 32] + m[:, 33]
        - m[:, 18] - m[:, 21] + m[:, 35] - qphi[:, 4] + qdiv[:, 4]
    )
    cold_rain = ice_to_rain + snow_to_rain + graupel_to_rain
    rain_generation = warm_rain + cold_rain

    return {
        "rain_generation": rain_generation,
        "rain_loss": -m[:, 11],
        "rain_advection": qdiv[:, 0],
        "rain_storage": -qphi[:, 0],
        "warm_rain": warm_rain,
        "cold_rain": cold_rain,
        "warm_condensation": warm_condensation,
        "warm_evaporation": warm_evaporation,
        "warm_riming_freezing": warm_riming_freezing,
        "warm_advection_storage": warm_advection_storage,
        "ice_to_rain": ice_to_rain,
        "snow_to_rain": snow_to_rain,
        "graupel_to_rain": graupel_to_rain,
        "snow_riming": m[:, 21] + m[:, 15] + m[:, 22] + m[:, 23],
        "snow_deposition_minus_sublimation": m[:, 18] + m[:, 19] + m[:, 20],
        "snow_advection_storage": qdiv[:, 2] - qphi[:, 2],
        "graupel_riming": m[:, 16] + m[:, 17] + m[:, 29] + m[:, 28],
        "graupel_deposition_minus_sublimation": m[:, 25] + m[:, 26],
        "graupel_advection_storage": qdiv[:, 3] - qphi[:, 3],
    }


RAIN_BUDGET_TERMS = (
    "surface_precipitation", "rain_generation", "rain_loss", "rain_advection",
    "rain_storage", "warm_rain", "cold_rain", "warm_condensation",
    "warm_evaporation", "warm_riming_freezing", "warm_advection_storage",
)
COLD_BUDGET_TERMS = (
    "cold_rain", "ice_to_rain", "snow_to_rain", "graupel_to_rain",
    "snow_riming", "snow_deposition_minus_sublimation", "snow_advection_storage",
    "graupel_riming", "graupel_deposition_minus_sublimation",
    "graupel_advection_storage",
)


def budget_rows(
    arrays: Mapping[str, np.ndarray], *, scope: str, selected_terms: Iterable[str]
) -> pd.DataFrame:
    """Return in-memory, time-resolved budget terms and MIN-relative differences."""
    precipitation = arrays["surface_precipitation"]
    count = precipitation.shape[1]
    terms = paper_terms(
        arrays["microphysics"][:, :, :count],
        arrays["storage"][:, :, :count],
        arrays["advection"][:, :, :count],
    )
    terms["surface_precipitation"] = precipitation[:, :count]
    times = diagnostic_times(count)
    frames = []
    for term in selected_terms:
        values = np.asarray(terms[term], dtype=float) * DIAGNOSTIC_RATE_FACTOR
        baseline = values[0]
        for index, experiment in enumerate(EXPERIMENTS):
            frames.append(
                pd.DataFrame(
                    {
                        "scope": scope,
                        "experiment": experiment,
                        "time_utc": times,
                        "term": term,
                        "value_kg_m2_h": values[index],
                        "difference_from_min_kg_m2_h": values[index] - baseline,
                    }
                )
            )
    return pd.concat(frames, ignore_index=True)


def stage_summary(rows: pd.DataFrame) -> pd.DataFrame:
    """Average the two exact UTC windows stated in the manuscript."""
    outputs = []
    for stage, (start, end) in PAPER_WINDOWS.items():
        selected = rows[(rows.time_utc >= start) & (rows.time_utc < end)]
        group = selected.groupby(["scope", "experiment", "term"], as_index=False).agg(
            value_kg_m2_h=("value_kg_m2_h", "mean"),
            difference_from_min_kg_m2_h=("difference_from_min_kg_m2_h", "mean"),
            sample_count=("time_utc", "size"),
        )
        group.insert(1, "stage", stage)
        outputs.append(group)
    return pd.concat(outputs, ignore_index=True)


def rain_budget_closure(rows: pd.DataFrame) -> pd.DataFrame:
    """Return the Fig. S8 residual and normalized closure error.

    ``C = P - (Rgen - Rloss + Radv - dR/dt)`` is represented using the signed
    plotted terms. ``E_norm`` is the absolute residual divided by the sum of
    the absolute magnitudes of precipitation and the four budget terms.
    """
    table = rows.pivot_table(
        index=["scope", "experiment", "time_utc"],
        columns="term", values="value_kg_m2_h", aggfunc="mean",
    ).reset_index()
    budget = (
        table.rain_generation + table.rain_loss
        + table.rain_advection + table.rain_storage
    )
    residual = table.surface_precipitation - budget
    magnitude = table[
        ["surface_precipitation", "rain_generation", "rain_loss", "rain_advection", "rain_storage"]
    ].abs().sum(axis=1)
    return table.assign(
        budget_sum_kg_m2_h=budget,
        closure_residual_kg_m2_h=residual,
        normalized_closure_error=residual.abs() / magnitude.where(magnitude > 0),
    )
