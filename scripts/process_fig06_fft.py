"""Export the Figure 6 filtered hydrometeor diagnostic to CSV.

This script reproduces the supplied FFT workflow, while making every
non-conservative processing choice explicit.  Its output is the regional mean
of thresholded, inverse-FFT components; it is not a power spectral density
despite the historical figure filename.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from wrf import getvar

from common import write_csv, wrf_files, wrf_time
from config import EXPERIMENTS, WRF_ROOT


HYDROMETEORS = ("QRAIN", "QSNOW", "QGRAUP", "QCLOUD", "QICE")
PROCESSING_START_INDEX = 90
PROCESSING_END_INDEX = 145  # exclusive; 55 records
BOX = (30, 140, 190, 325)  # y0, y1, x0, x1
GRAVITY_M_S2 = 9.8
RADIAL_BANDS = {
    "low": (0, 6),
    "mid": (6, 24),
    "high": (24, 180),
}
# These two choices reproduce the supplied diagnostic rather than a general
# physical constraint.  Both are written to the output CSV for sensitivity
# analysis and independent review.
VERTICAL_ENDPOINT_TREATMENT = "set_top_and_bottom_mixing_ratios_to_zero"
RECONSTRUCTION_FLOOR_KG_M2 = 2.0


def column_hydrometeor_mass(ds: Dataset) -> np.ndarray:
    """Integrate all hydrometeor mixing ratios through the WRF column.

    The historical implementation zeroed the first and last model levels
    before summation.  This avoids endpoint contributions under its discrete
    integration convention; it is retained for reproduction and declared in
    ``VERTICAL_ENDPOINT_TREATMENT`` rather than being an implicit correction.
    """
    pressure = np.asarray(getvar(ds, "P_HYD"), dtype=float)
    p_top = float(np.asarray(getvar(ds, "P_TOP")))
    dp = -np.diff(
        np.concatenate([pressure, np.full((1, *pressure.shape[1:]), p_top)], axis=0),
        axis=0,
    )
    total = np.zeros_like(pressure, dtype=float)
    for variable in HYDROMETEORS:
        q = np.asarray(getvar(ds, variable), dtype=float).copy()
        # Endpoint treatment is a supplied workflow convention, not a missing
        # value rule. Change the named parameter and rerun for sensitivity tests.
        q[[0, -1], ...] = 0.0
        total += q * dp / GRAVITY_M_S2
    return np.sum(total, axis=0)


def fft_components(image: np.ndarray) -> tuple[float, float, float]:
    """Return mean thresholded FFT reconstructions for the three radial bands.

    Values below ``RECONSTRUCTION_FLOOR_KG_M2`` are set to zero *after* the
    inverse transform, as in the supplied workflow. This display-oriented
    amplitude floor is not mass conserving and should not be interpreted as a
    physical hydrometeor threshold.
    """
    spectrum = np.fft.fftshift(np.fft.fft2(image))
    yy = np.linspace(-image.shape[0] // 2, image.shape[0] // 2, image.shape[0])
    xx = np.linspace(-image.shape[1] // 2, image.shape[1] // 2, image.shape[1])
    radius = np.hypot(*np.meshgrid(xx, yy))
    filtered = []
    for lower, upper in RADIAL_BANDS.values():
        mask = (radius <= upper) if lower == 0 else ((radius >= lower) & (radius <= upper))
        component = np.fft.ifft2(np.fft.ifftshift(spectrum * mask)).real
        component[component < RECONSTRUCTION_FLOOR_KG_M2] = 0.0
        y0, y1, x0, x1 = BOX
        filtered.append(float(np.mean(component[y0:y1, x0:x1])))
    return tuple(filtered)


def process_case(experiment: str) -> list[dict[str, object]]:
    """Process the fixed 55-snapshot interval for one aerosol experiment."""
    files = wrf_files(WRF_ROOT / f"aerosol{experiment}")
    selected = files[PROCESSING_START_INDEX:PROCESSING_END_INDEX]
    if len(selected) != PROCESSING_END_INDEX - PROCESSING_START_INDEX:
        raise RuntimeError(f"{experiment}: expected 55 WRF files at indices 90:145, found {len(selected)}")
    rows: list[dict[str, object]] = []
    for path in selected:
        with Dataset(path) as ds:
            field = column_hydrometeor_mass(ds)
        values = fft_components(field)
        for scale, value in zip(RADIAL_BANDS, values):
            rows.append(
                {
                    "time_utc": wrf_time(path).isoformat(),
                    "experiment": experiment,
                    "scale": scale,
                    "diagnostic_amplitude_kg_m-2": value,
                    "input_source": f"wrf_d03:{path.name}",
                    "vertical_endpoint_treatment": VERTICAL_ENDPOINT_TREATMENT,
                    "reconstruction_floor_kg_m-2": RECONSTRUCTION_FLOOR_KG_M2,
                    "radial_frequency_min_index": RADIAL_BANDS[scale][0],
                    "radial_frequency_max_index": RADIAL_BANDS[scale][1],
                }
            )
    return rows


if __name__ == "__main__":
    rows: list[dict[str, object]] = []
    for experiment in EXPERIMENTS:
        print(f"Processing {experiment}", flush=True)
        rows.extend(process_case(experiment))
    output = write_csv(pd.DataFrame(rows), "fig06_fft_spectral_power.csv")
    print(output)
