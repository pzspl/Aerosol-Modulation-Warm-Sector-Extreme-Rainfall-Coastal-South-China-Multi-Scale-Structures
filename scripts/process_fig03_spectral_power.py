"""Compute 2-D DCT spectral power and scale components for paper Figure 3.

The old notebook used an FFT filter. The paper specifies a 2-D DCT, therefore
this maintained script uses scipy.fft.dctn and records the exact masks used.
"""
from __future__ import annotations

import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from scipy.fft import dctn, idctn

from common import write_csv, wrf_files, wrf_time
from config import EXPERIMENTS, SYSTEM_BOX, WRF_ROOT

G = 9.81
HYDROMETEORS = ("QCLOUD", "QRAIN", "QICE", "QSNOW", "QGRAUP")
GRID_SPACING_KM = 1.0
SCALE_BOUNDS_KM = {"system": (150.0, np.inf), "intermediate": (50.0, 150.0), "convective": (0.0, 50.0)}


def column_mass(ds: Dataset, y: slice, x: slice) -> np.ndarray:
    """Return vertically integrated hydrometeor mass on the selected grid box."""
    pressure = np.asarray(ds["P_HYD"][0, :, y, x], dtype=np.float64)
    top = float(np.asarray(ds["P_TOP"][0]))
    dp = -np.diff(np.concatenate([pressure, np.full((1, pressure.shape[1], pressure.shape[2]), top)], axis=0), axis=0)
    total = np.zeros_like(pressure)
    for name in HYDROMETEORS:
        total += np.asarray(ds[name][0, :, y, x], dtype=np.float64) * dp / G
    return np.sum(total, axis=0)


def masks(shape: tuple[int, int], dx_km: float = GRID_SPACING_KM) -> dict[str, np.ndarray]:
    ny, nx = shape
    my, mx = np.indices(shape)
    # DCT-II wavelengths in a finite, non-periodic domain.  Combining the two
    # directional wavenumbers avoids the three-dimensional transform bug in
    # the earlier script.
    wavenumber = np.hypot(my / (2.0 * ny * dx_km), mx / (2.0 * nx * dx_km))
    lam = np.divide(1.0, wavenumber, out=np.full(shape, np.inf), where=wavenumber > 0)
    return {"system": lam > 150, "intermediate": (lam >= 50) & (lam <= 150),
            "convective": lam < 50}


if __name__ == "__main__":
    y0, y1, x0, x1 = SYSTEM_BOX
    rows = []
    for experiment in EXPERIMENTS:
        paths = wrf_files(WRF_ROOT / f"aerosol{experiment}")
        selected = [p for p in paths if datetime(2022, 5, 10, 18) <= wrf_time(p) <= datetime(2022, 5, 11, 12)]
        for path in selected:
            with Dataset(path) as ds:
                field = column_mass(ds, slice(y0, y1), slice(x0, x1))
            coeff = dctn(field, type=2, norm="ortho")
            scale_masks = masks(field.shape)
            for scale, mask in scale_masks.items():
                component = np.where(mask, coeff, 0.0)
                rows.append({"time_utc": wrf_time(path).isoformat(), "experiment": experiment,
                             "scale": scale, "spectral_power_kg2_m-4": float(np.sum(component ** 2)),
                             "component_mean_kg_m-2": float(np.mean(idctn(component, type=2, norm="ortho"))),
                             "transform": "2d_dct_type_ii_orthonormal",
                             "grid_spacing_km": GRID_SPACING_KM,
                             "scale_bounds_km": str(SCALE_BOUNDS_KM)})
    output = write_csv(pd.DataFrame(rows), "fig03_spectral_power.csv")
    print(output)
