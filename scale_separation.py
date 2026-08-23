"""Column hydrometeor integration and manuscript 2-D DCT scale separation."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from netCDF4 import Dataset
from scipy.fft import dctn, idctn

from config import (
    CONVECTIVE_SCALE_MAX_KM, GRAVITY_M_S2, GRID_SPACING_KM,
    HYDROMETEOR_VARIABLES, INTERMEDIATE_SCALE_MAX_KM,
    INTERMEDIATE_SCALE_MIN_KM, SYSTEM_SCALE_MIN_KM,
)


@dataclass(frozen=True)
class ScaleDecomposition:
    """Original field, DCT coefficients, wavelengths, and three components."""

    original: np.ndarray
    coefficients: np.ndarray
    wavelength_km: np.ndarray
    system: np.ndarray
    intermediate: np.ndarray
    convective: np.ndarray


def column_hydrometeor_mass(
    dataset: Dataset,
    y_slice: slice = slice(None),
    x_slice: slice = slice(None),
) -> np.ndarray:
    """Integrate five hydrometeor categories through the atmospheric column.

    The pressure-coordinate trapezoidal integration follows Sect. 2.4. The
    upper boundary uses zero hydrometeor mixing ratio at ``P_TOP``.
    """
    pressure = np.asarray(dataset["P_HYD"][0, :, y_slice, x_slice], dtype=np.float64)
    top_pressure = float(np.asarray(dataset["P_TOP"][0]))
    total = np.zeros_like(pressure, dtype=np.float64)
    for variable in HYDROMETEOR_VARIABLES:
        total += np.asarray(dataset[variable][0, :, y_slice, x_slice], dtype=np.float64)
    top_shape = (1, *pressure.shape[1:])
    pressure = np.concatenate(
        [pressure, np.full(top_shape, top_pressure, dtype=np.float64)], axis=0
    )
    total = np.concatenate([total, np.zeros(top_shape, dtype=np.float64)], axis=0)
    return -np.trapezoid(total, pressure, axis=0) / GRAVITY_M_S2


def effective_wavelengths(
    shape: tuple[int, int], dx_km: float = GRID_SPACING_KM
) -> np.ndarray:
    """Return Eq. (2) effective wavelengths for all two-dimensional DCT modes."""
    ny, nx = shape
    y_mode, x_mode = np.indices(shape, dtype=np.float64)
    ly = ny * dx_km
    lx = nx * dx_km
    denominator = np.sqrt((x_mode / lx) ** 2 + (y_mode / ly) ** 2)
    return np.divide(
        2.0, denominator, out=np.full(shape, np.inf), where=denominator > 0
    )


def scale_masks(wavelength_km: np.ndarray) -> dict[str, np.ndarray]:
    """Return the non-overlapping system, intermediate, and convective masks."""
    return {
        "system": wavelength_km > SYSTEM_SCALE_MIN_KM,
        "intermediate": (wavelength_km >= INTERMEDIATE_SCALE_MIN_KM)
        & (wavelength_km <= INTERMEDIATE_SCALE_MAX_KM),
        "convective": wavelength_km < CONVECTIVE_SCALE_MAX_KM,
    }


def decompose(field: np.ndarray, dx_km: float = GRID_SPACING_KM) -> ScaleDecomposition:
    """Apply the orthonormal 2-D DCT-II and reconstruct the manuscript bands."""
    values = np.asarray(field, dtype=np.float64)
    coefficients = dctn(values, type=2, norm="ortho")
    wavelength = effective_wavelengths(values.shape, dx_km)
    masks = scale_masks(wavelength)
    components = {
        name: idctn(np.where(mask, coefficients, 0.0), type=2, norm="ortho")
        for name, mask in masks.items()
    }
    return ScaleDecomposition(
        values, coefficients, wavelength, components["system"],
        components["intermediate"], components["convective"]
    )


def spectral_power(decomposition: ScaleDecomposition) -> dict[str, float]:
    """Sum squared DCT coefficients over each scale band, as defined in Sect. 2.3."""
    masks = scale_masks(decomposition.wavelength_km)
    return {
        name: float(np.sum(np.square(decomposition.coefficients[mask])))
        for name, mask in masks.items()
    }
