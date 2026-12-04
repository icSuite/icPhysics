"""Numerical implementation of the Zhang and Paxton (2008) model.

The implementation follows Appendix A in four stages:

1. broadcast and validate Kp, MLT, and MLAT;
2. use the tabulated Fourier series to obtain the four Epstein parameters at
   each MLT for all six fitted Kp bins;
3. evaluate each bin's latitude profile;
4. interpolate between neighboring bins (linearly in Kp for mean energy and
   linearly in the paper's hemispheric-power coordinate for energy flux).

Only :func:`zhang_paxton` is public. The private helpers keep the individual
scientific steps small enough to compare directly with the paper.
"""

from __future__ import annotations

from typing import TypeAlias

import numpy as np
import numpy.typing as npt

from .zhang_paxton_coefficients import (
    ENERGY_FLUX_COEFFICIENTS,
    KP_CENTERS,
    MEAN_ENERGY_COEFFICIENTS,
)

ArrayLike: TypeAlias = npt.ArrayLike
ModelOutput: TypeAlias = float | npt.NDArray[np.float64]

ZHANG_PAXTON_MODEL_DOI = "10.1016/j.jastp.2008.03.008"
ZHANG_PAXTON_COEFFICIENT_VERSION = "Zhang and Paxton (2008), Tables 1 and 2"
ZHANG_PAXTON_IMPLEMENTATION_VERSION = "ZhangPaxton2008-0.1.0 embedded in icPhysics"

# Tables 1 and 2 contain six cosine and six sine harmonics.
_HARMONICS = np.arange(1.0, 7.0)


def _hemispheric_power(kp: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Evaluate equations (1) and (2), used as the flux interpolation axis."""
    return np.where(
        kp <= 5.0,
        38.66 * np.exp(0.1967 * kp) - 33.99,
        4.592 * np.exp(0.4731 * kp) + 20.47,
    )


def _evaluate_kp_bins(
    coefficients: npt.NDArray[np.float64],
    angle: npt.NDArray[np.float64],
    co_magnetic_latitude: npt.NDArray[np.float64],
) -> npt.NDArray[np.float64]:
    """Evaluate all six fitted Kp-bin maps at every requested location.

    ``coefficients`` has axes ``(Kp bin, Fourier row, Epstein parameter)``.
    The returned array has shape ``(number of locations, six Kp bins)``.

    For each Epstein parameter ``P`` in ``(A, B, C, D)``, the paper models
    the MLT dependence as

    ``P(theta) = P0 + sum(Pcos[h] cos(h theta) + Psin[h] sin(h theta))``.

    Those four parameters then define the latitude-dependent Epstein profile.
    """
    # Flattening lets the same vectorized calculation handle scalars and
    # arbitrarily shaped broadcast grids. The public function restores the
    # broadcast shape after interpolation.
    flat_angle = angle.reshape(-1)
    flat_x = co_magnetic_latitude.reshape(-1)

    # ``phase`` is (location, harmonic). The two einsums contract the harmonic
    # axis and retain (location, Kp bin, Epstein parameter).
    phase = flat_angle[:, np.newaxis] * _HARMONICS[np.newaxis, :]
    parameters = coefficients[np.newaxis, :, 0, :].copy()
    parameters = parameters + np.einsum(
        "nh,khp->nkp", np.cos(phase), coefficients[:, 1:7, :]
    )
    parameters = parameters + np.einsum(
        "nh,khp->nkp", np.sin(phase), coefficients[:, 7:13, :]
    )

    a = parameters[:, :, 0]
    b = parameters[:, :, 1]
    c = parameters[:, :, 2]
    d = parameters[:, :, 3]
    x = flat_x[:, np.newaxis]

    # Evaluate
    # A exp((x-B)/C) / (1 + exp((x-B)/D))**2.
    #
    # Figure 5 uses x-B in both exponent arguments. Appendix A prints x-A in
    # the denominator, which conflicts with the figure and parameter
    # definitions and is treated here as a typographical error.
    numerator_exponent = (x - b) / c
    denominator_exponent = (x - b) / d

    # logaddexp(0, z) is a stable evaluation of log(1 + exp(z)); evaluating
    # the printed denominator directly can overflow far from the oval.
    log_shape = numerator_exponent - 2.0 * np.logaddexp(
        0.0, denominator_exponent
    )
    return a * np.exp(log_shape)


def _adjacent_bin_indices(
    kp: npt.NDArray[np.float64],
) -> tuple[npt.NDArray[np.intp], npt.NDArray[np.intp]]:
    """Return the two fitted Kp-bin centers surrounding each requested Kp.

    Kp 0 lies below the first center (0.75), while Kp 9 is the final center.
    Clipping the upper index therefore reproduces the paper's endpoint
    extrapolation/interpolation using the nearest pair of fitted bins.
    """
    upper = np.searchsorted(KP_CENTERS, kp, side="right")
    upper = np.clip(upper, 1, len(KP_CENTERS) - 1).astype(np.intp)
    return upper - 1, upper


def _interpolate(
    values: npt.NDArray[np.float64],
    kp: npt.NDArray[np.float64],
    *,
    nonlinear_flux: bool,
) -> npt.NDArray[np.float64]:
    """Interpolate bin values using the rule appropriate to each output.

    Mean energy is linear in Kp. Energy flux is linear in hemispheric power,
    whose nonlinear dependence on Kp is given by equations (1) and (2). This
    is the key distinction between steps 6 and 7 of Appendix A.
    """
    flat_kp = kp.reshape(-1)
    lower_index, upper_index = _adjacent_bin_indices(flat_kp)
    rows = np.arange(flat_kp.size)

    lower_kp = KP_CENTERS[lower_index]
    upper_kp = KP_CENTERS[upper_index]
    lower_value = values[rows, lower_index]
    upper_value = values[rows, upper_index]

    if nonlinear_flux:
        # Re-express Kp and its two neighboring centers in the paper's
        # hemispheric-power coordinate before calculating the weight.
        target = _hemispheric_power(flat_kp)
        lower_coordinate = _hemispheric_power(lower_kp)
        upper_coordinate = _hemispheric_power(upper_kp)
    else:
        target = flat_kp
        lower_coordinate = lower_kp
        upper_coordinate = upper_kp

    upper_weight = (target - lower_coordinate) / (
        upper_coordinate - lower_coordinate
    )
    return lower_value + upper_weight * (upper_value - lower_value)


def _as_scalar_or_array(
    value: npt.NDArray[np.float64],
) -> ModelOutput:
    """Match NumPy convention: return a Python float only for scalar input."""
    if value.shape == ():
        return float(value)
    return value


def zhang_paxton(
    kp: ArrayLike,
    mlt: ArrayLike,
    mlat: ArrayLike,
    *,
    clip: bool = True,
) -> tuple[ModelOutput, ModelOutput]:
    """Calculate precipitating-electron mean energy and energy flux.

    Parameters
    ----------
    kp
        Planetary K index in the inclusive range 0--9.
    mlt
        Magnetic local time in hours. Values are periodic and are wrapped
        modulo 24.
    mlat
        Magnetic latitude in degrees in the inclusive range -90--90. The
        published model is hemispherically symmetric and uses ``abs(mlat)``.
        The empirical fit is intended for the high-latitude auroral region;
        low-latitude values are accepted for gridded calculations but are not
        physically validated.
    clip
        If true, clip negative outputs from the published low-Kp
        extrapolation to zero. Set false to reproduce the raw equations.

    Returns
    -------
    mean_energy, energy_flux
        Electron mean energy in keV and electron energy flux in
        erg cm^-2 s^-1. The latter is numerically equal to mW m^-2.
        Scalar inputs return floats; array-like inputs follow NumPy
        broadcasting.

    Notes
    -----
    This implements Tables 1 and 2 and Appendix A of Zhang and Paxton
    (2008), doi:10.1016/j.jastp.2008.03.008. Internally, latitude is expressed
    as co-magnetic latitude ``x = 90 - abs(mlat)`` because that is the
    independent variable used by the paper's Epstein function.
    """
    kp_array, mlt_array, mlat_array = np.broadcast_arrays(
        np.asarray(kp, dtype=float),
        np.asarray(mlt, dtype=float),
        np.asarray(mlat, dtype=float),
    )

    for name, value in (
        ("kp", kp_array),
        ("mlt", mlt_array),
        ("mlat", mlat_array),
    ):
        if not np.all(np.isfinite(value)):
            raise ValueError(f"{name} must contain only finite values")

    if np.any((kp_array < 0.0) | (kp_array > 9.0)):
        raise ValueError("kp must be in the inclusive range 0 to 9")
    if np.any((mlat_array < -90.0) | (mlat_array > 90.0)):
        raise ValueError("mlat must be in the inclusive range -90 to 90 degrees")

    # The Fourier series uses an angle that advances by 2π in 24 MLT hours.
    angle = np.mod(mlt_array, 24.0) * (2.0 * np.pi / 24.0)
    co_magnetic_latitude = 90.0 - np.abs(mlat_array)

    # Evaluate the two published tables at all six Kp-bin centers before
    # applying their different interpolation rules.
    energy_bins = _evaluate_kp_bins(
        MEAN_ENERGY_COEFFICIENTS, angle, co_magnetic_latitude
    )
    flux_bins = _evaluate_kp_bins(
        ENERGY_FLUX_COEFFICIENTS, angle, co_magnetic_latitude
    )

    mean_energy = _interpolate(
        energy_bins, kp_array, nonlinear_flux=False
    ).reshape(kp_array.shape)
    energy_flux = _interpolate(
        flux_bins, kp_array, nonlinear_flux=True
    ).reshape(kp_array.shape)

    if clip:
        mean_energy = np.maximum(mean_energy, 0.0)
        energy_flux = np.maximum(energy_flux, 0.0)

    return _as_scalar_or_array(mean_energy), _as_scalar_or_array(energy_flux)
