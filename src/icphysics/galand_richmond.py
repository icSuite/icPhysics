"""Galand--Richmond proton-impact Hall and Pedersen conductance.

The parameterization implements equations 14--15 of Galand and Richmond
(2001), DOI 10.1029/1999JA002001. It requires the average energy and energy
flux of an incident Maxwellian proton distribution. The magnetic-field
magnitude must be evaluated at 110 km by the caller; this module does not
evaluate a field model.
"""

#%% Imports

import numpy as np


#%% Published model definition

GALAND_RICHMOND_MODEL_DOI = "10.1029/1999JA002001"
GALAND_RICHMOND_ENERGY_RANGE_KEV = (2.0, 40.0)
GALAND_RICHMOND_REFERENCE_FIELD_MICROTESLA = 54.0
GALAND_RICHMOND_FIELD_HEIGHT_KM = 110.0


#%% Numerical helpers

def _as_float64(value):
    """Convert numeric or masked input to float64, preserving missingness."""
    return np.ma.asarray(value, dtype=np.float64).filled(np.nan)


def _broadcast_inputs(*values):
    """Broadcast float64 inputs and give shape errors a model-specific message."""
    arrays = [_as_float64(value) for value in values]
    try:
        return np.broadcast_arrays(*arrays)
    except ValueError as error:
        raise ValueError(
            "all Galand--Richmond inputs must broadcast together"
        ) from error


#%% Public calculation

def galand_richmond_proton_conductance(
        mean_energy, energy_flux, magnetic_field):
    """Return proton-produced Hall and Pedersen conductance in siemens.

    Parameters
    ----------
    mean_energy : float or array
        Maxwellian average proton energy [keV].
    energy_flux : float or array
        Incident proton energy flux [mW m-2], numerically equal to
        ``erg cm-2 s-1``.
    magnetic_field : float or array
        Positive magnetic-field magnitude at 110 km [microtesla].

    Returns
    -------
    dict
        ``P`` and ``H`` are the proton-produced Pedersen and Hall conductance
        [S]. ``valid`` marks finite estimates with nonnegative flux, positive
        magnetic field, and mean energy inside the published 2--40 keV
        domain. ``within_model_domain`` describes the original energy input.

    Notes
    -----
    Inputs broadcast normally. Masked and nonfinite inputs are unavailable.
    Energies outside 2--40 keV are rejected rather than clipped. Zero energy
    flux is a valid no-precipitation case and returns exactly zero conductance.
    The published derivation assumes an isotropic downward-hemisphere
    Maxwellian proton population and vertical magnetic-field geometry. It
    gives no formal magnetic-field validity interval for equations 14--15, so
    positive finite field magnitudes are evaluated without clipping.

    These are proton-precipitation contributions only. They exclude electron
    precipitation and solar-EUV/background conductance. Galand and Richmond
    propose combining independently calculated electron and proton
    contributions, separately for Hall and Pedersen, by a root-sum-square
    approximation.
    """
    energy, flux, field = _broadcast_inputs(
        mean_energy, energy_flux, magnetic_field
    )

    minimum_energy, maximum_energy = GALAND_RICHMOND_ENERGY_RANGE_KEV
    within_model_domain = (
        np.isfinite(energy)
        & (energy >= minimum_energy)
        & (energy <= maximum_energy)
    )
    input_valid = (
        within_model_domain
        & np.isfinite(flux) & (flux >= 0)
        & np.isfinite(field) & (field > 0)
    )

    # Safe placeholders avoid warnings at invalid cells while the public
    # arrays remain unavailable there.
    safe_energy = np.where(input_valid, energy, minimum_energy)
    safe_flux = np.where(input_valid, flux, 0.0)
    safe_field = np.where(
        input_valid, field, GALAND_RICHMOND_REFERENCE_FIELD_MICROTESLA
    )

    field_ratio = (
        safe_field / GALAND_RICHMOND_REFERENCE_FIELD_MICROTESLA
    )
    square_root_flux = np.sqrt(safe_flux)

    # Galand and Richmond (2001), equations 14--15.
    pedersen = 5.7 * square_root_flux * field_ratio**(-1.45)
    hall = (
        2.6 * safe_energy**0.3 * square_root_flux
        * field_ratio**(-1.90)
    )

    valid = input_valid & np.isfinite(pedersen) & np.isfinite(hall)
    return {
        "P": np.where(valid, pedersen, np.nan),
        "H": np.where(valid, hall, np.nan),
        "valid": valid,
        "within_model_domain": within_model_domain,
        "input_energy": np.array(energy, dtype=np.float64, copy=True),
        "evaluated_energy": np.where(within_model_domain, energy, np.nan),
    }
