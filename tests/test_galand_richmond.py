"""Independent checks of Galand--Richmond proton conductance."""

import numpy as np

from icphysics import (
    GALAND_RICHMOND_ENERGY_RANGE_KEV,
    GALAND_RICHMOND_FIELD_HEIGHT_KM,
    GALAND_RICHMOND_MODEL_DOI,
    GALAND_RICHMOND_REFERENCE_FIELD_MICROTESLA,
    galand_richmond_proton_conductance,
)


def literal_galand_richmond(mean_energy, energy_flux, magnetic_field):
    """Literal published equations, independent of production helpers."""
    energy, flux, field = np.broadcast_arrays(
        np.asarray(mean_energy, dtype=np.float64),
        np.asarray(energy_flux, dtype=np.float64),
        np.asarray(magnetic_field, dtype=np.float64),
    )
    field_ratio = field / 54.0
    return {
        "P": 5.7 * np.sqrt(flux) * field_ratio**(-1.45),
        "H": (
            2.6 * energy**0.3 * np.sqrt(flux)
            * field_ratio**(-1.90)
        ),
    }


def test_published_constants_are_explicit():
    assert GALAND_RICHMOND_MODEL_DOI == "10.1029/1999JA002001"
    assert GALAND_RICHMOND_ENERGY_RANGE_KEV == (2.0, 40.0)
    assert GALAND_RICHMOND_REFERENCE_FIELD_MICROTESLA == 54.0
    assert GALAND_RICHMOND_FIELD_HEIGHT_KM == 110.0


def test_scalar_checkpoints_from_literal_published_equations():
    checkpoints = (
        (2.0, 1.0, 54.0, 5.7, 3.2009754746967825),
        (10.0, 4.0, 45.0, 14.84969925346463, 14.67059442928217),
        (40.0, 0.25, 65.0, 2.1781683570624017, 2.7642296163068814),
    )
    for energy, flux, field, expected_p, expected_h in checkpoints:
        actual = galand_richmond_proton_conductance(energy, flux, field)
        np.testing.assert_allclose(actual["P"], expected_p, rtol=2e-15)
        np.testing.assert_allclose(actual["H"], expected_h, rtol=2e-15)
        assert actual["valid"]


def test_direct_equation_parity_over_energy_flux_and_field_grid():
    energy = np.array([2.0, 8.0, 20.0, 40.0])[:, None, None]
    flux = np.array([0.0, 0.2, 3.0])[None, :, None]
    field = np.array([32.0, 54.0, 68.0])[None, None, :]
    expected = literal_galand_richmond(energy, flux, field)
    actual = galand_richmond_proton_conductance(energy, flux, field)

    assert actual["P"].shape == (4, 3, 3)
    np.testing.assert_allclose(actual["P"], expected["P"], rtol=2e-15)
    np.testing.assert_allclose(actual["H"], expected["H"], rtol=2e-15)
    assert np.all(actual["valid"])


def test_broadcasting_preserves_inputs_and_float64_outputs():
    energy = np.array([[2.0], [10.0]])
    flux = np.array([0.5, 1.0, 2.0])
    field = np.float32(47.0)
    original_energy = energy.copy()
    original_flux = flux.copy()

    actual = galand_richmond_proton_conductance(energy, flux, field)

    assert actual["P"].shape == (2, 3)
    assert actual["P"].dtype == np.float64
    assert actual["input_energy"].dtype == np.float64
    np.testing.assert_array_equal(energy, original_energy)
    np.testing.assert_array_equal(flux, original_flux)
    np.testing.assert_array_equal(
        actual["input_energy"], np.broadcast_to(energy, (2, 3))
    )


def test_masked_nonfinite_and_nonphysical_inputs_are_unavailable():
    energy = np.ma.array(
        [10.0, 10.0, np.nan, 1.999, 40.001, 10.0, 10.0],
        mask=[False, True, False, False, False, False, False],
    )
    flux = np.array([1.0, 1.0, 1.0, 1.0, 1.0, -0.1, 1.0])
    field = np.array([54.0, 54.0, 54.0, 54.0, 54.0, 54.0, 0.0])

    actual = galand_richmond_proton_conductance(energy, flux, field)

    np.testing.assert_array_equal(
        actual["valid"], [True, False, False, False, False, False, False]
    )
    assert np.all(np.isnan(actual["P"][1:]))
    assert np.all(np.isnan(actual["H"][1:]))
    assert np.isnan(actual["input_energy"][1])


def test_zero_flux_is_exactly_zero_inside_energy_domain():
    actual = galand_richmond_proton_conductance(
        [2.0, 10.0, 40.0], 0.0, 54.0
    )
    np.testing.assert_array_equal(actual["P"], np.zeros(3))
    np.testing.assert_array_equal(actual["H"], np.zeros(3))
    assert np.all(actual["valid"])


def test_energy_boundaries_are_inclusive_without_clipping():
    energy = np.array([1.999, 2.0, 40.0, 40.001])
    actual = galand_richmond_proton_conductance(energy, 1.0, 54.0)

    np.testing.assert_array_equal(
        actual["within_model_domain"], [False, True, True, False]
    )
    np.testing.assert_array_equal(actual["input_energy"], energy)
    assert np.isnan(actual["evaluated_energy"][0])
    np.testing.assert_array_equal(actual["evaluated_energy"][1:3], [2.0, 40.0])
    assert np.isnan(actual["evaluated_energy"][3])
    assert np.isnan(actual["P"][0]) and np.isnan(actual["P"][3])
    assert np.isfinite(actual["P"][1:3]).all()


def test_magnetic_field_uses_separate_published_scalings():
    lower_field = 35.0
    upper_field = 65.0
    lower = galand_richmond_proton_conductance(
        10.0, 1.0, lower_field
    )
    upper = galand_richmond_proton_conductance(
        10.0, 1.0, upper_field
    )

    np.testing.assert_allclose(
        upper["P"] / lower["P"], (upper_field / lower_field)**(-1.45)
    )
    np.testing.assert_allclose(
        upper["H"] / lower["H"], (upper_field / lower_field)**(-1.90)
    )


def test_nonbroadcastable_inputs_raise_model_specific_error():
    with np.testing.assert_raises_regex(
            ValueError, "Galand--Richmond inputs must broadcast"):
        galand_richmond_proton_conductance(
            np.ones((2, 3)), np.ones((4,)), 54.0
        )
