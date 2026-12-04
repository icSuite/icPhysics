"""Integrity checks for the coefficient transcription and tensor layout."""

import numpy as np

from icphysics.zhang_paxton_coefficients import (
    ENERGY_FLUX_COEFFICIENTS,
    KP_CENTERS,
    MEAN_ENERGY_COEFFICIENTS,
)


def test_coefficient_table_shapes() -> None:
    assert KP_CENTERS.shape == (6,)
    assert ENERGY_FLUX_COEFFICIENTS.shape == (6, 13, 4)
    assert MEAN_ENERGY_COEFFICIENTS.shape == (6, 13, 4)


def test_selected_table_1_energy_flux_coefficients() -> None:
    np.testing.assert_array_equal(
        ENERGY_FLUX_COEFFICIENTS[0, 0],
        [3.2402978, 18.2216470, 2.8442195, 1.8336810],
    )
    np.testing.assert_array_equal(
        ENERGY_FLUX_COEFFICIENTS[3, 7],
        [-1.0729358, 1.0434480, 0.4866616, -0.2832799],
    )
    np.testing.assert_array_equal(
        ENERGY_FLUX_COEFFICIENTS[5, 12],
        [0.9162504, -0.7857376, -0.2456667, 0.2985601],
    )


def test_selected_table_2_mean_energy_coefficients() -> None:
    np.testing.assert_array_equal(
        MEAN_ENERGY_COEFFICIENTS[0, 0],
        [7.5088404, 18.6229300, 3.2261931, 1.8188745],
    )
    np.testing.assert_array_equal(
        MEAN_ENERGY_COEFFICIENTS[2, 1],
        [3.1305259, 6.4013028, 1.3105747, -0.7704928],
    )
    np.testing.assert_array_equal(
        MEAN_ENERGY_COEFFICIENTS[5, 12],
        [0.4769764, -0.2683708, -0.5264568, 0.1440127],
    )


def test_coefficient_tables_are_read_only() -> None:
    assert not KP_CENTERS.flags.writeable
    assert not ENERGY_FLUX_COEFFICIENTS.flags.writeable
    assert not MEAN_ENERGY_COEFFICIENTS.flags.writeable
