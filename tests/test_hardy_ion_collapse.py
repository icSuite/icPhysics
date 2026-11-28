"""Tests for the latitude-independent Hardy ion mean-energy model."""

import numpy as np
import pytest

from icphysics import (
    HARDY_ION_LATITUDE_RANGE_DEGREES,
    collapsed_hardy_ion_energy_flux_weighted,
    hardy_ion_precipitation,
)
from icphysics.hardy import _collapsed_hardy_ion_mlt_profile


def literal_area_energy_flux_weighted_collapse(kp, mlt, latitude_step):
    """Independent literal transcription of the documented reduction."""

    lower, upper = HARDY_ION_LATITUDE_RANGE_DEGREES
    cell_count = int(round((upper - lower) / latitude_step))
    edges = np.linspace(lower, upper, cell_count + 1)
    latitude = (edges[:-1] + edges[1:]) / 2
    radians = np.deg2rad(edges)
    area = np.sin(radians[1:]) - np.sin(radians[:-1])

    local = hardy_ion_precipitation(kp, mlt, latitude)
    weights = area * local["energy_flux"]
    energy = np.sum(weights * local["mean_energy"]) / np.sum(weights)
    spread = np.sqrt(
        np.sum(weights * (local["mean_energy"] - energy) ** 2)
        / np.sum(weights)
    )
    return energy, spread


def test_literal_energy_flux_weighted_calculation_and_structural_spread():
    expected_energy, expected_spread = literal_area_energy_flux_weighted_collapse(
        2.5, 6.0, 5.0
    )
    actual = collapsed_hardy_ion_energy_flux_weighted(
        2.5, 6.0, latitude_step=5.0, mlt_step=6.0
    )

    np.testing.assert_allclose(actual["energy"], expected_energy, rtol=2e-15)
    np.testing.assert_allclose(
        actual["energy_spread"], expected_spread, rtol=2e-15
    )
    for name in ("energy", "energy_spread", "kp", "mlt", "valid"):
        assert isinstance(actual[name], np.ndarray)
        assert actual[name].shape == ()
    assert actual["valid"]


def test_energy_flux_weighting_is_not_number_flux_weighting():
    lower, upper = HARDY_ION_LATITUDE_RANGE_DEGREES
    edges = np.linspace(lower, upper, 9)
    latitude = (edges[:-1] + edges[1:]) / 2
    area = np.diff(np.sin(np.deg2rad(edges)))
    local = hardy_ion_precipitation(4, 21, latitude)

    energy_flux_weighted = np.average(
        local["mean_energy"], weights=area * local["energy_flux"]
    )
    number_flux_weighted = np.average(
        local["mean_energy"], weights=area * local["number_flux"]
    )
    actual = collapsed_hardy_ion_energy_flux_weighted(
        4, 21, latitude_step=5, mlt_step=3
    )

    np.testing.assert_allclose(actual["energy"], energy_flux_weighted)
    assert not np.isclose(actual["energy"], number_flux_weighted)


def test_api_removes_mlat_and_broadcasts_kp_with_mlt():
    result = collapsed_hardy_ion_energy_flux_weighted(
        np.array([0.0, 2.5, 6.0])[:, None],
        np.array([0.0, 6.0, 12.0, 18.0])[None, :],
        latitude_step=10.0,
        mlt_step=6.0,
    )

    assert set(result) == {"energy", "energy_spread", "kp", "mlt", "valid"}
    for name in ("energy", "energy_spread", "kp", "mlt", "valid"):
        assert result[name].shape == (3, 4)
    assert result["valid"].all()
    assert np.all(result["energy"] > 0)
    assert np.all(result["energy_spread"] >= 0)


def test_periodic_mlt_and_hardy_kp_clipping_semantics():
    result = collapsed_hardy_ion_energy_flux_weighted(
        [-2.0, 0.0, 2.5, 8.0, 6.0],
        [-1.0, 23.0, 30.0, 12.0, 12.0],
        latitude_step=10.0,
        mlt_step=1.0,
    )

    np.testing.assert_allclose(result["energy"][0], result["energy"][1])
    np.testing.assert_allclose(result["energy"][3], result["energy"][4])
    np.testing.assert_allclose(result["kp"], [0.0, 0.0, 2.5, 6.0, 6.0])
    np.testing.assert_allclose(result["mlt"], [23.0, 23.0, 6.0, 12.0, 12.0])

    expected_fractional, _ = literal_area_energy_flux_weighted_collapse(
        2.5, 6.0, 10.0
    )
    np.testing.assert_allclose(result["energy"][2], expected_fractional)


def test_masked_nonfinite_inputs_remain_unavailable():
    kp = np.ma.array(
        [2.0, 2.0, np.nan, np.inf, 2.0],
        mask=[False, True, False, False, False],
    )
    result = collapsed_hardy_ion_energy_flux_weighted(
        kp,
        [0.0, 0.0, 0.0, 0.0, np.nan],
        latitude_step=10.0,
        mlt_step=6.0,
    )

    np.testing.assert_array_equal(
        result["valid"], [True, False, False, False, False]
    )
    assert np.isfinite(result["energy"][0])
    assert np.isnan(result["energy"][1:]).all()
    assert np.isnan(result["energy_spread"][1:]).all()
    assert np.isnan(result["kp"][1:]).all()


def test_cached_profile_is_reused_for_identical_scientific_settings():
    _collapsed_hardy_ion_mlt_profile.cache_clear()
    settings = {"latitude_step": 10.0, "mlt_step": 6.0}

    collapsed_hardy_ion_energy_flux_weighted(2.5, 0.0, **settings)
    after_first = _collapsed_hardy_ion_mlt_profile.cache_info()
    collapsed_hardy_ion_energy_flux_weighted(2.5, 12.0, **settings)
    after_second = _collapsed_hardy_ion_mlt_profile.cache_info()

    assert after_first.misses == 1
    assert after_second.misses == 1
    assert after_second.hits == after_first.hits + 1
    _collapsed_hardy_ion_mlt_profile.cache_clear()


@pytest.mark.parametrize("mlt_step", [0, -1, np.nan, 5])
def test_invalid_mlt_profile_step_is_rejected(mlt_step):
    with pytest.raises(ValueError):
        collapsed_hardy_ion_energy_flux_weighted(2, 0, mlt_step=mlt_step)


@pytest.mark.parametrize("latitude_step", [0, -1, np.nan, 3])
def test_invalid_latitude_step_is_rejected(latitude_step):
    with pytest.raises(ValueError):
        collapsed_hardy_ion_energy_flux_weighted(
            2, 0, latitude_step=latitude_step
        )
