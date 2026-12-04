"""Public-API, numerical-regression, symmetry, and validation tests."""

import numpy as np
import pytest

from icphysics import zhang_paxton


@pytest.mark.parametrize(
    ("kp", "mlt", "mlat", "expected_energy", "expected_flux"),
    [
        (5.0, 0.0, 65.0, 6.234611616538372, 5.893099675186057),
        (2.0, 4.75, 68.6, 4.873260294300526, 2.181788322944010),
        (9.0, 12.0, 70.0, 2.5358445756604655, 2.116883158001164),
        (0.75, 6.0, 72.0, 3.1028595024901344, 0.9977102270141983),
    ],
)
def test_scalar_regression_values(
    kp: float,
    mlt: float,
    mlat: float,
    expected_energy: float,
    expected_flux: float,
) -> None:
    # These values lock the end-to-end calculation, not just individual table
    # entries. Any intentional scientific change must update them explicitly.
    energy, flux = zhang_paxton(kp, mlt, mlat, clip=False)

    assert isinstance(energy, float)
    assert isinstance(flux, float)
    assert energy == pytest.approx(expected_energy, rel=1e-13)
    assert flux == pytest.approx(expected_flux, rel=1e-13)


def test_broadcast_output_shape() -> None:
    mlt = np.arange(24.0)[None, :]
    mlat = np.arange(50.0, 90.0)[:, None]

    energy, flux = zhang_paxton(5.0, mlt, mlat)

    assert isinstance(energy, np.ndarray)
    assert isinstance(flux, np.ndarray)
    assert energy.shape == (40, 24)
    assert flux.shape == (40, 24)
    assert np.all(np.isfinite(energy))
    assert np.all(np.isfinite(flux))


def test_kp_can_broadcast_with_location() -> None:
    kp = np.array([0.0, 3.0, 6.0, 9.0])
    energy, flux = zhang_paxton(kp, 0.0, 70.0)

    assert energy.shape == (4,)
    assert flux.shape == (4,)


def test_model_is_hemispherically_symmetric() -> None:
    north = zhang_paxton(5.0, np.arange(24.0), 67.0)
    south = zhang_paxton(5.0, np.arange(24.0), -67.0)

    np.testing.assert_allclose(north[0], south[0], rtol=0.0, atol=0.0)
    np.testing.assert_allclose(north[1], south[1], rtol=0.0, atol=0.0)


def test_mlt_is_periodic() -> None:
    base = zhang_paxton(3.0, np.array([0.0, 6.0, 23.5]), 70.0)
    wrapped = zhang_paxton(3.0, np.array([24.0, 30.0, -0.5]), 70.0)

    np.testing.assert_allclose(base[0], wrapped[0], rtol=0.0, atol=1e-14)
    np.testing.assert_allclose(base[1], wrapped[1], rtol=0.0, atol=1e-14)


def test_kp_endpoints_are_finite() -> None:
    for kp in (0.0, 9.0):
        energy, flux = zhang_paxton(kp, np.arange(24.0), 70.0)
        assert np.all(np.isfinite(energy))
        assert np.all(np.isfinite(flux))


def test_full_input_domain_is_numerically_finite() -> None:
    kp = np.linspace(0.0, 9.0, 10)[:, None, None]
    mlt = np.linspace(0.0, 24.0, 25)[None, :, None]
    mlat = np.linspace(-90.0, 90.0, 19)[None, None, :]

    energy, flux = zhang_paxton(kp, mlt, mlat, clip=False)

    assert np.all(np.isfinite(energy))
    assert np.all(np.isfinite(flux))


def test_default_clips_negative_low_kp_extrapolation() -> None:
    raw_energy, raw_flux = zhang_paxton(0.0, 0.0, 65.0, clip=False)
    energy, flux = zhang_paxton(0.0, 0.0, 65.0)

    assert raw_energy < 0.0
    assert raw_flux < 0.0
    assert energy == 0.0
    assert flux == 0.0


@pytest.mark.parametrize(
    ("kp", "mlt", "mlat", "message"),
    [
        (-0.01, 0.0, 70.0, "kp"),
        (9.01, 0.0, 70.0, "kp"),
        (5.0, 0.0, -90.01, "mlat"),
        (5.0, 0.0, 90.01, "mlat"),
        (np.nan, 0.0, 70.0, "kp"),
        (5.0, np.inf, 70.0, "mlt"),
        (5.0, 0.0, np.nan, "mlat"),
    ],
)
def test_invalid_inputs_raise(
    kp: float,
    mlt: float,
    mlat: float,
    message: str,
) -> None:
    with pytest.raises(ValueError, match=message):
        zhang_paxton(kp, mlt, mlat)
