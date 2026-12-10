"""Single-mode limiting cases: derivations.md Sec. 11, rows 1-7, 13 (Sec. 8) and 17."""

import numpy as np
import pytest
from scipy.optimize import minimize_scalar

from src import theory
from src.config import DELTA0_GRID, ETA_GRID, R_GRID, THETA_GRID

JITTERS = THETA_GRID[THETA_GRID > 0]


def argmin_r(func):
    """Continuous bounded minimizer on r in [0, 3]."""
    res = minimize_scalar(func, bounds=(0.0, 3.0), method="bounded", options={"xatol": 1e-9})
    assert res.success
    return res.x


def test_no_squeezing():
    eta, theta, d0 = np.meshgrid([0.0, *ETA_GRID], THETA_GRID, DELTA0_GRID)
    np.testing.assert_allclose(theory.mean_variance(0.0, eta, theta, d0), 1.0, rtol=1e-14)


def test_total_loss():
    r, theta, d0 = np.meshgrid(R_GRID, THETA_GRID, DELTA0_GRID)
    np.testing.assert_allclose(theory.mean_variance(r, 0.0, theta, d0), 1.0, rtol=1e-14)


def test_ideal_squeezing():
    np.testing.assert_allclose(
        theory.mean_variance(R_GRID, 1.0, 0.0), np.exp(-2 * R_GRID), rtol=1e-13
    )


def test_loss_only():
    r, eta = np.meshgrid(R_GRID, ETA_GRID)
    np.testing.assert_allclose(
        theory.mean_variance(r, eta, 0.0), eta * np.exp(-2 * r) + 1 - eta, rtol=1e-13
    )


@pytest.mark.parametrize("theta", JITTERS)
def test_optimal_r(theta):
    for eta in ETA_GRID:
        r_num = argmin_r(lambda r: theory.mean_variance(r, eta, theta))
        assert r_num == pytest.approx(theory.r_opt(theta), abs=1e-4)
        assert theory.mean_variance(r_num, eta, theta) == pytest.approx(
            theory.v_min(eta, theta), rel=1e-8
        )


def test_optimal_r_without_jitter():
    """No finite optimum at theta = 0: <V> keeps falling with r."""
    assert theory.r_opt(0.0) == np.inf
    for eta in ETA_GRID:
        assert np.all(np.diff(theory.mean_variance(R_GRID, eta, 0.0)) < 0)


def test_small_jitter_limit():
    r, eta, theta = np.meshgrid(R_GRID, ETA_GRID, [1e-4, 1e-3, *JITTERS])
    exact = theory.mean_variance(r, eta, theta)
    rel = (theory.mean_variance_small_theta(r, eta, theta) - exact) / exact
    assert np.all(rel >= 0)
    assert np.all(rel <= 1.1 * theta**2)


def test_squeezing_db():
    """Sec. 1: 10 log10(e^{2r}) ~ 8.686 r dB, so r = ln(10) / 2 is exactly 10 dB."""
    assert theory.squeezing_db(0.0) == 0.0
    assert theory.squeezing_db(np.log(10) / 2) == pytest.approx(10.0, rel=1e-14)
    assert round(float(theory.squeezing_db(1.0)), 3) == 8.686
    v_sq, v_anti = theory.squeezed_variances(R_GRID)
    np.testing.assert_allclose(theory.squeezing_db(R_GRID), -10 * np.log10(v_sq), atol=1e-12)
    np.testing.assert_allclose(theory.squeezing_db(R_GRID), 10 * np.log10(v_anti), atol=1e-12)


def test_minimum_uncertainty():
    v_x, v_p = theory.squeezed_variances(R_GRID)
    np.testing.assert_allclose(v_x * v_p, 1.0, rtol=1e-14)


def test_variance_forms_agree():
    """(2.2) with delta = zeta - phi/2 equals (4.2)."""
    r, phi, zeta = np.meshgrid(R_GRID, np.linspace(0, 2 * np.pi, 7), np.linspace(-2, 2, 9))
    np.testing.assert_allclose(
        theory.quadrature_variance(r, phi, zeta),
        theory.rotated_variance(r, zeta - phi / 2),
        rtol=1e-9,
    )


def test_static_offset():
    r, eta, theta = np.meshgrid(R_GRID, ETA_GRID, THETA_GRID)
    eq_6_2 = eta * (np.cosh(2 * r) - np.exp(-2 * theta**2) * np.sinh(2 * r)) + 1 - eta
    np.testing.assert_allclose(theory.mean_variance(r, eta, theta, 0.0), eq_6_2, rtol=1e-10)

    for theta in JITTERS:
        optima = [theory.r_opt(theta, d0) for d0 in DELTA0_GRID]
        assert np.all(np.diff(optima) < 0)
        for d0, expected in zip(DELTA0_GRID, optima):
            r_num = argmin_r(lambda r: theory.mean_variance(r, 0.7, theta, d0))
            assert r_num == pytest.approx(expected, abs=1e-4)
            assert theory.mean_variance(r_num, 0.7, theta, d0) == pytest.approx(
                theory.v_min(0.7, theta, d0), rel=1e-8
            )


def test_large_offset_means_no_squeezing():
    """|delta0| >= pi/4: the optimum is r = 0 (Sec. 8.1)."""
    for d0 in (np.pi / 4, 1.0, np.pi / 2):
        assert theory.r_opt(0.02, d0) == 0.0
        assert theory.v_min(0.7, 0.02, d0) == pytest.approx(1.0)
        assert np.all(np.diff(theory.mean_variance(R_GRID, 0.7, 0.02, d0)) > 0)


# --- Row 13, test_worked_examples: tables of Secs. 8, 8.1, 8.2 ---------------


@pytest.mark.parametrize(
    "theta_mrad, eta, r, inj_db, vmin, obs_db, vmin_small",
    [
        (30, 1.0, 1.7533, 15.23, 0.05995, 12.22, 0.06000),
        (30, 0.7, 1.7533, 15.23, 0.34196, 4.66, 0.34200),
        (10, 0.9, 2.3026, 20.00, 0.11800, 9.28, 0.11800),
        (50, 0.9, 1.4979, 13.01, 0.18978, 7.22, 0.19000),
        (20, 1.0, 1.9560, 16.99, 0.03998, 13.98, 0.04000),
    ],
)
def test_worked_examples_sec8(theta_mrad, eta, r, inj_db, vmin, obs_db, vmin_small):
    theta = theta_mrad * 1e-3
    v = theory.v_min(eta, theta)
    assert round(float(theory.r_opt(theta)), 4) == r
    assert round(float(theory.squeezing_db(theory.r_opt(theta))), 2) == inj_db
    assert round(float(v), 5) == vmin
    assert round(float(-10 * np.log10(v)), 2) == obs_db
    assert round(1 - eta + 2 * eta * theta, 5) == vmin_small


@pytest.mark.parametrize(
    "d0_mrad, r, inj_db, v1, obs1, v07, obs07, v_small",
    [
        (0, 1.9560, 16.99, 0.03998, 13.98, 0.32799, 4.84, 0.04000),
        (10, 1.9002, 16.51, 0.04470, 13.50, 0.33129, 4.80, 0.04472),
        (20, 1.7827, 15.48, 0.05653, 12.48, 0.33957, 4.69, 0.05657),
        (30, 1.6612, 14.43, 0.07203, 11.42, 0.35042, 4.55, 0.07211),
        (50, 1.4604, 12.68, 0.10747, 9.69, 0.37523, 4.26, 0.10770),
    ],
)
def test_worked_examples_sec8_1(d0_mrad, r, inj_db, v1, obs1, v07, obs07, v_small):
    theta, d0 = 0.020, d0_mrad * 1e-3
    assert round(float(theory.r_opt(theta, d0)), 4) == r
    assert round(float(theory.squeezing_db(theory.r_opt(theta, d0))), 2) == inj_db
    for eta, v_ref, obs_ref in ((1.0, v1, obs1), (0.7, v07, obs07)):
        v = theory.v_min(eta, theta, d0)
        assert round(float(v), 5) == v_ref
        assert round(float(-10 * np.log10(v)), 2) == obs_ref
    assert round(2 * float(np.hypot(theta, d0)), 5) == v_small


@pytest.mark.parametrize(
    "r, eta, sq_db, anti_db", [(1.9457, 0.63, 4.03, 14.94), (1.9572, 0.77, 5.84, 15.89)]
)
def test_worked_examples_sec8_2(r, eta, sq_db, anti_db):
    """Model columns of the LIGO O4 table; delta0 = pi/2 gives the anti-squeezed axis."""
    sq = theory.mean_variance(r, eta, 0.020)
    anti = theory.mean_variance(r, eta, 0.020, np.pi / 2)
    assert round(float(-10 * np.log10(sq)), 2) == sq_db
    assert round(float(10 * np.log10(anti)), 2) == anti_db
