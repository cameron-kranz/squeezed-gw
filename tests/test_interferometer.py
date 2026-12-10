"""Interferometer limiting cases: derivations.md Sec. 11, rows 8-13, 15, 16, 18, 19."""

import numpy as np
import pytest

from src import theory
from src.config import (
    DELTA0_GRID,
    ETA_GRID,
    F_GRID,
    LOSS_SPLIT,
    PARAMS,
    R_GRID,
    SEED,
    THETA_GRID,
)

MODES = ("FIS", "FDS")
SPLITS = (0.0, 0.5, 1.0)
OMEGA = 2 * np.pi * F_GRID


def ratio(Omega, r, eta_inj, eta_ro, theta, delta0=0.0, mode="FIS"):
    """S_h relative to the unsqueezed spectrum of the same detector."""
    return theory.strain_psd(
        Omega, PARAMS, r, eta_inj, eta_ro, theta, delta0, mode
    ) / theory.strain_psd_unsqueezed(Omega, PARAMS, eta_ro)


def test_parameter_values():
    """Computed entries of the Sec. 10 parameter table."""
    assert theory.i_sql(PARAMS) == pytest.approx(1.41e4, rel=5e-3)
    assert theory.mirror_transmissivity(PARAMS) == pytest.approx(0.0335, abs=5e-5)
    assert theory.arm_power(PARAMS) == pytest.approx(840e3, rel=5e-3)
    # sqrt(8 hbar / 40 kg) / (2 pi 100 rad/s * 4000 m), evaluated separately.
    # abs=0: approx's default absolute tolerance (1e-12) would accept anything here.
    assert theory.h_sql(2 * np.pi * 100, PARAMS) == pytest.approx(1.8273e-24, rel=1e-4, abs=0)


@pytest.mark.parametrize("mode", MODES)
def test_unsqueezed_spectrum(mode):
    K = theory.kappa(OMEGA, PARAMS)
    eq_9_4 = theory.h_sql(OMEGA, PARAMS) ** 2 / 2 * (1 / K + K)
    np.testing.assert_allclose(theory.strain_psd_unsqueezed(OMEGA, PARAMS), eq_9_4, rtol=1e-12)
    for eta_inj in ETA_GRID:
        for eta_ro in ETA_GRID:
            np.testing.assert_allclose(
                ratio(OMEGA, 0.0, eta_inj, eta_ro, 0.03, 0.02, mode), 1.0, rtol=1e-13
            )


def test_sql_bound():
    sql2 = theory.h_sql(OMEGA, PARAMS) ** 2
    assert np.all(theory.strain_psd_unsqueezed(OMEGA, PARAMS) >= sql2 * (1 - 1e-12))
    touch = 2 * np.pi * 100.0
    assert theory.kappa(touch, PARAMS) == pytest.approx(1.0, rel=1e-12)
    assert theory.strain_psd_unsqueezed(touch, PARAMS) == pytest.approx(
        theory.h_sql(touch, PARAMS) ** 2, rel=1e-12, abs=0
    )


def test_fds_broadband():
    for r in R_GRID:
        np.testing.assert_allclose(
            ratio(OMEGA, r, 1.0, 1.0, 0.0, mode="FDS"), np.exp(-2 * r), rtol=1e-12
        )


def test_fis_limits():
    for r in (0.5, 1.0, 2.0, 3.0):
        high, low = 2 * np.pi * 1e5, 2 * np.pi * 0.1
        assert ratio(high, r, 1.0, 1.0, 0.0) == pytest.approx(np.exp(-2 * r), rel=1e-6)
        assert ratio(low, r, 1.0, 1.0, 0.0) == pytest.approx(np.exp(2 * r), rel=1e-6)


def test_fis_hurts_where_radiation_pressure_dominates():
    """Sec. 9: for K >= 1 (f <= 100 Hz) any FIS raises the noise."""
    f = np.append(np.geomspace(10, 100, 50, endpoint=False), 100.0)
    Om, r, eta, theta = np.meshgrid(2 * np.pi * f, R_GRID[1:], ETA_GRID, THETA_GRID)
    eta_inj, eta_ro = theory.loss_split(eta, LOSS_SPLIT)
    assert np.all(ratio(Om, r, eta_inj, eta_ro, theta) > 1)


def test_fds_matches_variance():
    Om, r, eta = np.meshgrid(OMEGA[::20], R_GRID, ETA_GRID)
    for theta in THETA_GRID:
        for d0 in DELTA0_GRID:
            np.testing.assert_allclose(
                ratio(Om, r, eta, 1.0, theta, d0, "FDS"),
                theory.mean_variance(r, eta, theta, d0),
                rtol=1e-12,
            )


@pytest.mark.parametrize("mode", MODES)
def test_effective_efficiency(mode):
    rng = np.random.default_rng(SEED)
    n = 5000
    Om = 2 * np.pi * 10 ** rng.uniform(1, np.log10(5000), n)
    eta_inj, eta_ro = 1 - rng.uniform(0, 0.99, (2, n))
    r, theta, d0 = rng.uniform(0, 3, n), rng.uniform(0, 0.05, n), rng.uniform(-0.05, 0.05, n)
    lam = np.pi / 2 if mode == "FIS" else -theory.phi(Om, PARAMS)
    B = theory.mean_variance(r, 1.0, theta, theory.phi(Om, PARAMS) + lam + d0)
    eff = theory.eta_eff(Om, PARAMS, eta_inj, eta_ro)
    np.testing.assert_allclose(
        ratio(Om, r, eta_inj, eta_ro, theta, d0, mode), eff * B + 1 - eff, rtol=1e-12
    )


def test_eta_eff_limits():
    for s in SPLITS:
        eta_inj, eta_ro = theory.loss_split(ETA_GRID, s)
        high = theory.eta_eff(2 * np.pi * 5000, PARAMS, eta_inj, eta_ro)
        low = theory.eta_eff(2 * np.pi * 10, PARAMS, eta_inj, eta_ro)
        np.testing.assert_allclose(high, ETA_GRID, rtol=1e-6)
        np.testing.assert_allclose(low, eta_inj, rtol=1e-4)


def test_loss_split_valid():
    for s in SPLITS:
        eta_inj, eta_ro = theory.loss_split(ETA_GRID, s)
        for e in (eta_inj, eta_ro):
            assert np.all((e > 0) & (e <= 1))
        np.testing.assert_allclose(eta_inj * eta_ro, ETA_GRID, rtol=1e-14)
        assert theory.loss_split(1.0, s) == (1.0, 1.0)

        Om, r, eta, theta = np.meshgrid(OMEGA[::10], R_GRID, ETA_GRID, THETA_GRID)
        ei, eo = theory.loss_split(eta, s)
        for mode in MODES:
            assert np.all(theory.strain_psd(Om, PARAMS, r, ei, eo, theta, mode=mode) > 0)


@pytest.mark.parametrize("bad", [0.0, -0.1, 1.087, np.nan])
def test_invalid_efficiency_rejected(bad):
    with pytest.raises(ValueError):
        theory.strain_psd(OMEGA, PARAMS, 1.0, bad, 0.9, 0.0)
    with pytest.raises(ValueError):
        theory.strain_psd(OMEGA, PARAMS, 1.0, 0.9, bad, 0.0)


def test_invalid_mode_rejected():
    with pytest.raises(ValueError):
        theory.strain_psd(OMEGA, PARAMS, 1.0, 0.9, 0.9, 0.0, mode="fds")


@pytest.mark.parametrize(
    "f, K, db_inj, db_ro, db_base, eff",
    [
        (10, 198, 4.93, 15.23, 7.25, 0.8367),
        (30, 20.4, 4.93, 15.09, 7.24, 0.8363),
        (100, 1, 4.93, 6.96, 5.84, 0.7623),
        (1000, 2.0e-4, 4.93, 4.93, 4.93, 0.7000),
        (5000, 3.2e-7, 4.93, 4.93, 4.93, 0.7000),
    ],
)
def test_worked_examples_sec9(f, K, db_inj, db_ro, db_base, eff):
    Om = 2 * np.pi * f
    assert theory.kappa(Om, PARAMS) == pytest.approx(K, rel=0.011)
    for s, expected in ((1.0, db_inj), (0.0, db_ro), (0.5, db_base)):
        eta_inj, eta_ro = theory.loss_split(0.7, s)
        gain = theory.improvement_db(
            theory.strain_psd_unsqueezed(Om, PARAMS, eta_ro),
            theory.strain_psd(Om, PARAMS, 1.7533, eta_inj, eta_ro, 0.0, mode="FDS"),
        )
        assert round(float(gain), 2) == expected
    assert round(float(theory.eta_eff(Om, PARAMS, *theory.loss_split(0.7))), 4) == eff


# --- Row 19 -----------------------------------------------------------------


def averaged_input_covariance(r, lam, theta, delta0, nodes=40):
    """<R(lam + delta) diag(e^-2r, e^2r) R^T> with delta ~ N(delta0, theta^2).

    The average is done by Gauss-Hermite quadrature, so e^{-2 theta^2} never appears.
    """
    x, w = np.polynomial.hermite.hermgauss(nodes)
    cov = np.zeros((2, 2))
    for xi, wi in zip(x, w / np.sqrt(np.pi)):
        angle = lam + delta0 + np.sqrt(2) * theta * xi
        c, s = np.cos(angle), np.sin(angle)
        R = np.array([[c, -s], [s, c]])
        cov += wi * R @ np.diag([np.exp(-2 * r), np.exp(2 * r)]) @ R.T
    return cov


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("delta0", [0.0, 0.030])
@pytest.mark.parametrize("theta", [0.0, 0.020, 0.050, 0.3])
def test_covariance_propagation(mode, theta, delta0):
    """(9.6) against direct propagation of the (a1, a2) covariance matrix."""
    for f in (10.0, 30.0, 70.0, 100.0, 150.0, 1000.0, 5000.0):
        Om = 2 * np.pi * f
        K = theory.kappa(Om, PARAMS)
        lam = np.pi / 2 if mode == "FIS" else -np.arctan2(1.0, K)
        to_output = np.array([-K, 1.0])  # b2 = a2 - K a1
        signal = np.sqrt(2 * K) / theory.h_sql(Om, PARAMS)  # db2/dh
        for r in (0.0, 0.5, 1.7533, 3.0):
            cov_in = averaged_input_covariance(r, lam, theta, delta0)
            for eta_inj, eta_ro in ((1.0, 1.0), (0.7, 1.0), (1.0, 0.7), (0.8, 0.6)):
                cov = eta_inj * cov_in + (1 - eta_inj) * np.eye(2)
                noise = eta_ro * to_output @ cov @ to_output + (1 - eta_ro)
                expected = noise / (eta_ro * signal**2)
                actual = theory.strain_psd(Om, PARAMS, r, eta_inj, eta_ro, theta, delta0, mode)
                assert actual == pytest.approx(expected, rel=1e-10, abs=0)
