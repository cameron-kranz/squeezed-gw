"""Monte Carlo against the analytic variance: derivations.md Sec. 11 row 14, Sec. 12."""

import numpy as np
import pytest

from src import montecarlo, theory
from src.config import ETA_GRID, N_MC, R_GRID, SEED, THETA_GRID


def residuals(r, eta, theta, N):
    V_hat, sigma = montecarlo.run_grid(r, eta, theta, N, SEED)
    r3, eta3, theta3 = np.meshgrid(r, eta, theta, indexing="ij")
    return (V_hat - theory.mean_variance(r3, eta3, theta3)) / sigma


def check_agreement(z):
    n = z.size
    print(f"\nn={n} max|z|={np.abs(z).max():.3f} mean={z.mean():+.4f} std={z.std(ddof=1):.4f}")
    assert np.abs(z).max() < 5
    assert abs(z.mean()) < 4 / np.sqrt(n)
    assert abs(z.std(ddof=1) - 1) < 4 / np.sqrt(2 * n)


@pytest.mark.slow
def test_monte_carlo_agreement():
    z = residuals(R_GRID, ETA_GRID, THETA_GRID, N_MC)
    assert z.size == 1220
    check_agreement(z)


def test_monte_carlo_agreement_small():
    """Quick version of the full grid, including eta = 0."""
    check_agreement(residuals(R_GRID[::15], np.array([0.0, 0.7, 1.0]), THETA_GRID[::2], 100_000))


def test_monte_carlo_static_offset():
    streams = np.random.SeedSequence(SEED).spawn(8)
    cases = [(r, d0) for r in (0.5, 1.5) for d0 in (-0.05, 0.03, 0.5, np.pi / 2)]
    for stream, (r, d0) in zip(streams, cases):
        rng = np.random.default_rng(stream)
        V_hat, sigma = montecarlo.sample_variance(r, 0.7, 0.05, 200_000, rng, d0)
        assert abs(V_hat - theory.mean_variance(r, 0.7, 0.05, d0)) < 5 * sigma


def test_error_estimate_matches_scatter():
    """The quoted standard error equals the actual scatter of repeated runs.

    At r = 3, theta = 50 mrad the Gaussian formula (12.1) is too small by about 2.
    """
    n, N = 400, 20_000
    runs = [
        montecarlo.sample_variance(3.0, 1.0, 0.05, N, np.random.default_rng(s))
        for s in np.random.SeedSequence(SEED).spawn(n)
    ]
    V_hat, sigma = np.array(runs).T
    scatter = V_hat.std(ddof=1)
    assert scatter == pytest.approx(sigma.mean(), rel=4 / np.sqrt(2 * n))
    assert scatter > 1.7 * V_hat.mean() * np.sqrt(2 / N)


def test_seed_reproducibility():
    grid = (R_GRID[:2], ETA_GRID[:2], THETA_GRID[:2])
    a = montecarlo.run_grid(*grid, 1000, SEED)
    b = montecarlo.run_grid(*grid, 1000, SEED)
    np.testing.assert_array_equal(a, b)
    assert len(np.unique(a[0])) == a[0].size  # every point has its own stream
