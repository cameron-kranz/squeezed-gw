"""Monte Carlo estimate of the measured quadrature variance.

Implements the sampling algorithm of docs/derivations.md Sec. 12. It deliberately
uses none of the analytic results in src/theory.py, so the two can be compared.
Sampling is valid because every state and operation here is Gaussian (positive
Wigner function, linear phase-space maps).
"""

import numpy as np


def sample_variance(r, eta, theta, N, rng, delta0=0.0):
    """Simulate N homodyne samples; return (V_hat, sigma_hat).

    sigma_hat is the standard error of V_hat from the sample fourth moment,
    derivations.md Eq. (12.2). Phase jitter makes the samples heavy-tailed, so the
    Gaussian formula V sqrt(2/N) would be too small.
    """
    # Squeezed vacuum and the independent vacuum entering the beamsplitter
    X = np.exp(-r) * rng.standard_normal(N)
    P = np.exp(r) * rng.standard_normal(N)
    X_v = rng.standard_normal(N)
    P_v = rng.standard_normal(N)

    # Beamsplitter of power transmissivity eta
    t, s = np.sqrt(eta), np.sqrt(1 - eta)
    X = t * X + s * X_v
    P = t * P + s * P_v

    # Random phase rotation, independent for each sample
    delta = delta0 + theta * rng.standard_normal(N)
    Y = X * np.cos(delta) + P * np.sin(delta)

    dev2 = (Y - Y.mean()) ** 2
    V_hat = dev2.sum() / (N - 1)
    mu4 = np.mean(dev2**2)
    return V_hat, np.sqrt((mu4 - V_hat**2) / N)


def run_grid(r, eta, theta, N, seed):
    """Run every (r, eta, theta) combination with its own independent stream.

    Returns (V_hat, sigma_hat), each of shape (len(r), len(eta), len(theta)).
    """
    shape = (len(r), len(eta), len(theta))
    V_hat, sigma = np.empty(shape), np.empty(shape)
    streams = np.random.SeedSequence(seed).spawn(int(np.prod(shape)))
    for stream, (i, j, k) in zip(streams, np.ndindex(shape)):
        rng = np.random.default_rng(stream)
        V_hat[i, j, k], sigma[i, j, k] = sample_variance(r[i], eta[j], theta[k], N, rng)
    return V_hat, sigma
