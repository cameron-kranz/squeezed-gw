"""Analytic formulas for squeezed-vacuum injection with loss and phase jitter.

Equation numbers refer to docs/derivations.md. Conventions: vacuum quadrature
variance = 1, angles in rad, SI units. All functions accept scalars or
broadcastable numpy arrays.
"""

import numpy as np

# ---------------------------------------------------------------------------
# Single mode
# ---------------------------------------------------------------------------


def squeezed_variances(r):
    """Variances (V_X, V_P) = (e^{-2r}, e^{+2r}) of squeezed vacuum.

    derivations.md Eq. (2.1); Gerry & Knight, Introductory Quantum Optics (2005).
    """
    return np.exp(-2 * np.asarray(r)), np.exp(2 * np.asarray(r))


def quadrature_variance(r, phi, zeta):
    """Variance of the quadrature at angle zeta for squeeze phase phi.

    derivations.md Eq. (2.2); follows from the Bogoliubov transformation
    (Gerry & Knight 2005).
    """
    return np.cosh(2 * r) - np.cos(2 * zeta - phi) * np.sinh(2 * r)


def apply_loss(V, eta):
    """Variance after a beamsplitter of power transmissivity eta.

    derivations.md Eq. (3.2); Gerry & Knight (2005).
    """
    return eta * V + (1 - eta)


def rotated_variance(r, delta):
    """Variance measured at a fixed angle delta from the squeezed axis.

    derivations.md Eq. (4.2).
    """
    v_sq, v_anti = squeezed_variances(r)
    return v_sq * np.cos(delta) ** 2 + v_anti * np.sin(delta) ** 2


def _one_minus_c(theta, delta0):
    """1 - c with c = e^{-2 theta^2} cos(2 delta0), without cancellation.

    derivations.md Eq. (6.5).
    """
    theta = np.asarray(theta, dtype=float)
    return (
        -np.expm1(-2 * theta**2)
        + 2 * np.exp(-2 * theta**2) * np.sin(delta0) ** 2
    )


def _jittered_bracket(r, theta, angle):
    """Average of cosh 2r - cos 2(angle + jitter) sinh 2r over zero-mean jitter.

    derivations.md Eqs. (6.3)-(6.5), in the stable form e^{-2r} + (1 - c) sinh 2r.
    """
    r = np.asarray(r, dtype=float)
    return np.exp(-2 * r) + _one_minus_c(theta, angle) * np.sinh(2 * r)


def mean_variance(r, eta, theta, delta0=0.0):
    """Jitter-averaged variance <V>(r, eta, theta, delta0) after loss.

    delta ~ N(delta0, theta^2). derivations.md Eqs. (6.2), (6.4), coded as (6.5).
    Note: LIGO papers (Oelker et al., Optica 3, 682 (2016), Eq. (2)) insert theta
    as a fixed rotation instead; the two agree to O(theta^2).
    """
    return apply_loss(_jittered_bracket(r, theta, delta0), eta)


def mean_variance_small_theta(r, eta, theta):
    """Small-jitter approximation eta (e^{-2r} + theta^2 e^{2r}) + 1 - eta.

    derivations.md Eq. (7.1); relative error is about theta^2.
    """
    v_sq, v_anti = squeezed_variances(r)
    return apply_loss(v_sq + np.asarray(theta) ** 2 * v_anti, eta)


def r_opt(theta, delta0=0.0):
    """Squeeze factor minimizing <V>; independent of eta.

    derivations.md Eqs. (8.1), (8.4). Returns inf when theta = delta0 = 0 (more
    squeezing always helps) and 0 when c <= 0 (squeezing only hurts).
    """
    x = _one_minus_c(theta, delta0)  # 1 - c, in [0, 2]
    with np.errstate(divide="ignore"):
        r = 0.25 * (np.log(2 - x) - np.log(x))
    return np.maximum(r, 0.0)


def v_min(eta, theta, delta0=0.0):
    """Minimum of <V> over r >= 0.

    derivations.md Eqs. (8.2), (8.5). Equals 1 when c <= 0 (optimum at r = 0).
    """
    x = _one_minus_c(theta, delta0)
    bracket = np.where(x < 1, np.sqrt(x * (2 - x)), 1.0)
    return apply_loss(bracket, eta)
