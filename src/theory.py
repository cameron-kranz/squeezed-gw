"""Analytic formulas for squeezed-vacuum injection with loss and phase jitter.

Equation numbers refer to docs/derivations.md. Conventions: vacuum quadrature
variance = 1, angles in rad, SI units. All functions accept scalars or
broadcastable numpy arrays.
"""

import numpy as np

from src.config import C, HBAR

# ---------------------------------------------------------------------------
# Single mode
# ---------------------------------------------------------------------------


def squeezed_variances(r):
    """Variances (V_X, V_P) = (e^{-2r}, e^{+2r}) of squeezed vacuum.

    derivations.md Eq. (2.1); Gerry & Knight, Introductory Quantum Optics (2005).
    """
    return np.exp(-2 * np.asarray(r)), np.exp(2 * np.asarray(r))


def squeezing_db(r):
    """Injected squeezing level 10 log10(e^{2r}) = 20 r log10(e), in dB.

    derivations.md Sec. 1 (conventions table).
    """
    return 20 * np.log10(np.e) * np.asarray(r)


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


# ---------------------------------------------------------------------------
# Interferometer (KLMTV = Kimble et al., Phys. Rev. D 65, 022002 (2001))
# Omega is the angular sideband frequency in rad/s; spectra are single-sided.
# ---------------------------------------------------------------------------


def h_sql(Omega, params):
    """Standard quantum limit, strain amplitude spectral density (1/sqrt(Hz)).

    derivations.md Eq. (9.1); KLMTV Eq. (20).
    """
    return np.sqrt(8 * HBAR / params.m) / (np.asarray(Omega) * params.L)


def i_sql(params):
    """Input power (W) at which the noise touches the SQL at Omega = gamma.

    derivations.md Eq. (9.2); KLMTV Eq. (19).
    """
    omega0 = 2 * np.pi * C / params.wavelength
    return params.m * params.L**2 * params.gamma**4 / (4 * omega0)


def mirror_transmissivity(params):
    """Input-mirror power transmissivity implied by gamma = T c / 4L.

    derivations.md Sec. 10; KLMTV Eq. (11).
    """
    return 4 * params.L * params.gamma / C


def arm_power(params):
    """Circulating power (W) in each arm cavity, (I0 / 2)(4 / T).

    derivations.md Sec. 10.
    """
    return params.power_ratio * i_sql(params) / 2 * 4 / mirror_transmissivity(params)


def kappa(Omega, params):
    """Radiation-pressure coupling constant K(Omega), dimensionless.

    derivations.md Eq. (9.2); KLMTV Eq. (18).
    """
    Omega2 = np.asarray(Omega) ** 2
    g2 = params.gamma**2
    return 2 * params.power_ratio * g2**2 / (Omega2 * (g2 + Omega2))


def phi(Omega, params):
    """Phi = arccot K, in (0, pi/2).

    derivations.md Eq. (9.3); KLMTV Eq. (45).
    """
    return np.arctan2(1.0, kappa(Omega, params))


def _check_efficiency(**etas):
    """Referring noise to strain needs 0 < eta <= 1 (derivations.md Eq. (9.6c))."""
    for name, eta in etas.items():
        eta = np.asarray(eta)
        if not np.all((eta > 0) & (eta <= 1)):
            raise ValueError(f"{name} must lie in (0, 1]")


def loss_split(eta, s=0.5):
    """Split total efficiency: (eta_inj, eta_ro) = (eta^s, eta^(1-s)).

    derivations.md Eq. (9.6c).
    """
    if not np.all((np.asarray(s) >= 0) & (np.asarray(s) <= 1)):
        raise ValueError("s must lie in [0, 1]")
    return np.power(eta, s), np.power(eta, 1 - np.asarray(s))


def _noise_to_strain(bracket, Omega, params, eta_inj, eta_ro):
    """Strain PSD for a jitter-averaged input bracket B (derivations.md Eq. (9.6))."""
    K = kappa(Omega, params)
    amplified = (1 + K**2) * apply_loss(bracket, eta_inj)
    readout_vacuum = (1 - eta_ro) / eta_ro  # not amplified by 1 + K^2
    return h_sql(Omega, params) ** 2 / (2 * K) * (amplified + readout_vacuum)


def strain_psd_unsqueezed(Omega, params, eta_ro=1.0):
    """Strain noise PSD (1/Hz) without squeezing.

    derivations.md Eq. (9.6a); eta_ro = 1 gives Eq. (9.4), KLMTV Eq. (27).
    """
    _check_efficiency(eta_ro=eta_ro)
    return _noise_to_strain(1.0, Omega, params, 1.0, eta_ro)


def strain_psd(Omega, params, r, eta_inj, eta_ro, theta, delta0=0.0, mode="FIS"):
    """Strain noise PSD (1/Hz) with squeezing, split loss, jitter and offset.

    derivations.md Eq. (9.6); lossless limit Eq. (9.5) is KLMTV Eq. (46).
    mode "FIS": squeeze angle lambda = pi/2 at all frequencies.
    mode "FDS": lambda = -Phi(Omega), ideal input filter (KLMTV Eq. (47)).
    Raises ValueError for an unknown mode or an efficiency outside (0, 1].
    """
    _check_efficiency(eta_inj=eta_inj, eta_ro=eta_ro)
    Phi = phi(Omega, params)
    if mode == "FIS":
        lam = np.pi / 2
    elif mode == "FDS":
        lam = -Phi
    else:
        raise ValueError(f"mode must be 'FIS' or 'FDS', got {mode!r}")
    bracket = _jittered_bracket(r, theta, Phi + lam + delta0)
    return _noise_to_strain(bracket, Omega, params, eta_inj, eta_ro)


def eta_eff(Omega, params, eta_inj, eta_ro):
    """Effective efficiency: S_h / S_h0 = eta_eff B + 1 - eta_eff.

    derivations.md Eq. (9.6b).
    """
    _check_efficiency(eta_inj=eta_inj, eta_ro=eta_ro)
    amplification = 1 + kappa(Omega, params) ** 2
    return eta_inj * amplification / (amplification + (1 - eta_ro) / eta_ro)


def improvement_db(S_reference, S):
    """Sensitivity improvement in dB of PSD S over S_reference (positive = quieter).

    derivations.md Eq. (9.7). Use the unsqueezed PSD at the same eta_ro as reference.
    """
    return 10 * np.log10(S_reference / S)
