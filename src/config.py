"""Physical constants, interferometer parameters, study grids and the random seed.

Values and sources: docs/derivations.md Sec. 10. SI units throughout.
"""

from dataclasses import dataclass

import numpy as np

HBAR = 1.054571817e-34  # J s (CODATA)
C = 299_792_458.0  # m/s (exact)

SEED = 12345  # the only place the random seed is set


@dataclass(frozen=True)
class IFOParams:
    """Conventional (no signal recycling) interferometer with aLIGO-like values.

    `gamma` is KLMTV's fiducial 100 Hz half-bandwidth, not aLIGO's narrower arm pole.
    """

    L: float = 4000.0  # arm length, m
    m: float = 40.0  # test-mass mass, kg
    wavelength: float = 1064e-9  # laser wavelength, m
    gamma: float = 2 * np.pi * 100.0  # arm-cavity half-bandwidth, rad/s
    power_ratio: float = 1.0  # I0 / I_SQL, dimensionless


PARAMS = IFOParams()

# Study grids
R_GRID = np.linspace(0.0, 3.0, 61)  # squeeze factor, step 0.05 (0 - 26 dB)
ETA_GRID = np.array([0.5, 0.7, 0.9, 1.0])  # total power efficiency
THETA_GRID = np.array([0.0, 10.0, 20.0, 30.0, 50.0]) * 1e-3  # rms jitter, rad
DELTA0_GRID = np.array([0.0, 10.0, 20.0, 30.0, 50.0]) * 1e-3  # static offset, rad (Sec. 8.1)
F_GRID = np.geomspace(10.0, 5000.0, 400)  # Hz

LOSS_SPLIT = 0.5  # eta_inj = eta**s, eta_ro = eta**(1-s)
LOSS_SPLIT_BRACKETS = (0.0, 1.0)  # all loss at readout / all at injection

N_MC = 1_000_000  # Monte Carlo samples per grid point
