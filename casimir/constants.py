"""Physical constants (SI, CODATA 2018 exact/recommended values)."""
import numpy as np

HBAR = 1.054571817e-34      # J s
C = 299_792_458.0           # m/s
E_CHARGE = 1.602176634e-19  # C
EPS0 = 8.8541878128e-12     # F/m
MU0 = 1.25663706212e-6      # H/m
M_E = 9.1093837015e-31      # kg
G_ACCEL = 9.80665           # m/s^2

EV = E_CHARGE / HBAR        # 1 eV expressed as angular frequency, rad/s
SIGMA0 = E_CHARGE**2 / (4 * HBAR)  # universal graphene conductivity, S
Z0 = np.sqrt(MU0 / EPS0)    # free-space impedance, ohm
