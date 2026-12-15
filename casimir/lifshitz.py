"""Zero-temperature Lifshitz theory for two planar bodies across a vacuum gap.

Interaction energy per unit area (J/m^2), relative to the bodies infinitely apart:

    E(d) = hbar/(4 pi^2) * Int_0^inf dxi Int_0^inf k dk  sum_{p=TE,TM} ln(1 - r1_p r2_p exp(-2 kappa0 d))

with kappa0 = sqrt(k^2 + xi^2/c^2), evaluated on the imaginary frequency axis
(omega = i*xi), where every dielectric response is real and smooth.

Substituting u = 2 d xi / c and v = 2 d kappa0 makes it scale-free:

    E(d) = hbar c / (32 pi^2 d^3) * Int_0^inf du Int_u^inf v dv  sum_p ln(1 - r1 r2 e^-v)

For ideal mirrors (r_TE = -1, r_TM = +1) the double integral is -2 pi^4/45,
giving the textbook E = -pi^2 hbar c / (720 d^3).

T = 0 is used throughout: the thermal wavelength hbar c / kT is ~7.6 um at
300 K and ~0.6 mm at 4 K, so for gaps <= 1 um (and a cryogenic experiment)
thermal corrections are negligible. At T = 0, free energy = internal energy, so
E is also the mass defect E/c^2 that a balance would weigh.
"""
from __future__ import annotations

import numpy as np

from .constants import HBAR, C

# Integration grid in the dimensionless variables. u and s = v - u are both
# sampled on log scales with Gauss-Legendre nodes, which handles the 1/d^3 and
# exp(-v) behaviour without per-distance tuning. Validated in validate.py.
_U_RANGE = (1e-7, 80.0)
_S_RANGE = (1e-9, 90.0)


def _log_gauss(lo: float, hi: float, n: int):
    x, w = np.polynomial.legendre.leggauss(n)
    a, b = np.log(lo), np.log(hi)
    t = 0.5 * (b - a) * x + 0.5 * (b + a)
    y = np.exp(t)
    return y, w * 0.5 * (b - a) * y  # nodes, weights (dy = y dt)


_GRID_CACHE: dict[int, tuple] = {}


def _grid(n: int):
    if n not in _GRID_CACHE:
        u, wu = _log_gauss(*_U_RANGE, n)
        s, ws = _log_gauss(*_S_RANGE, n)
        U = u[:, None]
        V = U + s[None, :]
        W = wu[:, None] * ws[None, :]
        _GRID_CACHE[n] = (U, V, W)
    return _GRID_CACHE[n]


def ideal_energy(d):
    """Perfect-mirror Casimir energy per area, J/m^2 (negative)."""
    return -np.pi**2 * HBAR * C / (720.0 * np.asarray(d, float) ** 3)


def ideal_force(d):
    """Perfect-mirror Casimir pressure, N/m^2 (negative = attractive)."""
    return -np.pi**2 * HBAR * C / (240.0 * np.asarray(d, float) ** 4)


def energy_per_area(body1, body2, d: float, n: int = 400) -> float:
    """Lifshitz interaction energy per area (J/m^2) between two bodies at gap d (m)."""
    U, V, W = _grid(n)
    xi = U * C / (2.0 * d)          # imaginary frequency, rad/s, shape (n,1)
    kappa0 = V / (2.0 * d)          # vacuum decay constant, 1/m, shape (n,n)
    rte1, rtm1 = body1.reflection(xi, kappa0)
    rte2, rtm2 = body2.reflection(xi, kappa0)
    ex = np.exp(-V)
    f = V * (np.log1p(-rte1 * rte2 * ex) + np.log1p(-rtm1 * rtm2 * ex))
    integral = np.sum(W * f)
    return HBAR * C / (32.0 * np.pi**2 * d**3) * integral


def energy_curve(body1, body2, ds, n: int = 400) -> np.ndarray:
    return np.array([energy_per_area(body1, body2, d, n) for d in ds])


def force_per_area(body1, body2, d: float, rel_step: float = 1e-3, n: int = 400) -> float:
    """Casimir pressure F = -dE/dd (N/m^2), central difference."""
    h = d * rel_step
    return -(energy_per_area(body1, body2, d + h, n) - energy_per_area(body1, body2, d - h, n)) / (2 * h)


def _li3(x, terms: int = 4000):
    """Trilogarithm Li3(x) for 0 <= x <= 1 by direct series."""
    s = np.arange(1, terms + 1, dtype=float)
    x = np.asarray(x, float)[..., None]
    return np.sum(x**s / s**3, axis=-1)


def hamaker_constant(material, xi_lo: float = 1e9, xi_hi: float = 1e20, n: int = 2000) -> float:
    """Non-retarded Hamaker constant A (J) for material | vacuum | material, T = 0.

    A = (3 hbar / 4 pi) Int_0^inf Li3(Delta^2) dxi,  Delta = (eps - 1)/(eps + 1).
    Small-gap limit of Lifshitz: E(d) -> -A / (12 pi d^2).
    """
    xi, w = _log_gauss(xi_lo, xi_hi, n)
    eps = material.eps(xi)
    delta = (eps - 1.0) / (eps + 1.0)
    return 3.0 * HBAR / (4.0 * np.pi) * np.sum(w * _li3(delta**2))


def sphere_plate_force(sphere, plate, z, radius, n=400):
    """Force (N, negative = attractive) between a sphere and a plate at closest
    separation z, by the proximity-force approximation F = 2 pi R E_pp(z).
    Valid for z << R; the error is of order z/R."""
    return 2.0 * np.pi * radius * energy_per_area(sphere, plate, z, n=n)

