"""Optical response models on the imaginary frequency axis, eps(i xi).

On the imaginary axis every causal response is real, positive and falls
monotonically to 1 (or sigma -> its high-frequency value), which is why
Lifshitz theory is evaluated there. All xi are angular frequencies in rad/s.

Models and their sources:

* Gold: Drude free electrons (wp = 9.0 eV, gamma = 35 meV) plus a six-oscillator
  fit to the core (interband) electrons, as used in the Casimir-metrology
  literature (Klimchitskaya, Mohideen & Mostepanenko, Rev. Mod. Phys. 81, 1827
  (2009), from Palik/Hagemann optical data). Parameter values are reproduced
  from memory of that table: check them against the paper before relying on
  the third significant figure. validate.py compares the resulting Hamaker
  constant and 100 nm reduction factor with published values.
* Intrinsic silicon: single-oscillator model eps0 = 11.87, eps_inf = 1.035,
  w0 = 4.34 eV (Lambrecht & Reynaud / Chen et al. Casimir papers), with the
  eps_inf - 1 term rolled off at ~100 eV (see eps_silicon).
* Doped / gated silicon: the above plus a Drude term for free carriers,
  wp^2 = n e^2 / (eps0 m*), gamma = e / (m* mu).
* Graphene: 2D sheet with Dirac-model conductivity at T = 0 (universal
  interband sigma0 = e^2/4hbar, Pauli-blocked below 2 E_F, plus Drude intraband).
  The Dirac model ignores the pi-plasmon (~4-5 eV) and sigma bands, so it
  UNDER-estimates the response for gaps below ~5-10 nm.
"""
from __future__ import annotations

import numpy as np

from .constants import C, E_CHARGE, EPS0, EV, HBAR, M_E, MU0, SIGMA0


# ---------------------------------------------------------------------------
# Bodies: anything with .reflection(xi, kappa0) -> (r_TE, r_TM)
# ---------------------------------------------------------------------------

class IdealMirror:
    name = "ideal mirror"

    def reflection(self, xi, kappa0):
        shape = np.broadcast(xi, kappa0).shape
        return -np.ones(shape), np.ones(shape)


class Bulk:
    """Half-space (or, with thickness, a free-standing slab) of a dielectric."""

    def __init__(self, eps_func, name: str, thickness: float | None = None):
        self.eps = eps_func
        self.name = name
        self.thickness = thickness

    def slab(self, thickness: float) -> "Bulk":
        return Bulk(self.eps, f"{self.name}, {thickness*1e9:g} nm slab", thickness)

    def reflection(self, xi, kappa0):
        eps = self.eps(xi)
        km = np.sqrt(kappa0**2 + (eps - 1.0) * (xi / C) ** 2)
        r_tm = (eps * kappa0 - km) / (eps * kappa0 + km)
        r_te = (kappa0 - km) / (kappa0 + km)
        if self.thickness is not None:
            e = np.exp(-2.0 * km * self.thickness)
            r_tm = r_tm * (1.0 - e) / (1.0 - r_tm**2 * e)
            r_te = r_te * (1.0 - e) / (1.0 - r_te**2 * e)
        return r_te, r_tm


class Sheet2D:
    """Atomically thin conducting sheet with sheet conductivity sigma(i xi)."""

    def __init__(self, sigma_func, name: str):
        self.sigma = sigma_func
        self.name = name

    def reflection(self, xi, kappa0):
        sig = self.sigma(xi)
        eta_tm = sig * kappa0 / (2.0 * EPS0 * xi)
        eta_te = MU0 * sig * xi / (2.0 * kappa0)
        return -eta_te / (1.0 + eta_te), eta_tm / (1.0 + eta_tm)


# ---------------------------------------------------------------------------
# Dielectric functions
# ---------------------------------------------------------------------------

_AU_WP = 9.0 * EV
_AU_GAMMA = 0.035 * EV
# (g_j [eV^2], w_j [eV], gamma_j [eV])
_AU_OSC = np.array([
    (7.091, 3.05, 0.75),
    (41.46, 4.15, 1.85),
    (2.700, 5.40, 1.00),
    (154.7, 8.50, 7.00),
    (44.55, 13.5, 6.00),
    (309.6, 21.5, 9.00),
])


def eps_gold(xi):
    xi = np.asarray(xi, float)
    eps = 1.0 + _AU_WP**2 / (xi * (xi + _AU_GAMMA))
    for g, w, gam in _AU_OSC:
        eps = eps + (g * EV**2) / ((w * EV) ** 2 + xi**2 + gam * EV * xi)
    return eps


def eps_plasma(wp_ev: float):
    """Lossless plasma model, eps = 1 + wp^2/xi^2 (used for validation)."""
    wp = wp_ev * EV
    return lambda xi: 1.0 + wp**2 / np.asarray(xi, float) ** 2


_SI_EPS0, _SI_EPSINF, _SI_W0 = 11.87, 1.035, 4.34 * EV
_SI_WCORE = 100.0 * EV  # roll-off for the eps_inf term (Si L-shell ~ 100 eV)
SI_MSTAR = 0.26 * M_E  # electron conductivity effective mass


def eps_silicon(n_cm3: float = 0.0, mobility_cm2: float = 100.0):
    """Silicon with free-electron density n (cm^-3) and mobility (cm^2/Vs)."""
    n = n_cm3 * 1e6
    wp2 = n * E_CHARGE**2 / (EPS0 * SI_MSTAR)
    gamma = E_CHARGE / (SI_MSTAR * mobility_cm2 * 1e-4)

    def eps(xi):
        xi = np.asarray(xi, float)
        # The published model has a constant eps_inf = 1.035, fine for d >= 100 nm
        # but unphysical at the ~100 eV frequencies that nm gaps sample: there it
        # inflates the Hamaker constant ~5x. Roll it off at the Si L-shell instead.
        core = (_SI_EPSINF - 1.0) * _SI_WCORE**2 / (_SI_WCORE**2 + xi**2)
        out = 1.0 + core + (_SI_EPS0 - _SI_EPSINF) * _SI_W0**2 / (_SI_W0**2 + xi**2)
        if n > 0:
            out = out + wp2 / (xi * (xi + gamma))
        return out

    return eps


# Photo-excited silicon: equal densities of electrons and holes, each with its own
# Drude term (Chen, Klimchitskaya, Mostepanenko & Mohideen, Phys. Rev. B 76,
# 035338 (2007), eqs. 14-15): m*_e = 0.2588 m_e, m*_p = 0.2063 m_e,
# gamma_e = 1.8e13 rad/s, gamma_p = 5.0e12 rad/s.
_PX_CARRIERS = ((0.2588, 1.8e13), (0.2063, 5.0e12))


def eps_silicon_photoexcited(n_cm3: float):
    """Silicon with n (cm^-3) optically excited electron-hole pairs."""
    n = n_cm3 * 1e6
    base = eps_silicon(0.0)
    terms = [(n * E_CHARGE**2 / (EPS0 * m * M_E), g) for m, g in _PX_CARRIERS]

    def eps(xi):
        xi = np.asarray(xi, float)
        out = base(xi)
        if n > 0:
            for wp2, g in terms:
                out = out + wp2 / (xi * (xi + g))
        return out

    return eps


def si_plasma_energy_ev(n_cm3: float) -> float:
    """Free-carrier plasma energy hbar*wp in eV (in vacuum, no background screening)."""
    wp = np.sqrt(n_cm3 * 1e6 * E_CHARGE**2 / (EPS0 * SI_MSTAR))
    return wp / EV


def sigma_graphene(fermi_ev: float = 0.0, gamma_ev: float = 0.01):
    """Graphene sheet conductivity on the imaginary axis, Dirac model, T = 0."""
    ef = fermi_ev * E_CHARGE           # J
    gamma = gamma_ev * EV              # rad/s

    def sigma(xi):
        xi = np.asarray(xi, float)
        if ef == 0.0:
            return SIGMA0 * np.ones_like(xi)
        inter = SIGMA0 * (1.0 - (2.0 / np.pi) * np.arctan(2.0 * ef / (HBAR * xi)))
        intra = E_CHARGE**2 * ef / (np.pi * HBAR**2 * (xi + gamma))
        return inter + intra

    return sigma


def graphene_fermi_ev(n_cm2: float) -> float:
    """Fermi energy (eV) for carrier density n (cm^-2), v_F = 1e6 m/s."""
    return HBAR * 1e6 * np.sqrt(np.pi * n_cm2 * 1e4) / E_CHARGE


# ---------------------------------------------------------------------------
# Convenience constructors
# ---------------------------------------------------------------------------

GOLD = Bulk(eps_gold, "Au")
SILICON = Bulk(eps_silicon(0.0), "Si (intrinsic)")


def silicon(n_cm3: float, mobility_cm2: float = 100.0) -> Bulk:
    label = "Si (intrinsic)" if n_cm3 == 0 else f"Si n={n_cm3:.0e} cm^-3"
    return Bulk(eps_silicon(n_cm3, mobility_cm2), label)


def graphene(fermi_ev: float = 0.0, gamma_ev: float = 0.01) -> Sheet2D:
    return Sheet2D(sigma_graphene(fermi_ev, gamma_ev), f"graphene E_F={fermi_ev:g} eV")
