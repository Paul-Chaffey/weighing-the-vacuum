"""Checks the Lifshitz integrator against results known in closed form or from the literature.

Run:  .venv/bin/python validate.py
"""
import numpy as np

from casimir import lifshitz as L
from casimir import materials as M
from casimir.constants import C, EV

failures = []


def check(name, got, want, rtol):
    ok = abs(got - want) <= rtol * abs(want)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: got {got:.6g}, want {want:.6g} (rtol {rtol:g})")
    if not ok:
        failures.append(name)


# 1. Ideal mirrors: exact pi^2 hbar c / 720 d^3, at every scale.
ideal = M.IdealMirror()
for d in (1e-9, 1e-7, 1e-5):
    check(f"ideal mirrors E(d={d:g} m)", L.energy_per_area(ideal, ideal, d), L.ideal_energy(d), 1e-6)

# 2. Grid convergence: real gold at the extremes of the range of interest.
for d in (1e-9, 1e-6):
    e400 = L.energy_per_area(M.GOLD, M.GOLD, d, n=400)
    e800 = L.energy_per_area(M.GOLD, M.GOLD, d, n=800)
    check(f"grid convergence, Au, d={d:g} m", e400, e800, 1e-6)

# 3. Plasma model at large separation: F/F_ideal = 1 - (16/3)(delta/d) + 24 (delta/d)^2,
#    delta = c / wp (Bordag, Mohideen & Mostepanenko, Phys. Rep. 353 (2001)).
wp_ev = 9.0
plasma = M.Bulk(M.eps_plasma(wp_ev), "plasma")
delta = C / (wp_ev * EV)
for d in (5e-6, 2e-5):
    x = delta / d
    eta_f = L.force_per_area(plasma, plasma, d) / L.ideal_force(d)
    # compare the correction (1 - eta), which is what the expansion predicts
    check(f"plasma-model correction 1-eta_F at d={d:g} m", 1 - eta_f, (16 / 3) * x - 24 * x**2, 2e-2)

# 4. Thick slab must equal the half-space.
d = 50e-9
check("Au 2 um slab vs half-space, d=50 nm",
      L.energy_per_area(M.GOLD.slab(2e-6), M.GOLD.slab(2e-6), d),
      L.energy_per_area(M.GOLD, M.GOLD, d), 1e-6)

# 5. Small-gap limit approaches the non-retarded Hamaker form -A/(12 pi d^2).
A_au = L.hamaker_constant(M.GOLD)
d = 0.3e-9
check("Au full Lifshitz vs Hamaker limit at d=0.3 nm",
      L.energy_per_area(M.GOLD, M.GOLD, d), -A_au / (12 * np.pi * d**2), 3e-2)

# 6. Graphene (Dirac model, T = 0) against an ideal mirror: about 2.6% of the
#    ideal-mirror energy at any gap (Bordag, Fialkovsky, Gitman & Vassilevich,
#    Phys. Rev. B 80, 245406 (2009)).
check("graphene vs ideal mirror, E/E_ideal at 100 nm",
      L.energy_per_area(M.graphene(0.0), M.IdealMirror(), 100e-9) / L.ideal_energy(100e-9), 0.026, 5e-2)

# 7. Literature comparisons (looser: model and data differ between papers).
# 7. Experiment: Au sphere vs Si membrane whose carriers are switched by light
#    (Chen, Klimchitskaya, Mostepanenko & Mohideen, Phys. Rev. B 76, 035338 (2007)).
#    Run b, n = 2.0e19 cm^-3, force change at z = 102 nm digitised from their Fig. 5
#    (data/chen2007_fig5_digitised.csv). Their 95% experimental error there is 10-20%.
_R, _T = 197.8e-6 / 2, 4e-6
_dark = M.Bulk(M.eps_silicon(0.0), "Si dark", _T)
_lit = M.Bulk(M.eps_silicon_photoexcited(2.0e19), "Si lit", _T)
check("Au sphere vs light-switched Si, dF at 102 nm, pN (Chen 2007 run b)",
      (L.sphere_plate_force(M.GOLD, _lit, 102e-9, _R) - L.sphere_plate_force(M.GOLD, _dark, 102e-9, _R)) * 1e12,
      -2.99, 0.20)


def check_range(name, got, lo, hi):
    ok = lo <= got <= hi
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {got:.3g}  (literature range {lo:.2g} to {hi:.2g})")
    if not ok:
        failures.append(name)


print()
check_range("Au Hamaker constant, J", A_au, 2.5e-19, 5e-19)
check_range("Si Hamaker constant, J", L.hamaker_constant(M.SILICON), 1.5e-19, 3e-19)
for d in (100e-9, 1e-6):
    eta_f = L.force_per_area(M.GOLD, M.GOLD, d) / L.ideal_force(d)
    eta_e = L.energy_per_area(M.GOLD, M.GOLD, d) / L.ideal_energy(d)
    print(f"Au/Au at {d*1e9:g} nm: eta_F = {eta_f:.3f}, eta_E = {eta_e:.3f}"
          f"   [literature eta_F: ~0.5 at 100 nm, ~0.9 at 1 um]")

print("\nALL PASS" if not failures else f"\n{len(failures)} FAILED: {failures}")
raise SystemExit(1 if failures else 0)
