"""Switchable-Casimir weighing experiment: material comparison, switching depth, signal budget.

Run:  .venv/bin/python study.py
Writes results/energy_vs_gap.png, results/switching_depth.png, results/summary.md
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from casimir import lifshitz as L
from casimir import materials as M
from casimir.budget import StackDesign
from casimir.constants import HBAR

OUT = Path(__file__).parent / "results"
OUT.mkdir(exist_ok=True)

# --- chart style (reference palette, light mode) ---------------------------
SERIES = ["#257de0", "#f47230", "#00b894"]
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({
    "font.family": "sans-serif", "font.size": 9, "text.color": INK,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "axes.titlecolor": INK,
    "axes.titlesize": 10, "axes.titleweight": "bold", "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
    "legend.frameon": False, "legend.labelcolor": INK, "figure.dpi": 150,
})

ds = np.logspace(-9, -6, 31)  # 1 nm .. 1 um


def end_label(ax, x, y, text, color):
    ax.plot([x], [y], "o", ms=4, color=color)
    ax.annotate(text, (x, y), xytext=(6, 0), textcoords="offset points",
                va="center", fontsize=8, color=INK)


# --- 1. fraction of the ideal-mirror energy --------------------------------
bodies = [M.GOLD, M.SILICON, M.graphene(0.0)]
labels = ["Au (half-space)", "Si intrinsic (half-space)", "graphene, undoped"]
eta = {lab: L.energy_curve(b, b, ds) / L.ideal_energy(ds) for b, lab in zip(bodies, labels)}

fig, ax = plt.subplots(figsize=(6.4, 3.8))
for (lab, y), col in zip(eta.items(), SERIES):
    ax.plot(ds * 1e9, y, color=col, label=lab)
    end_label(ax, ds[-1] * 1e9, y[-1], f"{y[-1]:.2g}", col)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("gap d (nm)"); ax.set_ylabel("E(d) / E_ideal(d)")
ax.set_title("Casimir energy as a fraction of the ideal-mirror value, 1 nm to 1 µm")
ax.legend(loc="upper left")
fig.text(0.01, 0.01, "Lifshitz theory, T = 0. Graphene: Dirac model, underestimates below ~5-10 nm.",
         fontsize=7, color=INK2)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(OUT / "energy_vs_gap.png")
plt.close(fig)

# --- 2. switching depth -----------------------------------------------------
T_SI = 5e-9
si_off = M.SILICON.slab(T_SI)
si_states = [1e19, 1e20, 3e20]
gr_states = [0.1, 0.2, 0.4]


def graphene_n_cm2(ef_ev):
    return (ef_ev * 1.602176634e-19 / (HBAR * 1e6)) ** 2 / np.pi / 1e4


e_si_off = L.energy_curve(si_off, si_off, ds)
e_gr_off = L.energy_curve(M.graphene(0.0), M.graphene(0.0), ds)
depth_si = {n: np.abs(L.energy_curve(M.silicon(n).slab(T_SI), M.silicon(n).slab(T_SI), ds) / e_si_off - 1)
            for n in si_states}
depth_gr = {ef: np.abs(L.energy_curve(M.graphene(ef), M.graphene(ef), ds) / e_gr_off - 1)
            for ef in gr_states}

fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.6), sharey=True)
for (n, y), col in zip(depth_si.items(), SERIES):
    sheet = n * T_SI * 100  # cm^-2 in a 5 nm plate
    axes[0].plot(ds * 1e9, y * 100, color=col, label=f"n = {n:.0e} cm⁻³ ({sheet:.0e} cm⁻²)")
axes[0].set_title("Si 5 nm plates: intrinsic → gated")
for (ef, y), col in zip(depth_gr.items(), SERIES):
    axes[1].plot(ds * 1e9, y * 100, color=col, label=f"E_F = {ef} eV ({graphene_n_cm2(ef):.0e} cm⁻²)")
axes[1].set_title("Graphene sheets: neutral → gated")
for ax in axes:
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("gap d (nm)")
    ax.legend(loc="upper left", fontsize=7)
axes[0].set_ylabel("|ΔE / E_off| (%)")
fig.suptitle("Switching depth of the Casimir energy vs gap", fontsize=10, fontweight="bold", color=INK)
fig.text(0.01, 0.01, "Depth is relative to the off state; absolute ΔE still falls steeply with gap (see summary.md). Lifshitz, T = 0.\nGating densities above ~1e13 cm⁻² need high-k or ionic gates.",
         fontsize=7, color=INK2)
fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig(OUT / "switching_depth.png")
plt.close(fig)

# --- 3. signal budget ------------------------------------------------------
designs = [
    StackDesign("Au 10 nm plates, 10 nm gap (static reference)", M.GOLD.slab(10e-9), None, 10e-9, 19300, 10e-9),
    StackDesign("Si 5 nm plates, 10 nm gap, 0 → 1e20", si_off, M.silicon(1e20).slab(T_SI), T_SI, 2329, 10e-9,
                gate_sheet_density=1e20 * 1e6 * T_SI),
    StackDesign("Si 5 nm plates, 5 nm gap, 0 → 1e20", si_off, M.silicon(1e20).slab(T_SI), T_SI, 2329, 5e-9,
                gate_sheet_density=1e20 * 1e6 * T_SI),
    StackDesign("graphene, 10 nm gap, E_F 0 → 0.4 eV", M.graphene(0.0), M.graphene(0.4), 0.335e-9, 2267, 10e-9,
                gate_sheet_density=graphene_n_cm2(0.4) * 1e4),
    StackDesign("graphene, 100 nm gap, E_F 0 → 0.4 eV", M.graphene(0.0), M.graphene(0.4), 0.335e-9, 2267, 100e-9,
                gate_sheet_density=graphene_n_cm2(0.4) * 1e4),
]
rows = [d.evaluate() for d in designs]

lines = [
    "# Switchable Casimir stack: signal budget",
    "",
    "100 × 300 mm wafers, 10 µm active multilayer per wafer, 10% pillar area, T = 0 Lifshitz,",
    "nearest-neighbour gaps. Time to SNR = 1 is order-of-magnitude: (force noise density / ΔW)².",
    "",
    "| design | gaps | E/E_ideal | switch depth | stored mass (kg) | Δmass (kg) | ΔW (N) | ΔM / sample | stored / plate mass | t @1e-14 N/√Hz |",
    "|---|---|---|---|---|---|---|---|---|---|",
]
for r in rows:
    t = r["t_snr1_s@1e-14"]
    t_txt = "—" if not np.isfinite(t) else (f"{t/3.15e7:.2g} yr" if t > 3.15e7 else f"{t:.2g} s")
    lines.append(
        f"| {r['label']} | {r['n_gaps']:,} | {r['E_off_J_m2']/r['E_ideal_J_m2']:.3f} | "
        f"{r['switch_depth']*100:.2g}% | {r['stored_mass_kg']:.2g} | {r['delta_mass_kg']:.2g} | "
        f"{r['delta_weight_N']:.2g} | {r['fraction_of_sample']:.2g} | {r['neg_over_plate_mass']:.2g} | {t_txt} |"
    )
lines += [
    "",
    "Stored mass = total (negative) Casimir interaction energy / c². Δmass = the part that switching modulates.",
    "",
    "## Gate field energy (switched in step with the Casimir energy; HfO2-class κ = 20, 2 nm)",
    "",
    "| design | Casimir ΔE switched (J) | gate field (V/nm) | gate energy (J) | gate / Casimir |",
    "|---|---|---|---|---|",
] + [
    f"| {r['label']} | {r['casimir_switched_J']:.3g} | {r['gate_field_V_per_nm']:.2g} | {r['gate_energy_J']:.3g} | {r['gate_over_casimir']:.2g} |"
    for r in rows if r["gate_energy_J"] > 0
] + [
    "",
    "## Hamaker constants (non-retarded limit)",
    f"- Au: {L.hamaker_constant(M.GOLD):.3g} J",
    f"- Si intrinsic: {L.hamaker_constant(M.SILICON):.3g} J",
    f"- Si n = 1e20: {L.hamaker_constant(M.silicon(1e20)):.3g} J",
]
(OUT / "summary.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
