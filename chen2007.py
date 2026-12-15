"""Gold sphere against silicon membrane: the model compared with experiment.

Chen, Klimchitskaya, Mostepanenko & Mohideen, Phys. Rev. B 76, 035338 (2007)
switched the carrier density of a 4 um Si membrane with laser pulses and measured
the change in Casimir force on a gold-coated sphere with an AFM. This script
reproduces that geometry with the same model used for the cavity-stack study and
overlays their digitised data (data/chen2007_fig5_digitised.csv).

Model: T = 0 Lifshitz, sphere-plate force by the proximity-force approximation
F = 2 pi R E_pp(z); gold as in casimir.materials; dark Si as the intrinsic model;
lit Si adds electron and hole Drude terms with the paper's masses and damping.
Not included: surface roughness (+1.2% at 100 nm in the paper), finite temperature
(the paper's T = 0 curves sit a few % above its 300 K ones).

Note: for run c the paper lists plasma frequencies (3.7, 4.1)e14 rad/s, but its
own eq. 15 with n = 1.4e19 cm^-3 gives (4.15, 4.65)e14; runs a and b agree to 1%.
This script uses the stated carrier density.

Run:  .venv/bin/python chen2007.py
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from casimir import lifshitz as L
from casimir import materials as M

ROOT = Path(__file__).parent
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

RADIUS = 197.8e-6 / 2          # sphere diameter 197.8 um
MEMBRANE = 4.0e-6              # Si membrane thickness
RUNS = {                       # run: (carrier density cm^-3, absorbed power)
    "a": (2.1e19, "9.3 mW"),
    "b": (2.0e19, "8.5 mW"),
    "c": (1.4e19, "4.7 mW"),
}

DARK = M.Bulk(M.eps_silicon(0.0), "Si, dark", MEMBRANE)


def lit(n_cm3):
    return M.Bulk(M.eps_silicon_photoexcited(n_cm3), f"Si, {n_cm3:.1e} cm^-3", MEMBRANE)


def delta_force(n_cm3, z):
    """Force change (N) on illumination; negative = more attraction."""
    return (L.sphere_plate_force(M.GOLD, lit(n_cm3), z, RADIUS)
            - L.sphere_plate_force(M.GOLD, DARK, z, RADIUS))


def load_data():
    rows = [ln.split(",") for ln in (ROOT / "data" / "chen2007_fig5_digitised.csv").read_text().splitlines()
            if ln and not ln.startswith("#") and not ln.startswith("run")]
    data = {}
    for run, _n, z, df in rows:
        data.setdefault(run, []).append((float(z), float(df)))
    return {k: np.array(v) for k, v in data.items()}


def main():
    data = load_data()
    zs = np.linspace(100e-9, 500e-9, 41)

    # --- table ----------------------------------------------------------
    lines = ["# Gold sphere vs silicon membrane: model vs Chen et al. (2007)", "",
             f"Sphere R = {RADIUS*1e6:.1f} um, Si membrane {MEMBRANE*1e6:.0f} um, T = 0, PFA.", "",
             "| run | n (cm^-3) | z (nm) | F dark (pN) | dF model (pN) | dF/F | dF measured (pN) | model - measured |",
             "|---|---|---|---|---|---|---|---|"]
    worst = (0.0, None, None)
    for run, (n, _p) in RUNS.items():
        meas = dict(map(tuple, data.get(run, np.empty((0, 2)))))
        for z_nm in sorted(meas) if meas else (102, 150, 200, 300):
            z = z_nm * 1e-9
            f0 = L.sphere_plate_force(M.GOLD, DARK, z, RADIUS)
            df = delta_force(n, z)
            m = meas.get(float(z_nm))
            ms = f"{m:.2f}" if m is not None else "n/a"
            diff = f"{df*1e12 - m:+.2f}" if m is not None else ""
            if m is not None and abs(df * 1e12 - m) > worst[0]:
                worst = (abs(df * 1e12 - m), run, z_nm)
            lines.append(f"| {run} | {n:.1e} | {z_nm:.0f} | {f0*1e12:.1f} | {df*1e12:.2f} | "
                         f"{df/f0*100:.1f}% | {ms} | {diff} |")
    lines += ["", f"Largest model-data difference: {worst[0]:.2f} pN (run {worst[1]}, z = {worst[2]:.0f} nm).",
              "", "Measured values digitised from Fig. 5 of Phys. Rev. B 76, 035338 (2007); "
              "run a's data are not legible in the arXiv figure. The paper's 95% experimental "
              "error at 100 nm is 10-20%."]
    (OUT / "chen2007.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    # --- figure ---------------------------------------------------------
    SERIES = ["#257de0", "#f47230"]
    INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
    plt.rcParams.update({
        "font.family": "sans-serif", "font.size": 9, "text.color": INK,
        "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "axes.titlecolor": INK,
        "axes.titlesize": 10, "axes.titleweight": "bold", "axes.grid": True,
        "grid.color": GRID, "grid.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2,
        "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
        "legend.frameon": False, "legend.labelcolor": INK, "figure.dpi": 150,
    })
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    for color, run in zip(SERIES, ("b", "c")):
        n, p = RUNS[run]
        model = np.array([delta_force(n, z) for z in zs]) * 1e12
        ax.plot(zs * 1e9, model, color=color, label=f"model, n = {n/1e19:.1f}×10¹⁹ cm⁻³ ({p})")
        d = data[run]
        ax.plot(d[:, 0], d[:, 1], "o", ms=5, color=color, mec="white", mew=1.2,
                label=f"measured, run {run}")
    ax.axhline(0, color=AXIS, lw=0.8)
    ax.set_xlim(95, 505)
    ax.set_xlabel("sphere–membrane separation z (nm)")
    ax.set_ylabel("force change on illumination ΔF (pN)")
    ax.set_title("Au sphere vs Si membrane: force change when the laser is on")
    ax.legend(loc="lower right", fontsize=8)
    fig.text(0.01, 0.01, "Points digitised from Chen et al., Phys. Rev. B 76, 035338 (2007), Fig. 5; "
             "model: T = 0 Lifshitz + PFA, no roughness.", fontsize=7, color=INK2)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(OUT / "chen2007_comparison.png")
    print(f"wrote {OUT / 'chen2007_comparison.png'}")


if __name__ == "__main__":
    main()
