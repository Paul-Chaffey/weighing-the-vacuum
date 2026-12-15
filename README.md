# Weighing the vacuum

**A Lifshitz-theory design study of electrically switchable Casimir cavity stacks**

Does vacuum energy gravitate? General relativity says it should, but nobody has
weighed it. This repository studies one way to try: a wafer stack of nanometre
vacuum gaps whose Casimir energy is switched by a gate voltage and weighed with
a lock-in balance.

📄 **Paper:** [`paper/Weighing_the_vacuum.pdf`](paper/Weighing_the_vacuum.pdf) (13 pages)

## Main results

| Quantity | Result |
|---|---|
| Casimir energy held by real plates at 5–10 nm gaps | 0.5–16% of the ideal-mirror value |
| Switching depth from field-effect gating | 3–5% (silicon), about 50% (graphene) |
| Switched energy per area, Si vs graphene | within a factor of 1.5 at every gap; close to d⁻² below 10 nm |
| Best design: 100 × 300 mm wafers, 5 nm gaps, Si plates | ΔW = 3.7×10⁻¹⁸ N on a 13 kg sample (3×10⁻²⁰ of its mass) |
| Gate field energy vs switched Casimir energy | 10³–10⁵ times larger |

The last row is the key engineering result. A balance weighs the sample's total
energy, so the experiment cannot weigh the Casimir energy directly. It must
compare the weight change with the metered electrical energy and the heat that
leaves, and pick out the Casimir term from how it scales with gap size.

## Comparison with experiment

The same model, applied to the gold-sphere-against-silicon-membrane experiment of
Chen, Klimchitskaya, Mostepanenko and Mohideen (Phys. Rev. B 76, 035338 (2007)),
reproduces their measured change in Casimir force when laser light switches the
membrane's carrier density. The model and the data differ by at most 0.32 pN (run c at 125 nm), comparable
to the 0.3–0.4 pN experimental error at 100 nm.

![Model vs measured force change, Au sphere vs Si membrane](results/chen2007_comparison.png)

In that geometry the light changes the total force by 3–4% at 100 nm, rising to
about 10% at 300 nm. This tests the silicon and gold dielectric models at 100–300 nm;
the cavity-stack predictions at 5–10 nm use the same models at smaller gaps, where
higher-frequency response dominates and no measurement yet exists.

Casimir cavities store at most 10⁻¹⁶ to 10⁻¹⁸ of their own hardware mass as
negative energy, so they cannot be a net source of negative mass.

## Running the model

Needs Python 3.10 or later.

```
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python validate.py   # thirteen checks against closed-form, published and measured results (~5 s)
.venv/bin/python study.py      # figures and the signal budget into results/ (~15 s)
.venv/bin/python chen2007.py   # model vs the 2007 sphere–membrane experiment (~6 s)
```

`validate.py` exits non-zero if any check fails. GitHub Actions runs all three scripts on every push.

## Repository layout

| Path | Contents |
|---|---|
| `casimir/lifshitz.py` | T = 0 Lifshitz energy, force and Hamaker constant |
| `casimir/materials.py` | ε(iξ) for Au, Si (intrinsic and gated) and graphene σ(iξ); half-space, slab and 2D-sheet reflection |
| `casimir/budget.py` | `StackDesign`: wafer-stack signal budget and gate field energy |
| `validate.py` | thirteen checks: ideal-mirror limit, convergence, plasma-model asymptotics, slab limit, Hamaker limit, graphene–mirror ratio, literature values, and the 2007 sphere–membrane measurement |
| `chen2007.py` | gold sphere vs light-switched silicon membrane, model against measured data |
| `data/` | measured force changes digitised from Chen et al. (2007), with provenance |
| `study.py` | material comparison, switching depth and the signal budget |
| `results/` | generated figures, `summary.md` and the paper's equation images |
| `paper/` | the paper (PDF) and its licence |

## Trying your own design

Add a `StackDesign(...)` row in `study.py`. Its parameters are plate material
and thickness, gap, wafer count, active stack height, pillar fraction and gate
sheet density. Gate dielectric κ and thickness default to 20 and 2 nm.

## Assumptions and limits

- T = 0. Fine for gaps ≤ 1 µm and a cryogenic experiment, where free energy equals the weighable internal energy.
- Each gap is treated as an isolated plate–gap–plate pair. Next-nearest gaps probably add 10–30%.
- Bulk ε is used for 5 nm silicon films, so quantum confinement and surface states are ignored, and gated carriers are spread uniformly.
- The gate electrode and dielectric inside each composite plate are not yet in the Casimir calculation.
- The gold six-oscillator parameters follow Klimchitskaya et al., Rev. Mod. Phys. 81, 1827 (2009). They pass the Hamaker and force-ratio checks.
- The published silicon model's constant ε∞ = 1.035 is rolled off at about 100 eV. Without the roll-off, the nanometre-gap energy is inflated about 5×.
- Graphene uses the Dirac model, which underestimates the energy below about 5–10 nm.

## Open problems worth a cleverer mind

- A full multilayer (transfer-matrix) Lifshitz calculation of the composite plate stack
- A gating scheme whose stored field energy does not swamp the signal
- A heat budget Q_out closed well enough to reach the 10⁻⁴ bookkeeping level
- A sphere–plate measurement with field-effect gating rather than light, at separations below 50 nm, to test the predicted switching depth where the cavity stack would operate

## Citing

See [`CITATION.cff`](CITATION.cff), or use GitHub's "Cite this repository" button.
The Zenodo DOI will be added here after the first release.

## Licence

- **Code:** MIT ([`LICENSE`](LICENSE))
- **Paper and figures:** CC BY 4.0 ([`paper/LICENSE.md`](paper/LICENSE.md))

## How this came about

This began as a thought experiment between an old engineer and Claude
(Anthropic), which wrote the code and drafted the paper under the author's
direction. If it gives anyone cleverer than me ideas, you are welcome to test it
and take it further.

Contact: Paul Chaffey, paul.chaffey@gmail.com
