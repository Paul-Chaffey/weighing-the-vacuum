# Switchable Casimir stack: signal budget

100 × 300 mm wafers, 10 µm active multilayer per wafer, 10% pillar area, T = 0 Lifshitz,
nearest-neighbour gaps. Time to SNR = 1 is order-of-magnitude: (force noise density / ΔW)².

| design | gaps | E/E_ideal | switch depth | stored mass (kg) | Δmass (kg) | ΔW (N) | ΔM / sample | stored / plate mass | t @1e-14 N/√Hz |
|---|---|---|---|---|---|---|---|---|---|
| Au 10 nm plates, 10 nm gap (static reference) | 50,000 | 0.140 | 0% | -2.1e-18 | 0 | 0 | 0 | 3.1e-18 | — |
| Si 5 nm plates, 10 nm gap, 0 → 1e20 | 66,600 | 0.068 | 4.7% | -1.4e-18 | -6.6e-20 | 6.5e-19 | 5.2e-21 | 2.5e-17 | 7.6 yr |
| Si 5 nm plates, 5 nm gap, 0 → 1e20 | 100,000 | 0.051 | 3% | -1.3e-17 | -3.8e-19 | 3.7e-18 | 3e-20 | 1.5e-16 | 7.1e+06 s |
| graphene, 10 nm gap, E_F 0 → 0.4 eV | 96,700 | 0.005 | 48% | -1.6e-19 | -7.7e-20 | 7.6e-19 | 6e-21 | 3.1e-17 | 5.6 yr |
| graphene, 100 nm gap, E_F 0 → 0.4 eV | 9,900 | 0.005 | 2.6e+02% | -1.6e-23 | -4.2e-23 | 4.1e-22 | 3.3e-24 | 3.1e-20 | 1.9e+07 yr |

Stored mass = total (negative) Casimir interaction energy / c². Δmass = the part that switching modulates.

## Gate field energy (switched in step with the Casimir energy; HfO2-class κ = 20, 2 nm)

| design | Casimir ΔE switched (J) | gate field (V/nm) | gate energy (J) | gate / Casimir |
|---|---|---|---|---|
| Si 5 nm plates, 10 nm gap, 0 → 1e20 | 0.00593 | 0.45 | 171 | 2.9e+04 |
| Si 5 nm plates, 5 nm gap, 0 → 1e20 | 0.0343 | 0.45 | 256 | 7.5e+03 |
| graphene, 10 nm gap, E_F 0 → 0.4 eV | 0.00693 | 0.11 | 13.7 | 2e+03 |
| graphene, 100 nm gap, E_F 0 → 0.4 eV | 3.77e-06 | 0.11 | 1.4 | 3.7e+05 |

## Hamaker constants (non-retarded limit)
- Au: 3.8e-19 J
- Si intrinsic: 2.59e-19 J
- Si n = 1e20: 2.63e-19 J
