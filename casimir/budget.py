"""Signal budget for a wafer stack of switchable Casimir cavities on a balance.

Each wafer carries an active multilayer: plate | gap | plate | gap ... with
support pillars covering `pillar_fraction` of the area. Every gap is treated as
an isolated plate-gap-plate pair (nearest-neighbour approximation; for thin or
transparent plates the next-nearest gaps add perhaps 10-30% more, and the
interaction is not exactly pairwise additive).

Switching all plates between an "off" and "on" optical state changes the stored
interaction energy by dE per gap area, i.e. the sample's mass by dE*A/c^2.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import lifshitz as L
from .constants import C, E_CHARGE, EPS0, G_ACCEL


@dataclass
class StackDesign:
    label: str
    plate_off: object               # body in the "off" state
    plate_on: object | None         # body in the "on" state (None = static, no switching)
    plate_thickness: float          # m
    plate_density: float            # kg/m^3
    gap: float                      # m
    n_wafers: int = 100
    wafer_diameter: float = 0.300   # m
    active_stack: float = 10e-6     # m of multilayer per wafer
    pillar_fraction: float = 0.10
    wafer_thickness: float = 775e-6 # m
    wafer_density: float = 2329.0   # kg/m^3 (Si)
    noise_densities: tuple = field(default=(1e-12, 1e-14, 1e-16))  # N/sqrt(Hz)
    # Gate that switches each plate: induced sheet charge (m^-2) across a solid
    # dielectric of relative permittivity gate_kappa and thickness gate_oxide.
    gate_sheet_density: float = 0.0  # m^-2 (0 = no gate, static design)
    gate_kappa: float = 20.0         # HfO2-class high-k
    gate_oxide: float = 2e-9         # m

    def evaluate(self) -> dict:
        area = np.pi * (self.wafer_diameter / 2) ** 2
        period = self.plate_thickness + self.gap
        gaps_per_wafer = int(self.active_stack // period)
        n_gaps = gaps_per_wafer * self.n_wafers
        gap_area_total = n_gaps * area * (1 - self.pillar_fraction)

        e_off = L.energy_per_area(self.plate_off, self.plate_off, self.gap)
        e_on = (L.energy_per_area(self.plate_on, self.plate_on, self.gap)
                if self.plate_on is not None else e_off)
        de = e_on - e_off

        plates_mass = n_gaps * area * self.plate_thickness * self.plate_density
        wafers_mass = self.n_wafers * area * self.wafer_thickness * self.wafer_density
        sample_mass = plates_mass + wafers_mass

        stored_mass = gap_area_total * e_off / C**2        # negative
        delta_mass = gap_area_total * de / C**2
        delta_weight = abs(delta_mass) * G_ACCEL

        # Electrostatic energy stored in the gates, switched in step with the
        # Casimir energy. It weighs E/c^2 too, so it is the dominant synchronous
        # background unless the drive's energy bookkeeping removes it.
        sigma = E_CHARGE * self.gate_sheet_density
        e_field_gate = sigma / (self.gate_kappa * EPS0)
        gate_energy_per_area = 0.5 * sigma * e_field_gate * self.gate_oxide
        gate_energy = gate_energy_per_area * n_gaps * area

        out = {
            "label": self.label,
            "gap_nm": self.gap * 1e9,
            "n_gaps": n_gaps,
            "E_off_J_m2": e_off,
            "E_ideal_J_m2": float(L.ideal_energy(self.gap)),
            "switch_depth": abs(de / e_off) if self.plate_on is not None else 0.0,
            "stored_mass_kg": stored_mass,
            "delta_mass_kg": delta_mass,
            "delta_weight_N": delta_weight,
            "sample_mass_kg": sample_mass,
            "fraction_of_sample": abs(delta_mass) / sample_mass,
            "neg_over_plate_mass": abs(stored_mass) / plates_mass,
            "casimir_switched_J": abs(de) * gap_area_total,
            "gate_field_V_per_nm": e_field_gate * 1e-9,
            "gate_energy_J": gate_energy,
            "gate_over_casimir": gate_energy / (abs(de) * gap_area_total) if de != 0 else np.inf,
        }
        for s in self.noise_densities:
            out[f"t_snr1_s@{s:g}"] = (s / delta_weight) ** 2 if delta_weight > 0 else np.inf
        return out
