"""Check the spherical shift-current identity and charge budgets. Supply an output path."""
from pathlib import Path
import json
import math
import statistics
import sys

import sympy as s


def continuum_checks():
    t, x = s.symbols("tau x", real=True)
    lapse, blend, flux, dust = [s.Function(name)(t, x) for name in ("N", "B", "S", "d")]
    weight = lapse * blend
    # In radial clock coordinates S=4*pi*R^2*P_s, d is the proper dust
    # charge per coordinate radius. The two expressions use the native E3
    # density, multiplier and radial current directly.
    multiplier = (blend*lapse.diff(t)/lapse + blend.diff(t))/lapse
    density = dust + (lapse*blend*flux).diff(x)
    clock_norm = 1/lapse
    outward = -lapse*flux*multiplier/clock_norm
    assert s.simplify(outward + flux*weight.diff(t)) == 0
    continuity = density.diff(t) + outward.diff(x)
    assert s.simplify(continuity - dust.diff(t) - (weight*flux.diff(t)).diff(x)) == 0
    assert s.simplify(continuity.subs(flux, 0).doit() - dust.diff(t)) == 0
    assert s.simplify(density.diff(t) - outward.diff(x) - dust.diff(t)
                      - (weight*flux.diff(t)).diff(x)) != 0
    delta, amplitude, phase = s.symbols("delta amplitude phase", real=True)
    cyclic_flux = amplitude*s.sin(t)
    cyclic_weight = 1 + delta*s.sin(t + phase)
    circulation = s.integrate(cyclic_flux*cyclic_weight.diff(t), (t, 0, 2*s.pi))
    assert s.trigsimp(circulation + s.pi*amplitude*delta*s.sin(phase)) == 0


def summarize(values):
    return dict(minimum=min(values), median=statistics.median(values), maximum=max(values))


def budgets():
    here = Path(__file__).resolve().parent
    archive = json.loads((here.parents[1]/"rule6/diffuse_budget.json").read_text())
    previous = json.loads((here.parents[1]/"all_baryon_halo/dynamics_arrival.json").read_text())
    acceleration_si = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
    kpc_metres = 3.0856775814913673e19
    gravity = 4.30091e-6  # kpc (km/s)^2 / solar mass, as used in dynamics_arrival
    result = {}
    for group in archive["groups"]:
        if group["z"] != 0:
            continue
        foot = group["footing"]
        a0 = acceleration_si[foot]*kpc_metres/1e6
        rows = group["rows"]
        # Cross-check the independently archived list, order and mass convention.
        targets = {entry["target"]: entry["rows"] for entry in previous["footings"][foot]["cells"]}
        prior_rows = targets["all_baryon_minimum_relocation"]
        assert len(rows) == len(prior_rows)
        lower = {"R3_kpc": [], "Rta_kpc": []}
        for halo, other in zip(rows, prior_rows):
            charge = min(1, halo["all_baryon_cold_over_supply"])*halo["available_cold_Msun"]
            assert math.isclose(charge, other["Q_target_Msun"], rel_tol=1e-12)
            assert halo["R3_kpc"] == other["R3_kpc"] < halo["Rta_kpc"]
            for radius, values in lower.items():
                ratio = gravity*charge/(a0*halo[radius]**2)
                # Evaluate separately with SI acceleration and lengths in metres.
                g_solar_si = gravity*kpc_metres*1e6
                independent = g_solar_si*other["Q_target_Msun"]/(halo[radius]*kpc_metres)**2
                assert math.isclose(ratio, independent/acceleration_si[foot], rel_tol=1e-12)
                values.append(ratio)
        result[foot] = {"cells": len(rows), **{k:summarize(v) for k,v in lower.items()}}
    assert {foot:r["cells"] for foot,r in result.items()} == {"canonical":191, "alt":196}
    return result


if __name__ == "__main__":
    continuum_checks()
    output = {"meaning": "Lower bound on total variation of T=N(1+gamma F') to supply one target charge through the relative current of a spherical clock-comoving tube whose areal radius never exceeds the stated radius. Multiply by the missing fraction for a partial deficit.",
              "footings": budgets()}
    Path(sys.argv[1]).write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
