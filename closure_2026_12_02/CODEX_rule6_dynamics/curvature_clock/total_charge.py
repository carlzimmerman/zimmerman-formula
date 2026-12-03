"""Independent linear superposition test for the full shift charge of a closed patch."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "stability"))
from transfer import Background, Harmonic, F1A, KR1, MPC_PER_MYR, SPEED


def main():
    archive = HERE / "stability/run/transfer.json"
    data = json.loads(archive.read_text())
    fits = json.loads(F1A.read_text())
    kr = json.loads(KR1.read_text())["footings"]
    result = {}
    worst_difference = 0.
    for foot in ("canonical", "alt"):
        fit = fits[foot]["best_B2"]
        unit = 3*(100/SPEED)**2
        pars = dict(I0=unit*fit["oc"], mu=kr[foot]["D0"]["mu"], lambda_D=kr[foot]["D0"]["lam"],
                    Lambda=unit*(fit["h"]**2-fit["ob"]-fit["oc"]-4.15e-5))
        result[foot] = {}
        for kind in ("D0", "repair", "repair_shear", "concave", "concave_shear"):
            mode = Harmonic(Background(pars, kind, 200*MPC_PER_MYR, 2e-11), 234)
            def extract(name, t):
                time = t*MPC_PER_MYR
                coeff = mode.coeffs(time)[-1]
                i, k2, q = coeff[2], coeff[4], coeff[-1]
                obs = data[foot][f"{kind}_234_{name}"]["samples"][str(t)]
                di = obs["kinetic_clock_on_baryon_proper_time"]
                return np.array([obs["baryon_comoving"], di, di-2*k2*obs["lapse"]/(q*i)])
            tests = {}
            for name, target in [("-200", 0.), ("equal_growing", 1.)]:
                base = extract(name, -200)
                basis = extract("equal_rest", -200) - extract("-200", -200)
                assert abs(basis[0]) < 1e-9 and basis[2] > .1
                scale = (target-base[2])/basis[2]
                initial = base + scale*basis
                assert abs(initial[0]-1) < 1e-9 and abs(initial[2]-target) < 1e-12
                rows = {}
                for t in (-200, -100, 0, 100, 200):
                    val = extract(name, t) + scale*(extract("equal_rest", t)-extract("-200", t))
                    target_name = "total_zero" if target == 0 else "total_equal_growing"
                    direct = data[foot][f"{kind}_234_{target_name}"]["samples"][str(t)]
                    direct_vals = [direct["baryon_comoving"], direct["kinetic_clock_on_baryon_proper_time"],
                                   direct["total_clock_on_baryon_proper_time"]]
                    worst_difference = max(worst_difference, float(max(abs(val-direct_vals))))
                    rows[str(t)] = dict(zip(("baryon", "kinetic", "total"), map(float, val)))
                tests[name] = dict(initial_unadjusted_total=float(base[2]),
                                   coefficient_of_unit_initial_kinetic_mode=float(scale), states=rows)
            result[foot][kind] = tests
    assert worst_difference < 5e-7
    result["max_abs_direct_vs_superposition"] = worst_difference
    paths = (archive, F1A, KR1, HERE/"stability/transfer.py", HERE/"stability/check.py", Path(__file__))
    result["sha256"] = {str(p.relative_to(HERE.parents[2])):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    out = HERE/"total_charge.json"
    out.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
