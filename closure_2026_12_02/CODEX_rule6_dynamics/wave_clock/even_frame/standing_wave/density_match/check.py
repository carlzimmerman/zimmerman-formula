"""Density down to which a convex vacuum repair can match the native wave energy."""
import argparse
import hashlib
import json
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
FITS = ROOT/"closure_2026_11_07/F1A_primary_cmb_audit/f1a.json"
KINETIC = ROOT/"closure_2026_11_08/KR1_running_k_mass/kr1.json"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE/"results.json")
    args = parser.parse_args()
    mp.mp.dps = 60
    n = mp.mpf
    speed_of_light = n("299792.458")
    fs, ks = [json.loads(p.read_text(), parse_float=str) for p in (FITS,KINETIC)]
    rows = {}
    for name, fit in fs.items():
        if name not in ("canonical", "alt"):
            continue
        k = ks["footings"][name]["D0"]
        delta = 1/mp.sqrt(n(k["lam"]))
        cosmic = 3*(100/speed_of_light)**2*n(fit["best_B2"]["oc"])/(2*n(k["mu"])**2*delta)
        def mean(u):
            x = u*cosmic
            return 1+delta*x/(1+mp.sqrt(1+x*x))
        def rate(u):
            x = u*cosmic
            return 1+delta*x/mp.sqrt(1+x*x)
        limits = {}
        for v in (450,525,550,600,700,800,1000):
            lapse = mp.sqrt(1-(v/speed_of_light)**2)
            by_density = {}
            for label, q in (("mean_density",rate(1)),("1000_mean",rate(1000)),("saturation",1+delta)):
                required = lapse*q
                t = (required-1)/delta
                assert 0 < t < 1
                crit = 2*t/((1-t*t)*cosmic)
                assert abs(mean(crit)-required)<n("1e-50")
                assert mean(crit*n(".999")) < required < mean(crit*n("1.001"))
                by_density[label] = dict(min_match_density_over_mean=mp.nstr(crit,16),
                    minimum_energy_increase_per_charge_ppm_at_tenth_mean=mp.nstr(1e6*(required-mean(n(".1"))),16))
            limits[str(v)] = by_density
        rows[name] = dict(cosmic_charge_over_D0_density=mp.nstr(cosmic,16), escape_km_s=limits)
    assert set(rows)=={"canonical","alt"}
    files = [FITS,KINETIC,Path(__file__).resolve()]
    out = dict(footings=rows,inputs={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    args.out.write_text(json.dumps(out,indent=2)+"\n")


if __name__ == "__main__":
    main()
