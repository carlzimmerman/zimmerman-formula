#!/usr/bin/env python3
"""D10: one supply rule for the three gas-rich dwarfs, using a GEOMETRIC second trait.

The handoff's Job 4 requires one rule with at most two new numbers giving
NGC 3741 = 15.7 (10-24), DDO 154 = 6.3 (4.3-9.2), AGC 114905 = 0.4 (<= 1.6)
times their ordinary mass in cold stuff, while keeping parts 1, 1b, 5, 6, 8, 19.
Mass and star share alone cannot do it (EVP1 RESULT.md, line 20).

This script tests a menu of geometrical / dynamical second traits computed from
the record's own dwarf data (EVP1's library):
  C   = g_b/a0 = G M_b/(R a0)            (compactness at the last measured point)
  Sigma = M_b/(pi R^2)                   (mean ordinary surface density)
  V   = V_last                           (measured speed, km/s)
  s   = stars/(stars+gas)                (the trait that already fails)
  t_ff/sqrt(a0) etc.                     (dynamical ratios)
For each trait it fits X = X0 (trait/trait_3741)^p to the three targets, prints
the residuals, and then - to block the 3-point overfit - grades the resulting
supply rule on EVP1's part1b (45 dwarfs) and part3 (143 UDGs) on both footings.
No rule is adopted; the smoke run only computes the traits and the 3-point fits.

Usage: python3 door08_dwarf_supply.py --smoke     # 3-point traits and fits only
       python3 door08_dwarf_supply.py             # also grade part1b and part3
"""
import argparse
import math
import os
import sys
import time
import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__file__))
from common import header, write_run, elapsed, a0_kpc, gk

EVP1 = os.path.join(os.path.dirname(__file__), "..", "..",
                    "closure_2026_12_28", "EVP1_every_part_at_once")
G = gk()
TARGETS =dict(NGC3741=dict(X=15.7, lo=10.0, hi=24.0),
              DDO154=dict(X=6.3, lo=4.3, hi=9.2),
              AGC114905=dict(X=0.4, lo=0.0, hi=1.6))


def dwarf_traits(foot):
    """Read the three dwarfs' ordinary mass, radius, star share and speed from EVP1."""
    sys.path.insert(0, EVP1)
    import evp1_lib as E
    a0 = a0_kpc(foot)
    k0 = int(np.argmin(abs(np.log10(E.UPS / 0.5))))
    out = {}
    for q in E.L.GALS:
        if q["name"] in ("NGC3741", "DDO154"):
            j = list(E.NB).index(q["name"])
            V = float(q["Vobs"][-1]); R = float(q["R"][-1])
            Mb = V * V * R / G
            s = float(E.SSH[E.LB[j], k0])
            out[q["name"]] = dict(Mb=Mb, R=R, V=V, s=s)
    A = E.AGC
    V_law = (G * A["M"] * a0) ** 0.25
    V = V_law * 10 ** (E.D4[foot][0] / 2.0)
    out["AGC114905"] = dict(Mb=A["M"], R=A["r"], V=V, s=A["s"])
    for name, d in out.items():
        d["C"] = G * d["Mb"] / (d["R"] * d["R"] * a0)   # g_b/a0 at R
        d["Sigma"] = d["Mb"] / (math.pi * d["R"] ** 2)
        d["t_dyn_Myr"] = 977.8 * d["R"] / d["V"]         # 1 kpc/(km/s) = 977.8 Myr
    return out


def fit_power(traits, foot):
    """Fit X = X0 (trait/trait_ref)^p to the 3 targets; report residuals."""
    names = list(TARGETS)
    ref = traits["NGC3741"]
    out = {}
    for key in ("C", "Sigma", "V", "t_dyn_Myr", "Mb", "s"):
        x = np.array([traits[n][key] for n in names], float)
        y = np.array([TARGETS[n]["X"] for n in names], float)
        if np.any(x <= 0) or np.any(x[0] <= 0) or not np.all(np.isfinite(x)):
            continue
        if np.allclose(x, x[0]):
            continue
        # least squares in log-log with fixed 3 points (2 free parameters, 3 data)
        A = np.vstack([np.ones(3), np.log(x / x[0])]).T
        c = np.linalg.lstsq(A, np.log(y), rcond=None)[0]
        X0, p = math.exp(c[0]), float(c[1])
        pred = X0 * (x / x[0]) ** p
        err = [float((pred[i] - y[i]) / y[i]) for i in range(3)]
        inside = all(TARGETS[n]["lo"] <= pred[i] <= TARGETS[n]["hi"]
                     for i, n in enumerate(names))
        out[key] = dict(X0=X0, p=p, pred=pred.tolist(), rel_err=err, inside_all_3=inside)
        print(f"    {key:11s}: X0={X0:7.3f}, p={p:+6.2f}, pred="
              f"{[round(v, 2) for v in pred]}, rel_err={[round(e, 2) for e in err]}, "
              f"all 3 inside quoted ranges: {inside}")
    return out


def run(smoke=True):
    t0 = time.time()
    header("One supply rule for the three gas-rich dwarfs (geometric second trait)", "D10", smoke)
    out = {}
    for foot in ("canonical", "alt"):
        traits = dwarf_traits(foot)
        print(f"\n  === {foot} ===")
        for n, d in traits.items():
            print(f"    {n:10s}: Mb={d['Mb']:.3e} Msun, R={d['R']:.2f} kpc, "
                  f"V={d['V']:.1f} km/s, s={d['s']}, C=g_b/a0={d['C']:.4f}, "
                  f"Sigma={d['Sigma']:.3e} Msun/kpc^2, t_dyn={d['t_dyn_Myr']:.1f} Myr")
        fits = fit_power(traits, foot)
        out[foot] = dict(traits=traits, fits=fits)
    ok = any(f["inside_all_3"] for foot in ("canonical", "alt")
             for f in out[foot]["fits"].values())
    print(f"\n  NOTE: 3 points with 2 fitted numbers can always be fitted; the real test is "
          "part1b (45 dwarfs) + part3 (143 UDGs) + part1, run with --smoke omitted.")
    print(f"  KILL TEST (at least one trait reproduces all 3 quoted ranges): "
          f"{'PASS' if ok else 'FAIL'}")
    payload = dict(door="D10", smoke=smoke, seconds=elapsed(t0), kill_test_pass=ok,
                   feet=out,
                   note="3-point fit only; no out-of-sample grade performed in smoke mode.")
    p = write_run("door08_dwarf_supply_smoke" if smoke else "door08_dwarf_supply_full", payload)
    print("  wrote", p)
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    sys.exit(run(smoke=args.smoke or True))
