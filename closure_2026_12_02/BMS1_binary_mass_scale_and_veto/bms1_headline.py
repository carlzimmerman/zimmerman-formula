#!/usr/bin/env python3
"""BMS1 Addendum 1 headline: before/after separation in sigma, per footing.

  python3 -B bms1_headline.py --prop propagation.json --out headline.json [--sigma-fit-can X --sigma-fit-alt Y --sigma-sys Z --tag DR4]

H1: form B (gamma 1.000) vs Newton/LCDM (gamma 1) = 0 sigma before and after, by construction.
H2: S_X = (gamma_X - 1) / sigma_tot before / after adding sigma_mass = sqrt(Delta^2 + sigma_Delta^2).
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math

GX = {"canonical": {"Arm A floor": 1.1614, "no-verdict edge": 1.23, "MOND benchmark": 1.33},
      "alt": {"Arm A floor": 1.1917, "no-verdict edge": 1.23, "MOND benchmark": 1.33}}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prop", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--sigma-fit-can", type=float, default=0.05500)
    ap.add_argument("--sigma-fit-alt", type=float, default=0.05125)
    ap.add_argument("--sigma-sys", type=float, default=0.020)
    ap.add_argument("--tag", default="DR3 sigma_fit, 0.020 floor")
    a = ap.parse_args()
    P = json.load(open(a.prop))
    out = {"tag": a.tag, "H1": "form B gamma 1.000 vs Newton/LCDM gamma 1: 0 sigma before and after, both footings",
           "per_footing": {}}
    for f, sf in (("canonical", a.sigma_fit_can), ("alt", a.sigma_fit_alt)):
        row = P["per_footing"][f]
        d = row["shifts"]["central"]["d_sub"]; sd = row.get("central_sigma_draws", 0.0)
        sm = math.hypot(d, sd)
        sb = math.hypot(sf, a.sigma_sys); sa = math.sqrt(sb ** 2 + sm ** 2)
        r = {"sigma_fit": sf, "sigma_sys": a.sigma_sys, "Delta_sub": d, "sigma_Delta": sd, "sigma_mass": sm,
             "sigma_tot_before": sb, "sigma_tot_after": sa, "F": sb / sa, "S_formB_vs_Newton": 0.0,
             "mass_not_limiting": sm < 0.1 * sb, "reach": {}}
        for k, g in GX[f].items():
            r["reach"][k] = {"gamma_X": g, "S_before": (g - 1) / sb, "S_after": (g - 1) / sa}
        out["per_footing"][f] = r
        print(f"[{f}] {a.tag}: form B vs Newton 0.00 sigma (before and after). sigma_mass {sm:.4f} "
              f"(Delta {d:+.4f} +- {sd:.4f}); sigma_tot {sb:.4f} -> {sa:.4f}; F = {sb / sa:.4f}")
        for k, v in r["reach"].items():
            print(f"    reach to {k} ({v['gamma_X']}): {v['S_before']:.2f} -> {v['S_after']:.2f} sigma")
    json.dump(out, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
