#!/usr/bin/env python3
"""SMF1 (criteria FROZEN_CRITERIA.md, 3181e05a15): SB1's curve -> MWB1's measurement file, as SB1 AMENDMENT_A2.8 fixes it.

  python3 -B smf1_build.py --run dr4 --input <SB1 folder>/sb1_dr4.json --out-dir DIR
      -> DIR/sb1_dr4_mwb1.json (scored) and DIR/sb1_dr4_mwb1_random_only.json (A2.8 variant, no weight)
  python3 -B smf1_build.py --run dr3 --input <SB1 folder>/sb1_dr3.json --out-dir DIR     (rehearsal, NON-SCORING)
Then: mwb1_score.py --score DIR/sb1_dr4_mwb1.json [other DR4 analyses] and lfl1_score.py --score the same; the variant
in a separate call. SMF1_MUTATE=1 keeps bins to 30 kpc; =2 uses 3 % beyond 22 kpc (test twins only).
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
"""
import argparse, datetime, hashlib, json, math, os, sys

MUT = os.environ.get("SMF1_MUTATE", "0")
R_MAX = {"1": 30.0, "3": 35.0}.get(MUT, 27.5)     # twin 3 added post hoc (DEPARTURES.md D1), information only
F_OUT = 0.03 if MUT == "2" else 0.15


def frac(R):
    return 0.03 if R <= 22.0 else F_OUT


def build(sb1, run, sb1_sha):
    keep, dropped = [], []
    for R, V, lo, hi in zip(sb1["R"], sb1["vc"], sb1["lo"], sb1["hi"]):
        (keep if (R <= R_MAX and V is not None and math.isfinite(V) and V > 0) else dropped).append((R, V, lo, hi))
    hw = [(hi - lo) / 2.0 for _, _, lo, hi in keep]
    tag = "" if run == "dr4" else " REHEARSAL, NON-SCORING"
    base = {"id": f"SB1 self-built (Gaia {run.upper()}){tag}", "R0_kpc": 8.178, "gaia_release": run.upper(),
            "published": datetime.date.today().isoformat(), "ref": "SB1 (this record), AMENDMENT_A2",
            "sb1_info": {"slope_15_27p5": sb1.get("slope_15_27p5"), "slope_err": sb1.get("slope_err"),
                         "slope_15_22": sb1.get("slope_15_22"), "n_disc": sb1.get("n_disc"), "input_sha256": sb1_sha,
                         "bins_dropped_R": [d[0] for d in dropped], "note": "information; MWB1 does not read this key"}}
    R = [k[0] for k in keep]; V = [k[1] for k in keep]
    scored = dict(base, curve={"R": R, "V": V, "sigma_stat": [math.hypot(h, frac(r) * v) for h, r, v in zip(hw, R, V)],
                               "norm_frac": 0.03, "R_stretch_frac": 0.0})
    variant = dict(base, id=f"SB1 self-built (Gaia {run.upper()}), random errors only (A2.8 variant, no weight){tag}",
                   curve={"R": R, "V": V, "sigma_stat": hw, "norm_frac": 0.03, "R_stretch_frac": 0.0})
    return scored, variant


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True, choices=("dr4", "dr3")); ap.add_argument("--input", required=True)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args(argv)
    raw = open(a.input, "rb").read(); sb1 = json.loads(raw); sh = hashlib.sha256(raw).hexdigest()
    scored, variant = build(sb1, a.run, sh)
    os.makedirs(a.out_dir, exist_ok=True)
    f1 = os.path.join(a.out_dir, f"sb1_{a.run}_mwb1.json"); f2 = os.path.join(a.out_dir, f"sb1_{a.run}_mwb1_random_only.json")
    json.dump(scored, open(f1, "w"), indent=1); json.dump(variant, open(f2, "w"), indent=1)
    c = scored["curve"]
    print(f"SMF1 {a.run}: input sha256 {sh[:16]}; {len(c['R'])} bins kept (R {c['R'][0]:.2f}..{c['R'][-1]:.2f} kpc), "
          f"dropped {len(scored['sb1_info']['bins_dropped_R'])}; SB1 slope 15-27.5 {sb1.get('slope_15_27p5'):.4f} +- {sb1.get('slope_err'):.4f} (information)")
    print(f"wrote {os.path.basename(f1)} (scored) and {os.path.basename(f2)} (variant, no weight; score it in a separate call)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
