#!/usr/bin/env python3
"""RTG10 G10b, INFORMATION ONLY (not graded, sets no word): the same SPARC stated errors drawn INDEPENDENTLY per galaxy
(Gaussian, sigma = e_Inc or e_D, one carrier at a time), instead of the frozen rule's coherent +-1 sigma shift.
100 draws per carrier, canonical footing only, seed 20261203. Reuses rtg10_g10b.py's functions.

  OMP_NUM_THREADS=1 nice -n 17 python3 -B closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10b_random.py
"""
import os, sys, json, math
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import rtg10_g10b as B                                              # noqa: E402
Q8, Q11 = B.Q8, B.Q11
NDRAW, SEED = 100, 20261203


def main():
    GALS = Q8.load_sparc(); n = len(GALS); foot, a0 = "canonical", B.A0["canonical"]
    parts = [dict(np.load(os.path.join(Q8.PARTS, foot, f"{i:03d}.npz"), allow_pickle=False)) for i in range(n)]
    LGE = []
    for q, pt in zip(GALS, parts):
        lgl = np.log10(np.maximum(Q11.nu(q["GB"], a0) * q["GB"], 1e-300))
        LGE.append(lgl + np.array([np.interp(B.lU, B.lN, pt["T"][:, j]) for j in range(pt["T"].shape[1])]))
    good = np.array([q["meta"]["Q"] <= 2 and q["meta"]["Inc"] >= 30 for q in GALS]); vf = np.array([q["meta"]["Vflat"] for q in GALS])
    rng = np.random.default_rng(SEED); out = {}; lines = []
    for car in ("inc", "dist"):
        ts = []
        for _ in range(NDRAW):
            ks = rng.standard_normal(n); U = []
            for q, lge, k in zip(GALS, LGE, ks):
                fgo, _ = B.scale_go(q, car, float(k))
                U.append(float(Q8.UPS[Q8.fit_one(dict(q, GO=q["GO"] * fgo), lge)[2]]))
            U = np.array(U)
            ts.append(float(np.median(U[good & (vf > 0) & (vf < 100)]) - np.median(U[good & (vf > 150)])))
        ts = np.array(ts)
        out[car] = dict(median=float(np.median(ts)), p16=float(np.percentile(ts, 16)), p84=float(np.percentile(ts, 84)),
                        frac_within_line=float(np.mean(np.abs(ts) <= 0.15)), draws=ts.tolist())
        lines.append(f"[canonical][{car}] independent draws (n {NDRAW}): t median {out[car]['median']:+.3f}, 16-84 % "
                     f"[{out[car]['p16']:+.3f}, {out[car]['p84']:+.3f}], fraction |t| <= 0.15: {out[car]['frac_within_line']:.2f}")
        print(lines[-1], flush=True)
    lines.append("INFORMATION ONLY; sets no word. kappa = 1/2 and 5.41 FITTED.")
    json.dump(out, open(os.path.join(HERE, "rtg10_g10b_random.json"), "w"), indent=1)
    open(os.path.join(HERE, "rtg10_g10b_random.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
