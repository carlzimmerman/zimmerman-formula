#!/usr/bin/env python3
"""MSS2 after the words, post hoc; sets no word. Why the two programs differ. python3 -W ignore -B mss2_after.py slope <seed> | weigh | join -> mss2_after.out. slope: RBS1's main fit with one common number slope, with one per colour, and with other random draws. weigh: the weight inside at the hosts' mix, odd galaxies clipped in other ways. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, glob; sys.dont_write_bytecode = True; from mss2_build import SR, C22, HERE as HOME, M2; part = sys.argv[1]; FEET_ = ("canonical", "alt"); J = lambda n: os.path.join(M2, f"after_{n}.json")
if part == "slope":
    sys.path.insert(0, os.path.join(SR, C22, "RBS1_red_blue_satellite_speeds")); from rbs1_core import *; sd = int(sys.argv[2]); c, p = load(), table(); S = sample(c, p); m = measure(S, 1000, np.random.default_rng(sd)); g = [m[q]["g"] for q in ("red", "blue")]; o = dict(seed=sd, apart=float((g[1][0] - g[0][0]) / np.hypot(g[0][1:].std(), g[1][1:].std())))
    for f in FEET_:
        for nm, cm in (("one slope", True), ("own slopes", False)): X = grade(m, f, common=cm)[2]; o[f"{f}|{nm}"] = [float(X[0]), *np.percentile(X[1:], [2.275, 2.5, 97.5]).tolist(), word(X)]
    json.dump(o, open(J(f"slope{sd}"), "w"))
elif part == "weigh":
    sys.path.insert(0, os.path.join(SR, C22, "KND1_what_kind")); sys.argv = ["x", "none"]; import knd1_weigh as w; from knd1_weigh import np; o = {}; m = np.load(glob.glob(os.path.join(M2, "shadow", "repo", "_external_data", "knd1", "real", "**", "main.npz"), recursive=True)[0]); S0 = float(m["S0"]); d = w.maps()
    for f, ft in enumerate(FEET_):
        y = np.log(2 * w.baryons(d["Mt"], d["r"], w.A0[ft]) / 10 ** np.where(d["ok"], d["lm"], 11.))
        for q, c in (("red", True), ("blue", False)):
            g = np.flatnonzero(d["ok"] & (d["red"] == c)); Y = y[g]; A = np.c_[np.ones(len(g)), d["S"][g] - S0, d["lm"][g] - 11.1]; h = (m["hr"] == c) & (m["hw"] > 0); H = np.c_[np.ones(h.sum()), m["hS"][h] - S0, m["hl"][h] - 11.1]; hw = m["hw"][h]; r = {"largest": np.sort(np.exp(Y))[-4:].round(1).tolist(), "need": [float(np.exp(m[q + "0"][0, f])), float(np.exp(m[q + "0"][1:, f]).std())]}
            for nm, cut, it, term in (("as in the word (clip at 4, once)", 4., 1, 1), ("no clip", 1e9, 1, 1), ("clip at 4 until it settles", 4., 12, 1), ("clip at 3 until it settles", 3., 12, 1), ("as in the word, no scatter term", 4., 1, 0)):
                rng = np.random.default_rng(5); W = []
                for t in range(401):
                    i = np.arange(len(g)) if t == 0 else rng.integers(0, len(g), len(g)); X, V = A[i], Y[i]; B = np.linalg.lstsq(X, V, rcond=None)[0]
                    for _ in range(it): e = V - X @ B; k = np.abs(e - np.median(e)) < cut * 1.48 * np.median(np.abs(e - np.median(e))); B = np.linalg.lstsq(X[k], V[k], rcond=None)[0]
                    if t == 0: n = int(k.sum())
                    W.append(np.average(np.exp(.5 * (H @ B)), weights=hw) ** 2 * (np.exp((V[k] - X[k] @ B).std() ** 2 / 4) if term else 1))
                r[nm] = [n, float(W[0]), float(np.std(W[1:]))]
            o[f"{ft}|{q}"] = r
    json.dump(o, open(J("weigh"), "w"))
else:
    O = ["MSS2 after the words, post hoc: why the two programs differ. Sets no word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"]; R = [json.load(open(f)) for f in sorted(glob.glob(J("slope*")))]; O.append("RBS1, main program, main sample; X [2.5, 97.5 per cent], the 2.275 per cent point that the word uses, word. Colours' slopes apart by " + f"{abs(R[0]['apart']):.1f} errors (switch at 2)")
    for f in FEET_:
        for nm in ("one slope", "own slopes"):
            for r in R: x = r[f"{f}|{nm}"]; O.append(f"  [{f}] {nm:10s} seed {r['seed']}: {x[0]:.2f} [{x[2]:.3f}, {x[3]:.2f}], {x[1]:.3f} -> {x[4]}")
    W = json.load(open(J("weigh"))); O.append("KND1, stars weighed inside at the hosts' mix (need outside less this = left for gas), main program, by how odd weighed galaxies are treated")
    for k, r in W.items():
        O.append(f"  [{k.replace('|', '] ')}: need {r['need'][0]:.2f} +- {r['need'][1]:.2f}; largest single weights over starlight {r['largest']}")
        for nm, x in r.items():
            if nm not in ("need", "largest"): O.append(f"      {nm:36s} n {x[0]:3d}  weighed {x[1]:.2f} +- {x[2]:.2f}  left for gas {r['need'][0] - x[1]:+.2f} +- {(x[2] ** 2 + r['need'][1] ** 2) ** .5:.2f}")
    print("\n".join(O)); open(os.path.join(HOME, "mss2_after.out"), "w").write("\n".join(O) + "\n")
