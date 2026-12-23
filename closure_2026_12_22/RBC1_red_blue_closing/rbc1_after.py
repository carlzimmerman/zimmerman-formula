#!/usr/bin/env python3
"""RBC1 after the words, post hoc; sets no word. How firm are words B and D against the way the stars are weighed? python3 -W ignore -B rbc1_after.py -> rbc1_after.out. Need outside: this program's sum of the two skies. Weight inside: the larger set at the new sky's mix of hosts (the DESI mix differs by 0.03), odd galaxies clipped until it settles. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(os.path.dirname(os.path.dirname(HERE)), "_external_data", "rbc1"); A = os.path.join(X, "a", "repo"); sys.path.insert(0, os.path.join(A, os.path.basename(os.path.dirname(HERE)), "KND1_what_kind")); sys.argv = ["x", "none"]; import knd1_weigh as w; from knd1_weigh import np
R = json.load(open(os.path.join(HERE, "rbc1_join_main.json"))); m = np.load(os.path.join(A, "_external_data", "knd1", "real", "main.npz")); S0 = float(m["S0"]); O = []; P = lambda s="": (print(s, flush=True), O.append(s)); P("RBC1 after the words, post hoc, sets no word: words B and D by the way the stars inside are weighed. kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
def fit(ft, c, tb=4, keep=None, term=True, nb=300):
    d = w.maps(tb); k = d["ok"] & (d["red"] == c) & (True if keep is None else keep(d)); g = np.flatnonzero(k); Y = np.log(2 * w.baryons(d["Mt"][g], d["r"][g], w.A0[ft]) / 10 ** d["lm"][g]); a = np.c_[np.ones(len(g)), d["S"][g] - S0, d["lm"][g] - 11.1]; h = (m["hr"] == c) & (m["hw"] > 0); H = np.c_[np.ones(h.sum()), m["hS"][h] - S0, m["hl"][h] - 11.1]; rng = np.random.default_rng(5); W, sl = [], []
    for b in range(nb + 1):
        i = np.arange(len(g)) if b == 0 else rng.integers(0, len(g), len(g)); x, V = a[i], Y[i]; B = np.linalg.lstsq(x, V, rcond=None)[0]; k0 = None
        for _ in range(20):
            e = V - x @ B; q = np.abs(e - np.median(e)) < 4 * 1.48 * np.median(np.abs(e - np.median(e)))
            if k0 is not None and np.array_equal(q, k0): break
            k0 = q; B = np.linalg.lstsq(x[q], V[q], rcond=None)[0]
        W.append(np.average(np.exp(.5 * (H @ B)), weights=m["hw"][h]) ** 2 * (np.exp((V[q] - x[q] @ B).std() ** 2 / 4) if term else 1)); sl.append(B[1] / np.log(10))
    return len(g), W[0], np.std(W[1:]), sl[0], np.std(sl[1:])
V = (("table 4, as in the word", {}), ("table 2, mass follows light, cylindrical", dict(tb=2)), ("table 3, mass follows light, spherical", dict(tb=3)), ("table 5, stars and halo, spherical", dict(tb=5)), ("best quality only", dict(keep=lambda d: d["Q"] == 3)), ("nearer than z 0.04 left out", dict(keep=lambda d: d["z"] > .04)), ("without the scatter term", dict(term=False)))
for ft in ("canonical", "alt"):
    r = R[ft]["main"]; nr, nb = r["left_red"][2], r["left_blue"][2]; cl = r["climb"][2]; P(f"\n[{ft}] need outside, both skies: red {nr[2]:.2f} +- {nr[3]:.2f}, blue {nb[2]:.2f} +- {nb[3]:.2f}; red need climbs {cl[0]:.2f} +- {cl[1]:.2f}")
    for nm, k in V:
        a, b = fit(ft, True, **k), fit(ft, False, **k); lr, lb = nr[2] - a[1], nb[2] - b[1]; er, eb = np.hypot(nr[3], a[2]), np.hypot(nb[3], b[2]); wd = "SHORT" if lr - 2 * er > 1.5 or lb - 2 * eb > .8 else "TOO HEAVY INSIDE" if lr + 2 * er < 0 or lb + 2 * eb < 0 else "MET"; d = cl[0] - a[3]; e = np.hypot(cl[1], a[4]); P(f"  {nm:42s} weighed red {a[1]:.2f}, blue {b[1]:.2f} +- {b[2]:.2f} (n {a[0]}, {b[0]}); left red {lr:+.2f} +- {er:.2f}, blue {lb:+.2f} +- {eb:.2f} -> B {wd}; stars climb {a[3]:.2f}, need less stars {d:+.2f} +- {e:.2f} -> D {'FASTER' if d > 2 * e else 'NOT SEEN'}")
    for t in (.05, -.05): a, b = (r[f"left_{q}"][2][4] * 10 ** t for q in ("red", "blue")); lb = nb[2] - b; P(f"  all weights {t:+.2f} dex: left red {nr[2] - a:+.2f}, blue {lb:+.2f} +- {nb[1]:.2f}{' -> TOO HEAVY INSIDE' if lb + 2 * nb[1] < 0 else ''}")
open(os.path.join(HERE, "rbc1_after.out"), "w").write("\n".join(O) + "\n")
