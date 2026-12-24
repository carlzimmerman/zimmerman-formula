#!/usr/bin/env python3
"""CGS1B step 3: the four checks of section 7, before b is looked at. b itself is never printed here.
python3 -B cgs1b_checks.py canonical|alt
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json; sys.dont_write_bytecode = True
import numpy as np, cgs1b_lib as L, cgs1b_forecast as F
def shuffle_x(h, rng, step=.1, lo=9.7):
    m = ((h["mb"] - lo) / step).astype(int); x = h["x"].copy()
    for k in np.unique(m): j = np.flatnonzero(m == k); x[j] = x[rng.permutation(j)]
    return x
if __name__ == "__main__":
    foot = sys.argv[1]; out = []; say = lambda *a: (print(*a, flush=True), out.append(" ".join(map(str, a)))); h, c = L.hosts(); i = c["h"]; rng = np.random.default_rng(77); f = L.setup(h, c, foot); p = f.run(); base = f; nb = f.nb; fl = 1 / (1 + np.exp(-p[nb + 1:])); say(foot, "fit ended:", f.last.message, "steps", f.last.nit, "| floor share, mean over companions", fl[f.c].mean().round(3), "range", fl.min().round(3), fl.max().round(3)); say("  floor share by ring", [round(float(fl[f.c][c["R"] < q][-0:].mean()), 3) if q == 80 else round(float(fl[f.c][(c["R"] >= q - w) & (c["R"] < q)].mean()), 3) for q, w in ((80, 50), (150, 70), (300, 150))])
    # 2 speed with mass
    g = L.setup(h, c, foot, linear=True); q = g.run(); e = np.sqrt(np.diag(g.hess(q))); s0 = np.log10(L.law_s(h["mb"][i], c["R"], foot)); own = np.polyfit(h["mb"][i], s0, 1)[0]; J = dict(mass_slope=float(own + q[1]), mass_err=float(e[1])); say(f"check 2: slope of log speed with ordinary mass {own + q[1]:.3f} +- {e[1]:.3f} ({(own + q[1]) / e[1]:.1f} errors; the law's own {own:.3f})")
    # 1 shuffled gas shares
    b = []
    for k in range(300): hh = dict(h, x=shuffle_x(h, rng)); u = L.setup(hh, c, foot).like(base); b.append(u.run()[nb])
    J["shuffle"] = [float(np.mean(b)), float(np.std(b))]; say(f"check 1: 300 shuffles, mean b {np.mean(b):+.4f} (error of the mean {np.std(b) / 300 ** .5:.4f}), spread {np.std(b):.4f}")
    # 4 sabotage
    d = c["dv"] * 10 ** (-.06 * h["x"][i]); v = []
    u = L.setup(h, c, foot, dv=np.where(np.abs(d) < 1000, d, c["dv"])).like(base); J["sabotage_all"] = float(u.run()[nb] - p[nb]); d2 = np.where(np.abs(c["dv"]) < 400, d, c["dv"]); u = L.setup(h, c, foot, dv=d2).like(base); J["sabotage_400"] = float(u.run()[nb] - p[nb]); say(f"check 4: speeds times 10^(-0.06 x) move b by {J['sabotage_all']:+.4f} (all companions, those pushed past the window left alone); {J['sabotage_400']:+.4f} (only those within 400 km/s)")
    # 3 planted skies: real places, floor shares as fitted, star masses with error
    p0, _ = L.hosts(lo=7.5, hi=12.5); D = F.density(p0); T = F.truth(h, D, .12); J["plant"] = {}; R = c["R"]
    for name in ("law", "lensing", "moster", "behroozi"):
        tr = L.inner(h, i, R, np.log10(F.width(name, h, i, R, foot, T))) - L.inner(h, i, R, s0); b = []
        for k in range(300):
            ms = h["msS"] + T[0] + T[1] * rng.normal(size=len(h["mb"])); s = np.sqrt(F.model_s2(name, ms[i], h["lgas"][i], R, foot) + 25 ** 2); g_ = rng.normal(size=len(i)) * s; z = rng.random(len(i)) < fl[f.c]; dv = np.where(z, rng.uniform(-1000, 1000, len(i)), g_); dv = np.where(np.abs(dv) < 1000, dv, 0.5 * g_); u = L.setup(h, c, foot, dv=dv).like(base); b.append(u.run()[nb])
        J["plant"][name] = [float(tr), float(np.mean(b)), float(np.std(b))]; say(f"check 3: planted {name:8s} true {tr:+.4f} comes back {np.mean(b):+.4f} +- {np.std(b) / 300 ** .5:.4f}; one sky's spread {np.std(b):.4f}")
    json.dump(J, open(os.path.join(L.HERE, f"cgs1b_checks_{foot}.json"), "w"), indent=1); open(os.path.join(L.HERE, f"cgs1b_checks_{foot}.out"), "w").write("\n".join(out) + "\nInformation only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
