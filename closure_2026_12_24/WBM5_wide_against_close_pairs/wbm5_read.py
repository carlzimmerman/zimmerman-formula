#!/usr/bin/env python3
"""WBM5, checks and reading (rules: FROZEN_CRITERIA.md).
  python3 -B wbm5_read.py known SHARED OUT     K1, K2, K4, K5 on made-up speeds only                -> wbm5_known.json
  python3 -B wbm5_read.py fake SHARED OUT N 0  the same program on a made-up sky                -> OUT/fake_*.json
  python3 -B wbm5_read.py real SHARED OUT      the gate T1, then everything on the real pairs      -> wbm5.json
Resampling: one random weight for each pair in the numerator and one for each pair in the denominator, matched sets held fixed (as in the skies).
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
np.seterr(all="ignore")                                             # this computer's matrix library raises false alarms; results are checked to be finite
from wbm5_match import HERE, ROOT, A0, W
FOOTS = ("canonical", "alt"); SYS = {"U": {"canonical": .0412, "alt": .0300}, "R": {"canonical": .0200, "alt": .0279}}; GAM = W.FLOOR
QS = np.arange(.1, .95, .1); SETS = ("main", "strict", "close", "both", "T1", "T2", "T3", "samesep_light", "samesep_heavy", "samepull_light", "samepull_heavy"); NB = 1000
WB2 = os.path.join(ROOT, "closure_2026_12_23", "WBM2_every_repair_at_once")


def quant(v, w, qs):
    """weighted quantiles along the last axis; v (sky, pair) or (pair,), w (pair,) or like v."""
    v = np.atleast_2d(v).astype(float); o = np.argsort(v, 1); s = np.take_along_axis(v, o, 1); w = np.broadcast_to(w, v.shape); c = np.take_along_axis(w, o, 1); t = np.cumsum(c, 1) - c / 2; T = c.sum(1)
    return np.array([np.interp(np.asarray(qs) * T[i], t[i], s[i]) for i in range(len(v))])


def logs(v, g, wn=None, wd=None):
    """ln of the ratio at the nine deciles (column 4 is the middle speed)."""
    a = quant(np.atleast_2d(v)[:, g["ni"]], g["nw"] if wn is None else wn, QS); b = quant(np.atleast_2d(v)[:, g["di"]], g["dw"] if wd is None else wd, QS); return np.log(a / b)


def boot(v, g, nb=NB, seed=1):
    r = np.random.default_rng(seed); out = []
    for i in range(nb):
        u = r.exponential(size=len(v)); out.append(logs(v, g, g["nw"] * u[g["ni"]], g["dw"] * u[g["di"]])[0])
    return np.array(out)


class Lane:
    def __init__(self, shared, out):
        self.Z = np.load(os.path.join(shared, "pairs.npz")); self.out = out; M = np.load(os.path.join(out, "match.npz"))
        self.g = {(z, f, n): {k: M["%s|%s|%s|%s" % (z, f, n, k)] for k in ("ni", "nw", "di", "dw")} for z in "UR" for f in FOOTS for n in SETS}; self.mem, self.D = {}, None

    def sky(self, case, z, grav):
        S = np.load(os.path.join(self.out, "sky_%s.npz" % case)); return np.concatenate([S["%s|%s" % (s, grav)] for s in (z, "c" + z)], 1)

    def L(self, case, z, f, n, h):
        """nine log ratios of every sky; h is N or B."""
        k = (case, z, f, n, h)
        if k not in self.mem:
            v = self.sky(case, z, "N" if h == "N" else "B_" + f)
            for m in (SETS if case in ("main", "known", "seponly") else ("main", "T1") if not case.startswith("alpha") else ("main",)):
                self.mem[case, z, f, m, h] = logs(v, self.g[z, f, m])
        return self.mem[k]

    def disc(self, z, f, n="main"):
        """weights that best part the two gravities, from the main skies only."""
        a, b = self.L("main", z, f, n, "N"), self.L("main", z, f, n, "B"); d = b.mean(0) - a.mean(0); C = (np.cov(a.T) + np.cov(b.T)) / 2; u = np.linalg.solve(C, d); return u / (u @ d), C

    def speeds(self, z, name="main"):
        return np.concatenate([W.arr({k: self.Z["%s_%s|%s" % (s, name if s == z else "main", k)] for k in W.COLS})[1] for s in (z, "c" + z)])

    def joint(self, f, case="main", n="main", stat="S1", votes="UR", sysk=1.0, val=None):
        """val[z]: nine log ratios of the real pairs (or None); returns z from Newton and the law, and the share A."""
        R, E, m = {}, {}, {}
        for z in votes:
            a, b = self.L(case, z, f, n, "N"), self.L(case, z, f, n, "B"); r = val[z][0]; e = val[z][1]
            if stat == "S2":
                u, _ = self.disc(z, f, n); a0 = a.mean(0); a, b, r, e = (a - a0) @ u, (b - a0) @ u, (r - a0) @ u, float((e @ u).std(ddof=1))
            else:
                a, b, r, e = a[:, 4], b[:, 4], r[4], float(e[:, 4].std(ddof=1))
            d = b.mean() - a.mean(); m[z] = (a, b, r, d); E[z] = (e, sysk * SYS[z][f] / (GAM[f] - 1) * d)
        w = {z: 1 / (max(E[z][0], m[z][0].std(ddof=1)) ** 2 + E[z][1] ** 2) for z in votes}; T = sum(w.values()); w = {z: x / T for z, x in w.items()}; k = min(len(x[0]) for x in m.values())
        assert all(np.isfinite(q).all() for x in m.values() for q in x); out = {}; sy = sum(w[z] * E[z][1] for z in votes); bt = np.sqrt(sum((w[z] * E[z][0]) ** 2 for z in votes)); r = sum(w[z] * m[z][2] for z in votes); d = sum(w[z] * m[z][3] for z in votes)
        for h, i in (("N", 0), ("B", 1)):
            J = sum(w[z] * m[z][i][:k] for z in votes); st = max(float(J.std(ddof=1)), float(bt)); e = float(np.hypot(st, sy)); out["z" + h] = round(float((r - J.mean()) / e), 2); out["e" + h] = round(e, 4); out["sky" + h] = round(float(J.mean()), 4); out["scatter" + h] = round(float(J.std(ddof=1)), 4)
        out.update(ln=round(float(r), 4), resampled=round(float(bt), 4), system=round(float(sy), 4), A=round(float((r - out["skyN"]) / d), 3), eA=round(max(out["eN"], out["eB"]) / abs(float(d)), 3), apart=round(abs(float(d)) / max(out["eN"], out["eB"]), 2)); return out


def word(z):
    a, b = [abs(z[f]["zN"]) for f in FOOTS], [abs(z[f]["zB"]) for f in FOOTS]
    for near, far, nm in ((a, b, "NEWTON"), (b, a, "TO THE BOOST")):
        if max(near) < 2 and min(far) >= 2:
            return "FAVOURS " + nm.replace("TO ", "") if min(far) >= 3 else "LEANS " + nm
    return "CANNOT TELL"


def known(shared, out):
    K = Lane(shared, out); B = json.load(open(os.path.join(HERE, "wbm5_match.json"))); J = dict(K1={k: v["worst"] for k, v in B.items() if "balance" in v}); J["K1 main ok"] = all(v < .1 for k, v in J["K1"].items() if k.endswith(("main", "strict", "T1"))); J["K2"], J["K4"], J["K5"], J["skies"] = {}, {}, {}, {}
    fake = np.zeros((1, 9)); val = {z: (np.zeros(9), np.zeros((2, 9))) for z in "UR"}
    for f in FOOTS:
        for z in "UR":
            u, _ = K.disc(z, f); a, b = (K.L("main", z, f, "main", h) for h in "NB"); x, y = (K.L("known", z, f, "main", h) for h in "NB"); d = b.mean(0) - a.mean(0); n = len(x)
            for nm, g in (("S1", lambda q: (q - a.mean(0))[:, 4] / d[4]), ("S2", lambda q: (q - a.mean(0)) @ u)):
                r = [(float(g(q).mean() - t), float(np.hypot(g(q).std(ddof=1) / n ** .5, g(p).std(ddof=1) / len(p) ** .5))) for q, p, t in ((x, a, 0), (y, b, 1))]; J["K2"]["%s %s %s" % (z, f, nm)] = [round(v, 3) for q in r for v in q] + [bool(all(abs(q[0]) < 2 * q[1] for q in r))]
            J["skies"]["%s %s" % (z, f)] = {q: [round(float(v), 4) for v in (a[:, 4].mean(), b[:, 4].mean(), a[:, 4].std(ddof=1))] for q, a, b in [(q, K.L("main", z, f, q, "N"), K.L("main", z, f, q, "B")) for q in SETS]}
            v = K.sky("known", z, "N")[:8]; F = {}
            for nm in ("mass2", "noplx"):                                 # the factor on the scaled speed at the same observed motion
                q = lambda t, k: K.Z["%s_%s|%s" % (z, t, k)]; c = np.ones(v.shape[1]); m = len(q("main", "d_pc")); sc = lambda t: q(t, "d_pc") * np.sqrt(q(t, "sep_kAU") / (q(t, "M1_msun") + q(t, "M2_msun")))
                c[:m] = sc(nm) / sc("main"); F[nm] = [round(float((logs(v * c, K.g[z, f, "main"]) - logs(v, K.g[z, f, "main"]))[:, 4].mean()), 4), round(float(np.log(np.median(c[:m]))), 4)]
            J["K5"]["%s %s" % (z, f)] = F
        for st in ("S1", "S2"):
            q = K.joint(f, stat=st, val=val); J["K4"][f + " " + st] = dict(apart=q["apart"], apart_no_systematic=K.joint(f, stat=st, val=val, sysk=0)["apart"])
    J["ok"] = dict(K1=J["K1 main ok"], K2=all(v[-1] for v in J["K2"].values()), K4=all(J["K4"][f + " S1"]["apart"] >= 2 for f in FOOTS), K5=all(abs(x[0]) < .02 for v in J["K5"].values() for x in v.values()))
    json.dump(J, open(os.path.join(HERE, "wbm5_known.json"), "w"), indent=1)
    for k in ("K2", "K4", "K5", "ok"):
        print(k); [print("   ", q, v) for q, v in J[k].items()]
    print("skies: ln ratio of middle speeds, Newton, the law, scatter")
    for k, v in J["skies"].items():
        print("   ", k, "  ".join("%s %+.3f %+.3f (%.3f)" % (q, *x) for q, x in v.items()))


if __name__ == "__main__":
    if sys.argv[1] == "known":
        known(*sys.argv[2:4])
    else:
        import wbm5_real; wbm5_real.real(sys.argv[2], sys.argv[3], (sys.argv[4], int(sys.argv[5])) if sys.argv[1] == "fake" else None)
