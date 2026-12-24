#!/usr/bin/env python3
"""WBM9, shared parts (rules: FROZEN_CRITERIA.md, 899cc5c85a): star properties, colour excess, the fit of the correction, the two readings.
Real speeds are only handed out by Lane.real(sample, which): which = 'strong' leaves every other pair as nan.
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import numpy as np
np.seterr(all="ignore")                                                  # this computer's matrix library raises false alarms; results are checked to be finite
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); EXT = os.path.join(ROOT, "_external_data"); OUT = os.path.join(EXT, "wbm9"); SHARED = os.path.join(EXT, "wbm_shared"); SK5 = os.path.join(EXT, "wbm5")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24", "WBM5_wide_against_close_pairs"))
import wbm5_match as M5  # noqa: E402
W = M5.W; A0 = M5.A0; FOOTS = ("canonical", "alt"); SAM = ("U", "R", "cU", "cR"); GAM = W.FLOOR
SYS = {"U": {"canonical": .0412, "alt": .0300}, "R": {"canonical": .0200, "alt": .0279}}
CUT, H0 = .3, .2; PROP = ("MGb", "MGf", "colb", "colf", "dist", "lnerr", "ruwe")


def wmed(v, w):
    o = np.argsort(v); c = np.cumsum(w[o]); t = c - w[o] / 2; return np.interp(c[-1] / 2, t, v[o])


class Lane:
    def __init__(self):
        self.Z = np.load(os.path.join(SHARED, "pairs.npz")); W.H.models(); self.P = {s: M5.props(self.Z, s) for s in SAM}; P = self.P
        mg = np.concatenate([P[s][k] for s in "UR" for k in ("MGb", "MGf")]); co = np.concatenate([P[s][k] for s in "UR" for k in ("colb", "colf")]); o = np.argsort(mg, kind="stable"); mg, co = mg[o], co[o]
        ce = np.arange(150, len(mg) - 150, 40); self.track = (mg[ce], np.array([np.median(co[i - 150:i + 151]) for i in ce]))
        for s in SAM:
            p = P[s]; mb, mf = (W.wbp.mass_of_MG(p[k]) for k in ("MGb", "MGf")); p["wb"], p["wf"] = mb / (mb + mf), mf / (mb + mf); p["xb"], p["xf"] = (p[a] - np.interp(p[b], *self.track) for a, b in (("colb", "MGb"), ("colf", "MGf")))
            self.terms(p)
        self.sk = {}; self.m = {}; self.pull = {}
        for s in SAM:
            z = self.sky("main", s, "N"); self.m[s] = np.log(np.median(z, 0))
            for f in FOOTS:                                              # the law's extra speed pair by pair, smoothed in pull (sky medians are noisy)
                d = np.log(np.median(self.sky("main", s, "B_" + f), 0)) - self.m[s]; y = np.log(P[s]["gN"] / A0[f]); self.pull[s, f] = np.polyval(np.polyfit(y, d, 4), y)

    def terms(self, p):
        x = lambda k: np.clip(p[k], -CUT, CUT); h = lambda k: (p[k] - 7) / 2
        p["t0"] = p["wb"] * x("xb") + p["wf"] * x("xf"); p["t1"] = p["wb"] * x("xb") * h("MGb") + p["wf"] * x("xf") * h("MGf"); p["t2"] = p["wb"] * h("MGb") + p["wf"] * h("MGf")

    def delta(self, s, b):
        """ln(true mass / our mass) of every pair; b = (b0, b1[, brightness slope])."""
        p = self.P[s]; b = np.r_[b, 0, 0][:3]; e = lambda n: np.clip(p["x" + n], -CUT, CUT) * (b[0] + b[1] * (p["MG" + n] - 7) / 2) + b[2] * (p["MG" + n] - 7) / 2
        return np.log(p["wb"] * np.exp(e("b")) + p["wf"] * np.exp(e("f")))

    def sky(self, case, s, g):
        k = (case, s, g)
        if k not in self.sk:
            f = os.path.join(OUT, case[1:] + ".npz") if case[0] == "@" else os.path.join(SK5, "sky_%s.npz" % case)
            with np.load(f) as z:
                self.sk[k] = z[s + "|" + g].astype(np.float32)
        return self.sk[k]

    def real(self, s, which):
        v = W.arr({k: self.Z["%s_main|%s" % (s, k)] for k in W.COLS})[1]
        if which == "strong":
            v = np.where(self.P[s]["gN"] > 4 * A0["canonical"], v, np.nan)
        return v

    # ---------------------------------------------------------- the correction
    def design(self, f, samples="UR", lim=4.0, third=False, xlim=None, pick=None):
        """strong pairs of the samples and the matrix of the fit. Columns: colour, colour x brightness, [brightness], pull, one level per sample."""
        X, ix, m = [], {}, []
        for i, s in enumerate(samples):
            p = self.P[s]; k = p["gN"] > lim * A0[f]
            if xlim:
                k = k & (abs(p["xb"]) < xlim) & (abs(p["xf"]) < xlim)
            if pick:
                k = k & pick[s]
            j = np.flatnonzero(k); ix[s] = j; lev = np.zeros((len(j), len(samples))); lev[:, i] = 1
            X.append(np.column_stack([p["t0"][j] / 2, p["t1"][j] / 2] + ([p["t2"][j] / 2] if third else []) + [self.pull[s, f][j], lev])); m.append(self.m[s][j])
        return dict(X=np.concatenate(X), ix=ix, m=np.concatenate(m), k=3 if third else 2, s=samples)

    @staticmethod
    def solve(X, r, tau=.5, w=None, h=H0):
        w = np.ones(len(r)) if w is None else w; q = 2 * tau - 1; b = np.linalg.lstsq(X, r, rcond=None)[0]
        for _ in range(60):
            t = np.tanh((r - X @ b) / h); g = X.T @ (w * (t - q)); J = (X * (w * np.maximum(1 - t * t, .02))[:, None]).T @ X / h; d = np.linalg.solve(J, g); b = b + np.clip(d, -1, 1)
            if np.max(abs(d)) < 1e-6:
                break
        return b

    def beta(self, D, v, tau=.5, w=None):
        """v[s]: scaled speeds of all pairs of sample s. Returns (b0, b1[, brightness])."""
        r = np.log(np.concatenate([v[s][D["ix"][s]] for s in D["s"]])) - D["m"]; assert np.isfinite(r).all(); return self.solve(D["X"], r, tau, None if w is None else np.concatenate([w[s][D["ix"][s]] for s in D["s"]]))[:D["k"]]

    # ---------------------------------------------------------- the matching
    def sets(self, s, f, xlim=None, way="near3"):
        """weak pairs, partners and their weights (photometry only). way: near3 (tail-balanced), pool (all strong pairs, balanced), wbm5 (as it was)."""
        p = self.P[s]; y = p["gN"] / A0[f]; ok = np.ones(len(y), bool) if not xlim else (abs(p["xb"]) < xlim) & (abs(p["xf"]) < xlim); a, b = np.flatnonzero((y < 1) & ok), np.flatnonzero((y > 4) & ok); wk, st = np.isin(np.arange(len(y)), a), np.isin(np.arange(len(y)), b)
        if way == "wbm5":
            i, j, w, _ = M5.match(p, wk, st, s); q = np.zeros(len(y)); np.add.at(q, j.ravel(), w.ravel()); n = q > 0; return dict(ni=i, di=np.flatnonzero(n), dw=q[n], info=self.tails(p, i, np.flatnonzero(n), q[n]))
        if way == "near3":
            _, j, w, _ = M5.match(p, wk, st, s, cal=np.inf); q = np.zeros(len(y)); np.add.at(q, j.ravel(), w.ravel()); b = np.flatnonzero(q > 0); q = q[b]
        else:
            q = np.ones(len(b))
        C = [(p[k] - p[k][a].mean()) / p[k][a].std() for k in PROP] + [t(p[k]).astype(float) for k in ("xb", "xf") for t in (lambda x: x > .1, lambda x: x < -.1, lambda x: x > .2)]
        C = np.stack([c for c in C if c[a].std() > 0 and c[b].std() > 0], 1); T = C[a].mean(0); G = C[b] - T; lam = np.zeros(C.shape[1])
        for _ in range(200):                                             # entropy balancing: weights q exp(G lam) with zero mean of G
            u = G @ lam; w = q * np.exp(u - u.max()); w /= w.sum(); g = w @ G; Hs = (G * w[:, None]).T @ G - np.outer(g, g) + 1e-9 * np.eye(len(g)); d = np.linalg.solve(Hs, g); lam -= d * min(1, 2 / max(1e-9, np.abs(G @ d).max()))
            if np.max(abs(g)) < 1e-8:
                break
        return dict(ni=a, di=b, dw=w, info=self.tails(p, a, b, w))

    @staticmethod
    def tails(p, a, b, w):
        w = w / w.sum(); sh = {"%s%s" % (k, n): [round(float(t(p[k][a]).mean()), 4), round(float(w @ t(p[k][b])), 4)] for k in ("xb", "xf") for n, t in ((">.1", lambda x: x > .1), ("<-.1", lambda x: x < -.1), (">.2", lambda x: x > .2))}; e = lambda x: (x["xb"] > .1) | (x["xf"] > .1)
        r = lambda i: (p["xb"][i] > .1) | (p["xf"][i] > .1); sh["either>.1"] = [round(float(r(a).mean()), 4), round(float(w @ r(b)), 4)]
        return dict(weak=len(a), partners=len(b), effective=round(float(1 / (w ** 2).sum())), worst_mean=round(max(abs(float(p[k][a].mean() - w @ p[k][b])) / p[k][a].std() for k in PROP), 4), worst_tail=round(max(abs(x - y) for k, (x, y) in sh.items() if k[0] == "x"), 4), shares=sh)

    # ---------------------------------------------------------- the readings
    def ratio(self, v, d, S, wn=None):
        """ln of the ratio of middle corrected speeds; d = ln mass correction."""
        u = np.log(v) - d / 2; a, b = S["ni"], S["di"]; return float(wmed(u[a], np.ones(len(a)) if wn is None else wn[a]) - wmed(u[b], S["dw"] if wn is None else S["dw"] * wn[b]))

    def fit(self, s, v, d, f, seeds=2, keep=None):
        k = slice(None) if keep is None else keep; g = self.P[s]["gN"] * np.exp(d); u = v * np.exp(-d / 2)
        q = np.mean([W.H.gamma_fit(g[k].astype(float), u[k].astype(float), f, np.random.default_rng([7, i]))[:3:2] for i in range(seeds)], 0); return q


def share(f, real, N, B, kind, boot=None):
    """real[s], N[s], B[s] (skies): share of the boost near, far, together with z from both and the errors. boot[s]: scatter of resamplings."""
    out = {}
    for tag, vs in (("", "UR"), (" near", "U"), (" far", "R")):
        e, sy, d = {}, {}, {}
        for s in vs:
            d[s] = B[s].mean() - N[s].mean(); e[s] = max(N[s].std(ddof=1), boot[s] if boot else 0); sy[s] = SYS[s][f] * (1 if kind == "fit" else d[s] / (GAM[f] - 1))
        w = {s: 1 / (e[s] ** 2 + sy[s] ** 2) for s in vs}; t = sum(w.values()); w = {s: x / t for s, x in w.items()}; J = lambda S: sum(w[s] * S[s] for s in vs); r, D, Sy = J(real), J(d), J(sy); bt = np.sqrt(sum((w[s] * boot[s]) ** 2 for s in vs)) if boot else 0; n, b = J(N), J(B); q = {}
        for nm, S in (("N", n), ("B", b)):
            st = max(float(S.std(ddof=1)), bt); er = float(np.hypot(st, Sy)); q["z" + nm] = round(float((r - S.mean()) / er), 2); q["st" + nm] = st / abs(D); q["e" + nm] = er / abs(D)
        assert np.isfinite(r); out[tag.strip() or "all"] = dict(A=round(float((r - n.mean()) / D), 3), err=round(max(q["eN"], q["eB"]), 3), stat=round(max(q["stN"], q["stB"]), 3), zN=q["zN"], zB=q["zB"], apart=round(1 / max(q["eN"], q["eB"]), 2), value=round(float(r), 4), skyN=round(float(n.mean()), 4), skyB=round(float(b.mean()), 4), w=w, D=float(D), n0=float(n.mean()))
    return out


def word(z, tag="all"):
    a, b = [abs(z[f][tag]["zN"]) for f in FOOTS], [abs(z[f][tag]["zB"]) for f in FOOTS]
    for near, far, nm in ((a, b, "NEWTON"), (b, a, "TO THE BOOST")):
        if max(near) < 2 and min(far) >= 2:
            return "FAVOURS " + nm.replace("TO ", "") if min(far) >= 3 else "LEANS " + nm
    return "CANNOT TELL"


def lane_word(a, b, agree):
    side = lambda w: "N" if "NEWTON" in w else "B" if "BOOST" in w else ""
    return "CANNOT TELL" if not agree or not side(a) or side(a) != side(b) else (a if a.startswith("LEANS") else b)
