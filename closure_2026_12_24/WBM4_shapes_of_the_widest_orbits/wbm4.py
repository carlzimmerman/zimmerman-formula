#!/usr/bin/env python3
"""WBM4, reading of the angles (rules: FROZEN_CRITERIA.md). Needs the stores of wbm4_engine.py.
  python3 -B wbm4.py known          K1 to K4 on made-up pairs                                 -> wbm4_known.json
  python3 -B wbm4.py angles         parts 1 and 2 on the real angles                          -> wbm4_angles.json
  python3 -B wbm4.py recipe         part 3                                                    -> wbm4_recipe.json
  python3 -B wbm4.py speeds NPROC   parts 4a, 4b and 5                                        -> wbm4_speeds.json
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import multiprocessing as mp
import numpy as np
from scipy.optimize import minimize
import wbm4_engine as E
X, W, OUT, A0 = E.X, E.W, E.OUT, E.A0
FOOTS = X.FOOTS; OWN = ("U", "R", "cU", "cR"); CORNER = X.CORNER; OURS = np.array([1.40, 1.56, 1.02, .84])
EE = np.r_[np.linspace(0, .9, 19), np.linspace(.9, 1, 11)[1:]]; EM = (EE[1:] + EE[:-1]) / 2; EM[-1] = .996; PE = np.linspace(0, 90, 10)
CL, WD = np.array([.3, .42, .6, .85, 1.2, 1.55, 2]), np.array([2, 2.45, 3, 3.7, 4.5, 5.6, 7, 8.8, 11, 16.5, 30]); EDG = {"U": WD, "R": WD, "cU": CL, "cR": CL, "F": np.r_[CL, WD[1:]]}
GROUP = np.log([.3, 2, 4.5, 30]); PUBN, PUBV, PUBE = X.PUB
FULLN, FULLV, FULLE = np.log([.42, .75, 1.78, 5.62, 17.8]), np.array([.94, 1.20, 1.30, 1.32, 1.17]), np.array([.04, .05, .055, .085, .145])
F0E = (1 + A0) * EM ** A0; CIRC, RAD = (EM < .3) / .3, (EM > .95) / .05
_c = {}


def store(var, s):
    p = os.path.join(OUT, "lib_%s_%s.npz" % (var, s)); p = p if os.path.exists(p) else os.path.join(OUT, "lib_N_%s.npz" % s)
    if p not in _c:
        z = np.load(p); _c[p] = {k: z[k] for k in z.files}
    return _c[p]


def real(s):
    """separation, angle and the other columns of the real pairs"""
    if ("r", s) not in _c:
        if s == "F":
            z = np.load(os.path.join(OUT, "fresh.npz")); d = {k: z[k] for k in z.files if "|" not in k}
        else:
            z = np.load(os.path.join(E.SHARED, "pairs.npz")); o = np.load(os.path.join(OUT, "own.npz")); d = {k: z["%s_main|%s" % (s, k)] for k in W.COLS + ["q"]}; d.update({k.split("|")[1]: o[k] for k in o.files if k.split("|")[0] == s})
        _c["r", s] = d
    return _c["r", s]


ang = lambda q: np.degrees(.5 * np.arccos(np.clip(q, -1, 1)))


def subs(s):
    return np.clip(np.digitize(real(s)["sep_kAU"], EDG[s]) - 1, 0, len(EDG[s]) - 2)      # a few pairs a hair outside after the parallax correction


def lnsub(s):
    b, l = subs(s), np.log(real(s)["sep_kAU"]); return np.array([l[b == j].mean() for j in range(len(EDG[s]) - 1)])


def template(var, s, pair=None, draw=None):
    """counts (sub-bin, eccentricity, angle); pair: which pairs, draw: which single draws"""
    L = store(var, s); nk, n = L["e"].shape; b = np.broadcast_to(subs(s), (nk, n)); m = np.ones((nk, n), bool) & (b >= 0)
    if pair is not None:
        m &= pair
    if draw is not None:
        m &= draw(L)
    i = np.digitize(L["e"][m], EE) - 1; j = np.minimum((L["psi"][m] / 10).astype(int), 8); nb = len(EDG[s]) - 1; i = np.clip(i, 0, len(EM) - 1)
    return np.bincount((b[m] * len(EM) + i) * 9 + j, minlength=nb * len(EM) * 9).reshape(nb, len(EM), 9).astype(float)


def counts(s, q, m=None):
    b = subs(s); ok = np.isfinite(q) & (b >= 0); ok = ok if m is None else ok & m; j = np.minimum((ang(q[ok]) / 10).astype(int), 8); nb = len(EDG[s]) - 1
    return np.bincount(b[ok] * 9 + j, minlength=nb * 9).reshape(nb, 9).astype(float)


def wpow(al):
    al = np.atleast_1d(al)[:, None]; return (1 + al) * EM ** al / F0E


def pred(H, al, c=0.0, r=0.0, ch=0.0):
    w = (1 - c - r) * wpow(al) + c * CIRC / F0E + r * RAD / F0E if np.ndim(c) == 0 else (1 - c - r)[:, None] * wpow(al) + c[:, None] * CIRC / F0E + r[:, None] * RAD / F0E
    p = np.einsum("be,bej->bj", w, H); p /= p.sum(1, keepdims=True); return p if np.ndim(ch) == 0 and ch == 0 else (1 - ch) * p + ch / 9


class Data:
    """several samples side by side: counts N, templates H, mean ln separation"""
    def __init__(self, parts, chance=None):
        self.N = np.concatenate([p[0] for p in parts]); self.H = np.concatenate([p[1] for p in parts]); self.l = np.concatenate([p[2] for p in parts]); self.g = np.clip(np.digitize(self.l, GROUP) - 1, 0, 2); self.ch = 0.0 if chance is None else np.where(self.l > np.log(11), chance[1], chance[0])[:, None]
        self.use = self.N.sum(1) > 0

    def m2(self, al, c=0.0, r=0.0):
        p = pred(self.H, np.clip(al, -.5, 4), c, r, self.ch); return -2 * (self.N * np.log(np.maximum(p, 1e-9)))[self.use].sum()

    def curve(self, v, at=CORNER):
        return np.interp(self.l, at, v)

    def cut(self, lo):
        """only sub-bins beyond lo kAU"""
        o = object.__new__(Data); m = self.l > np.log(lo); o.N, o.H, o.l, o.g, o.use = self.N[m], self.H[m], self.l[m], self.g[m], self.use[m]; o.ch = self.ch if np.ndim(self.ch) == 0 else self.ch[m]; return o


def hess(f, x, h=.04):
    n = len(x); C = np.zeros((n, n)); I = np.eye(n) * h; f0 = f(x)
    for i in range(n):
        for j in range(i, n):
            C[i, j] = C[j, i] = (f(x + I[i] + I[j]) - f(x + I[i] - I[j]) - f(x - I[i] + I[j]) + f(x - I[i] - I[j])) / (4 * h * h) if i != j else (f(x + I[i]) + f(x - I[i]) - 2 * f0) / h ** 2
    return C


def free(D, prior=1.5):
    f = lambda v: D.m2(D.curve(v)) + (((v - 1) / prior) ** 2).sum(); z = minimize(f, np.array([1.3, 1.3, 1.1, 1.0]), method="Powell", options=dict(xtol=1e-3, ftol=1e-7)); C = np.linalg.inv(hess(f, z.x) / 2); return z.x, C, D.m2(D.curve(z.x))


def dist(D, at, v, e, base, C=None):
    """D of a curve that may move inside its errors (e) or its covariance (C)"""
    P = np.linalg.inv(C) if C is not None else np.diag(1 / np.asarray(e) ** 2); f = lambda x: D.m2(D.curve(x, at)) + (x - v) @ P @ (x - v); z = minimize(f, v, method="Powell", options=dict(xtol=1e-3, ftol=1e-7)); return float(min(z.fun, f(np.asarray(v))) - base), z.x


def pearson(D, al, c=0.0, r=0.0):
    p = pred(D.H, al, c, r, D.ch)[D.use]; n = D.N[D.use]; m = p * n.sum(1, keepdims=True); return float(((n - m) ** 2 / m).sum()), int(n.shape[0] * 8)


def extra(D, start):
    """two more parts (circular, very eccentric) in each range of separation. Returns gain per range and best values"""
    out, best = [], []
    for g in range(3):
        m = D.g == g
        if not (m & D.use).any():
            out.append(0.0); best.append([0, 0]); continue

        def f(x):
            c = np.zeros(len(D.l)); r = c.copy(); c[m], r[m] = x[4], x[5]; return D.m2(D.curve(x[:4]), c, r) + (((x[:4] - 1) / 1.5) ** 2).sum()
        b = [(-.5, 4)] * 4 + [(0, .6), (0, .35)]; z = min((minimize(f, np.r_[start, a], method="Powell", bounds=b, options=dict(xtol=1e-3, ftol=1e-7)) for a in ([.02, .02], [.1, .1])), key=lambda q: q.fun)
        out.append(float(f(np.r_[start, 0, 0]) - z.fun)); best.append([float(q) for q in z.x[4:]] + [float(q) for q in z.x[:4]])
    return out, best


def sets(ss, var="N", q="q", pair=None, draw=None, chance=None):
    """Data for samples ss; pair: function(sample) -> mask of pairs; q: which angle"""
    P = []
    for s in ss:
        m = None if pair is None else pair(s); P.append((counts(s, real(s)[q] if q in real(s) else real(s)["q"], m), template(var, s, m, draw), lnsub(s)))
    return Data(P, chance)


def fake_counts(s, al, var, k, c=None, r=None, rng=None, pair=None):
    """one made-up sky: for every pair one draw from the store, by weight"""
    i = pick(s, al, var, rng, c, r); L = store(var, s); q = L["psi"][i, np.arange(len(i))]; m = np.ones(len(i), bool) if pair is None else pair; b = subs(s); nb = len(EDG[s]) - 1; return np.bincount(b[m] * 9 + np.minimum((q[m] / 10).astype(int), 8), minlength=nb * 9).reshape(nb, 9).astype(float)


def pick(s, al, var, rng, c=None, r=None):
    e = store(var, s)["e"].astype(float); al = np.broadcast_to(al, e.shape[1]); w = (1 + al) * np.maximum(e, 1e-4) ** (al - A0)
    if c is not None:
        w = (1 - c - r) * w + (c * (e < .3) / .3 + r * (e > .95) / .05) / np.maximum(e, 1e-4) ** A0
    V = np.cumsum(w, 0); return (V < rng.random(e.shape[1]) * V[-1]).sum(0)


curve_of = lambda s, v, at=CORNER: np.interp(np.log(real(s)["sep_kAU"]), at, v)


# ------------------------------------------------------------------ checks
def known():
    J = {}; ok = True
    for nm, ss in (("own", OWN), ("fresh", ("F",))):
        T = {s: template("N", s) for s in ss}
        for v in ((1.4, 1.5, 1.0, .85), (1.3, 1.3, 1.3, 1.17)):
            R = []
            for k in range(24):
                rng = np.random.default_rng([1, k]); D = Data([(fake_counts(s, curve_of(s, v), "N", k, rng=rng), T[s], lnsub(s)) for s in ss]); x, C, b = free(D); g, _ = extra(D, x); R.append(np.r_[x, np.sqrt(np.diag(C)), g])
            R = np.array(R); m, sd = R[:, :4].mean(0), R[:, :4].std(0, ddof=1); se = sd / 24 ** .5; good = bool(np.all((abs(m - v) < 2 * se) | (abs(m - v) < .03))); ok &= good; far = [int((R[:, 8 + g] > 11.8).sum()) for g in range(3)]
            J["K1 %s %s" % (nm, v)] = dict(mean=m.round(3).tolist(), error=se.round(3).tolist(), scatter=sd.round(3).tolist(), quoted=np.median(R[:, 4:8], 0).round(3).tolist(), ok=good, false_extra_parts=far); print("K1", nm, v, J["K1 %s %s" % (nm, v)], flush=True)
        G = []
        for k in range(12):
            rng = np.random.default_rng([2, k]); D = Data([(fake_counts(s, curve_of(s, OURS), "N", k, np.array(.1), np.array(.1), rng), T[s], lnsub(s)) for s in ss]); x, C, b = free(D); g, z = extra(D, x); G.append(np.r_[g, np.ravel([q[:2] for q in z])])
        J["K2 " + nm] = np.median(G, 0).round(3).tolist(); print("K2", nm, "gain per range, then (circular, eccentric) found per range:", J["K2 " + nm], flush=True)
    for s in "UR":                                                       # K3: old templates against the new store
        T = np.array(json.load(open(os.path.join(E.SHARED, "templates.json")))[s]); b = np.digitize(real(s)["sep_kAU"], X.SB["w"]) - 1; r = {}
        for a in (.5, 1.25, 2.0):
            for var in ("N", "IN"):
                L = store(var, s); w = (1 + a) * np.maximum(L["e"].astype(float), 1e-4) ** (a - A0); q = 2 * np.cos(np.radians(L["psi"])) ** 2 - 1; r["%s %.2f" % (var, a)] = [round(float((w * q)[:, b == j].sum() / w[:, b == j].sum()), 4) for j in range(5)]
            r["WBM2 %.2f" % a] = [round(float(np.interp(a, X.TAL, T[:, j])), 4) for j in range(5)]
        for var in ("N", "IN"):
            L = store(var, s); w = np.maximum(L["e"].astype(float), 1e-4) ** (1.3 - A0); med = []
            for j in range(5):
                v = L["vt"][:, b == j].ravel(); o = np.argsort(v); cw = np.cumsum(w[:, b == j].ravel()[o]); med.append(round(float(v[o][np.searchsorted(cw, cw[-1] / 2)]), 4))
            r["middle speed " + var] = med
        J["K3 " + s] = r; print("K3", s); [print("   ", k, v) for k, v in r.items()]
    J["K4"] = {}
    for var, V0, nm in (("N", OURS, "N"), ("n15", OURS, "n15"), ("n15", np.interp(CORNER, PUBN, PUBV), "n15, published shapes"), ("h373", np.interp(CORNER, PUBN, PUBV), "hidden 0.373, published shapes")):
        R = []
        for k in range(24):
            z = []
            for hi in (0, 1):
                P = []
                for s in "UR":
                    m = halves(s, "noise")[hi]; P.append((fake_counts(s, curve_of(s, V0), var, k, rng=np.random.default_rng([3, k]), pair=m), template("N", s, m), lnsub(s)))
                z.append(offset(Data(P).cut(4.5), V0))
            R.append([z[1][0] - z[0][0], np.hypot(z[0][1], z[1][1]), (z[0][0] + z[1][0]) / 2])
        R = np.array(R); J["K4"][nm] = [round(float(R[:, 0].mean()), 3), round(float(R[:, 0].std(ddof=1)), 3), round(float(R[:, 1].mean()), 3), round(float(R[:, 2].mean()), 3)]; print("K4 split by motion error, noisy minus quiet half, made with", nm, ":", J["K4"][nm], "(mean, scatter, quoted; whole shift of the curve)")
    J["K1 ok"] = bool(ok); json.dump(J, open(os.path.join(E.DD.HERE, "wbm4_known.json"), "w"), indent=1); print("K1 passes:", ok)


# ------------------------------------------------------------------ parts 1 and 2
def halves(s, key):
    """halves inside every sub-bin of separation: (low, high)"""
    x, b = real(s)[key], subs(s); lo = np.zeros(len(b), bool)
    for j in np.unique(b):
        i = np.flatnonzero(b == j); lo[i] = x[i] <= np.median(x[i])
    return lo, ~lo


def offset(D, v, at=CORNER):
    """one shift of the whole curve: value, error"""
    f = lambda d: D.m2(D.curve(v, at) + d); z = minimize(lambda x: f(x[0]), [0.0], method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-4)).x[0]; h = .08; return float(z), float(np.sqrt(2 / max((f(z + h) + f(z - h) - 2 * f(z)) / h ** 2, 1e-9)))


show = lambda x, C: "%s +- %s" % (np.round(x, 2), np.sqrt(np.diag(C)).round(2))


def angles():
    J = {}; pub, pe = PUBV, PUBE; cov2 = np.array(json.load(open(os.path.join(E.DD.HERE, "../../closure_2026_12_23/WBM2_every_repair_at_once/wbm2_shapes.json")))["all"]["cov"]); O2 = np.array(json.load(open(os.path.join(E.DD.HERE, "../../closure_2026_12_23/WBM2_every_repair_at_once/wbm2_shapes.json")))["all"]["corners"])

    def judge(nm, D, sys=0.0):
        x, C, b = free(D); r = dict(corners=x.round(3).tolist(), err=np.sqrt(np.diag(C)).round(3).tolist(), cov=C.tolist(), chi2=[round(q, 1) if isinstance(q, float) else q for q in pearson(D, D.curve(x))])
        r["D published"] = round(dist(D, PUBN, pub, np.hypot(pe, sys), b)[0], 1); r["D ours"] = round(dist(D, CORNER, O2, None, b, cov2 + np.eye(4) * sys ** 2)[0], 1); r["D published, whole table"] = round(dist(D, FULLN, FULLV, np.hypot(FULLE, sys), b)[0], 1)
        w = D.cut(2.0); xw, Cw, bw = free(w); r["wide only"] = dict(corners=xw.round(3).tolist(), err=np.sqrt(np.diag(Cw)).round(3).tolist(), **{"D published": round(dist(w, PUBN, pub, np.hypot(pe, sys), bw)[0], 1), "D ours": round(dist(w, CORNER, O2, None, bw, cov2)[0], 1)})
        w = D.cut(4.5); r["one shift beyond 4.5, from published"] = [round(q, 3) for q in offset(w, PUBV, PUBN)]; r["one shift beyond 4.5, from ours"] = [round(q, 3) for q in offset(w, O2)]
        J[nm] = r; print("%-34s %s  chi2 %.0f/%d  D pub %.1f (whole table %.1f)  D ours %.1f | beyond 2: D pub %.1f ours %.1f | beyond 4.5: from published %+.2f +- %.2f, from ours %+.2f +- %.2f" % (nm, show(x, C), *r["chi2"], r["D published"], r["D published, whole table"], r["D ours"], r["wide only"]["D published"], r["wide only"]["D ours"], *r["one shift beyond 4.5, from published"], *r["one shift beyond 4.5, from ours"]), flush=True); return x, C, b
    print("PART 1"); Dm = sets(OWN); x0, C0, b0 = judge("own", Dm); judge("own, near", sets(("U", "cU"))); judge("own, far", sets(("R", "cR"))); DF = sets(("F",)); xF, CF, bF = judge("fresh", DF); DA = sets(OWN + ("F",)); judge("own and fresh", DA)
    for nm, D, x in (("own", Dm, x0), ("fresh", DF, xF)):
        g, z = extra(D, x); J["extra parts " + nm] = dict(gain=[round(q, 1) for q in g], best=np.round([q[:2] for q in z], 3).tolist()); print("two more parts,", nm, ": gain per range", np.round(g, 1), " (circular, very eccentric)", np.round([q[:2] for q in z], 3).tolist())
    print("PART 2, change of alpha at 0.6, 2.5, 8, 20 kAU against the main reading")
    P = lambda f: f

    def shift(nm, D):
        x, C, b = judge(nm, D); J[nm]["shift"] = (x - x0).round(3).tolist(); print("    shift", J[nm]["shift"])
    for v in ("n12", "n15", "h0", "h373", "slow", "nofast", "noplx"):
        shift(v, sets(OWN, v))
    shift("plain subtraction", sets(OWN, q="q_plain")); shift("chance pairs 1 and 5 per cent", sets(OWN, chance=(.01, .05))); shift("parallax difference under 1.5", sets(OWN, pair=lambda s: real(s)["dplx"] < 1.5, draw=lambda L: L["dz"] < 1.5))
    print("splits at fixed separation beyond 4.5 kAU: alpha of the high half minus the low half"); J["splits"] = {}
    for nm, ss in (("own", ("U", "R")), ("fresh", ("F",))):
        for key in ("noise", "frame", "dist", "b", "ecl", "rv", "ruwe", "bright", "dplx"):
            if key not in real(ss[0]):
                if key == "b":
                    real("F")["b"] = abs(real("F")["b_gal"])
                elif key == "dist":
                    real("F")["dist"] = real("F")["d_pc"]
                else:
                    continue
            z = []
            for hi in (0, 1):
                Q = []
                for s in ss:
                    if key == "rv":
                        m = real(s)["rv"] == hi; t = template("N", s, m); m_ = m
                    elif key == "dplx":
                        m = (real(s)[key] > .6745) == bool(hi); t = template("N", s, None, lambda L: (L["dz"] > .6745) == bool(hi)); m_ = m
                    else:
                        m_ = halves(s, key)[hi]; t = template("N", s, m_)
                    Q.append((counts(s, real(s)["q"], m_), t, lnsub(s)))
                D = Data(Q).cut(4.5); D.use &= D.H.sum((1, 2)) > 0; z.append(offset(D, O2) + (int(D.N.sum()),))
            d, e = z[1][0] - z[0][0], np.hypot(z[0][1], z[1][1]); J["splits"][nm + " " + key] = dict(low=z[0], high=z[1], diff=round(d, 3), err=round(float(e), 3), z=round(float(d / e), 2)); print("  %-6s %-7s low %+.2f +- %.2f (%d)  high %+.2f +- %.2f (%d)   difference %+.2f +- %.2f  %.1f errors" % (nm, key, *z[0], *z[1], d, e, d / e), flush=True)
    json.dump(J, open(os.path.join(E.DD.HERE, "wbm4_angles.json"), "w"), indent=1)


# ------------------------------------------------------------------ part 3
def one_alpha(N, H, q=None):
    """N counts of angles in one bin, H (e, angle): alpha by full angle; by mean q if q is given"""
    if q is not None:
        a = np.linspace(-.5, 4, 181); m = np.array([(pred(H[None], t)[0] * QM).sum() for t in a]); mean, err = q.mean(), q.std() / len(q) ** .5; v = np.interp([mean - err, mean, mean + err], m, a); return float(v[1]), float((v[2] - v[0]) / 2)
    f = lambda a: -2 * (N * np.log(pred(H[None], a)[0])).sum(); z = minimize(lambda x: f(x[0]), [1.2], method="Nelder-Mead").x[0]; h = .08; return float(z), float(np.sqrt(2 / ((f(z + h) + f(z - h) - 2 * f(z)) / h ** 2)))


QM = np.array([np.sin(np.radians(2 * b)) - np.sin(np.radians(2 * a)) for a, b in zip(PE[:-1], PE[1:])]) / np.radians(2 * 10)


def recipe():
    PB = np.array([2, 10 ** .5, 10, 10 ** 1.5]); E.H.models(); e, u, vx, vy, z = E.kepler_pool(3_000_000, 9); w = u ** .6; psi = np.degrees(np.arctan2(abs(vy), abs(vx))); i = np.clip(np.digitize(e, EE) - 1, 0, len(EM) - 1); H0 = np.bincount(i * 9 + np.minimum((psi / 10).astype(int), 8), w, minlength=len(EM) * 9).reshape(len(EM), 9); J = {}

    def row(nm, s_, q, H=None, pb=PB):
        o = []
        for j in range(len(pb) - 1):
            m = (s_ >= pb[j]) & (s_ < pb[j + 1]) & np.isfinite(q); N = np.histogram(ang(q[m]), PE)[0].astype(float); h = H0 if H is None else H[j]; o.append([*one_alpha(N, h), *one_alpha(N, h, q[m]), int(m.sum())])
        J[nm] = np.round(o, 3).tolist(); print("%-58s" % nm, "  ".join("%.2f +- %.2f (mean cos2psi %.2f +- %.2f; %d)" % tuple(x) for x in o), flush=True)
    B = dict(np.load(os.path.join(OUT, "eb.npz"))); m = (B["R_chance_align"] < .1) & (B["sep_AU"] > 300) & (B["sep_AU"] < 31623); g, c = E.DD.eb_pairs(B, m); s_ = c["sep_kAU"]; dm = np.hypot(g["pmra1"] - g["pmra2"], g["pmdec1"] - g["pmdec2"]); snr = dm / np.sqrt(sum(g["pm%s_error%s" % (x, n)] ** 2 for x in ("ra", "dec") for n in "12") / 2); MS, d, rel = g["ms"], c["d_pc"], g["R_chance_align"]
    full = np.r_[10 ** -.5, 1, PB[1:]] ; print("published: 1.30 +- .055 (1 to 3.2), 1.32 +- .085 (3.2 to 10), 1.17 +- .145 (10 to 32); first bin below starts at 1 kAU for the DR3 catalogue, at 2 for our own pairs")
    pb1 = np.r_[1, PB[1:]]
    for k in (0, 3, 5):
        row("DR3 catalogue, all, motion over error > %d" % k, s_[snr > k], c["q_plain"][snr > k], pb=pb1)
    for lim in (200, 500):
        for k in (0, 3, 5):
            m = MS & (snr > k) & (d < lim); row("  main sequence, under %d pc, motion over error > %d" % (lim, k), s_[m], c["q_plain"][m], pb=pb1)
    m = MS & (d < 500) & (rel < .01) & (np.maximum(g["ruwe1"], g["ruwe2"]) < 1.4); row("  the same, chance < 0.01, RUWE < 1.4, no cut on motion", s_[m], c["q_plain"][m], pb=pb1); m &= snr > 5; row("  the same, motion over error > 5", s_[m], c["q_plain"][m], pb=pb1)
    cat = lambda k: np.concatenate([real(s)[k] for s in "UR"]); so = cat("sep_kAU")
    for k in (0, 3, 5):
        x = cat("snr3") > k; row("our pairs, DR3 motions, plain, no noise model, over error > %d" % k, so[x], cat("q3_plain")[x])
    row("our pairs, DR4 motions, plain, no noise model", so, cat("q_plain")); row("our pairs, DR4, vector, no noise model", so, cat("q")); HH = []
    for j in range(3):
        T = 0
        for s in "UR":
            L = store("N", s); m = (real(s)["sep_kAU"] >= PB[j]) & (real(s)["sep_kAU"] < PB[j + 1]); ii = np.clip(np.digitize(L["e"][:, m].ravel(), EE) - 1, 0, len(EM) - 1); T = T + np.bincount(ii * 9 + np.minimum((L["psi"][:, m].ravel() / 10).astype(int), 8), minlength=len(EM) * 9).reshape(len(EM), 9)
        HH.append(T)
    row("our pairs, DR4, vector, noise, cuts and hidden stars", so, cat("q"), HH); f = real("F"); row("fresh pairs, vector, no noise model", f["sep_kAU"], f["q"], pb=pb1)
    json.dump(J, open(os.path.join(E.DD.HERE, "wbm4_recipe.json"), "w"), indent=1)


# ------------------------------------------------------------------ parts 4a, 4b, 5
def sky(x):
    s, var, k, v, at, c, r, foots = x; rng = np.random.default_rng([41, k, len(real(s)["sep_kAU"])]); i = pick(s, np.clip(curve_of(s, v, at), -.5, 3.5), var, rng, c, r); L = store(var, s); j = np.arange(len(i)); return X.gammas(L["gN"][i, j].astype(float), L["vt"][i, j].astype(float), 4, foots)


def chain(D, start, C, n=6000, seed=1):
    """draws of the four corners and the two extra shares in each range of separation"""
    rng = np.random.default_rng(seed); f = lambda x: D.m2(D.curve(x[:4]), x[4:7][D.g], x[7:10][D.g]) + (((x[:4] - 1) / 1.5) ** 2).sum(); bad = lambda x: (x[4:] < 0).any() or (x[4:7] > .6).any() or (x[7:] > .35).any() or (x[:4] < -.5).any() or (x[:4] > 4).any(); x = np.r_[start, np.full(6, .01)]; y = f(x); S = np.r_[np.sqrt(np.diag(C)) * 1.3, np.full(3, .03), np.full(3, .015)]; out = []
    for t in range(n * 10):
        p = x + S * rng.standard_normal(10) * .35
        if not bad(p):
            z = f(p)
            if np.log(rng.random()) < (y - z) / 2:
                x, y = p, z
        if t % 10 == 0 and t > n * 2:
            out.append(x)
    return np.array(out)


def speeds(nproc):
    import read_wbm2 as V
    E.H.models(); A = json.load(open(os.path.join(E.DD.HERE, "wbm4_angles.json"))); J = {"alpha read with boosted orbits": {}}; NS = 64; Z = np.load(os.path.join(E.SHARED, "pairs.npz")); G = {}
    for s in "UR":
        G[s] = X.gammas(*W.arr({k: Z["%s_main|%s" % (s, k)] for k in W.COLS}), 32)
    shp = {}
    for v in ("IN", "Icanonical", "Ialt"):
        D = sets(OWN, v); x, C, b = free(D); shp[v] = (x, C); J["alpha read with boosted orbits"][v] = dict(corners=x.round(3).tolist(), err=np.sqrt(np.diag(C)).round(3).tolist(), fit=round(b, 1)); print("real angles read with orbits", v, show(x, C), " -2 ln L %.1f" % b, flush=True)
        if v != "IN":                                                    # 4a: boosted pairs with our shapes, read with Newton's orbits
            T = Data([(1e5 * pred(template(v, s), np.interp(lnsub(s), CORNER, OURS)), template("IN", s), lnsub(s)) for s in OWN]); y = free(T)[0]; J["4a " + v] = (y - OURS).round(3).tolist(); print("   boosted pairs with", OURS, "look to Newton's orbits like", y.round(2), flush=True)
    O2 = json.load(open(os.path.join(E.DD.HERE, "../../closure_2026_12_23/WBM2_every_repair_at_once/wbm2_shapes.json")))["all"]; own = (np.array(A["own"]["corners"]), np.array(A["own"]["cov"])); joined = (np.array(A["own and fresh"]["corners"]), np.array(A["own and fresh"]["cov"])); frs = (np.array(A["fresh"]["corners"]), np.array(A["fresh"]["cov"])); D = sets(OWN); ch = chain(D, *own); zs = np.random.default_rng(31).standard_normal((NS, 5)); g_ = lambda q: [q[0] + np.linalg.cholesky(q[1]) @ zs[k][:4] for k in range(NS)]
    J["freed law"] = dict(mean=ch.mean(0).round(3).tolist(), err=ch.std(0).round(3).tolist()); print("freed law, 4 corners, circular shares, very eccentric shares:", ch.mean(0).round(3), "+-", ch.std(0).round(3)); pick_ = ch[np.random.default_rng(5).integers(0, len(ch), NS)]
    pubd = [PUBV + PUBE * np.r_[zs[k][0], zs[k][0], zs[k][1:3]] for k in range(NS)]; sb = {f: g_(shp["I" + f]) for f in FOOTS}
    ROWS = {"ours (WBM2)": dict(v=g_((np.array(O2["corners"]), np.array(O2["cov"])))), "refit, full angle": dict(v=g_(own)), "own and fresh joined": dict(v=g_(joined)), "fresh alone": dict(v=g_(frs)), "freed law of e": dict(v=list(pick_[:, :4]), ex=pick_[:, 4:]), "published": dict(v=pubd, at=PUBN),
            "boosted orbits integrated, same shapes": dict(v=g_(own), kind="I"), "boosted orbits integrated, shapes read with them": dict(v=g_(shp["IN"]), vb=sb, kind="I")}
    with mp.get_context("fork").Pool(nproc) as P:
        for nm, R in ROWS.items():
            jobs = []; at = R.get("at", CORNER); kd = R.get("kind", "B"); newt = "IN" if kd == "I" else "N"
            for s in "UR":
                g = np.clip(np.digitize(np.log(real(s)["sep_kAU"]), GROUP) - 1, 0, 2)
                for k in range(NS):
                    ex = (R["ex"][k][:3][g], R["ex"][k][3:][g]) if "ex" in R else (None, None); jobs.append((s, newt, k, R["v"][k], at, *ex, FOOTS))
                    for f in FOOTS:
                        jobs.append((s, kd + f, k, R["vb"][f][k] if "vb" in R else R["v"][k], at, *ex, (f,)))
            r = P.map(sky, jobs, chunksize=4); S = {}
            for j, y in zip(jobs, r):
                for f in y:
                    S.setdefault((j[0], "N" if j[1] == newt else "B", f), []).append(y[f][0])
            o = {}
            for f in FOOTS:
                for ss, t in (("UR", "together"), ("U", "near"), ("R", "far")):
                    q = [V.joint({s: G[s][f][0] for s in ss}, {s: np.array(S[s, h, f]) for s in ss}, f, ss) for h in "NB"]; gap = q[0][0] - q[1][0]; o[f + " " + t] = dict(share=round(q[0][0] / gap, 3), err=round(q[0][1] / gap, 3), zN=round(q[0][0] / q[0][1], 2), zB=round(q[1][0] / q[1][1], 2))
            o["word"] = V.word({f: o[f + " together"] for f in FOOTS}); o["skies"] = {"%s %s %s" % k: round(float(np.mean(v)), 4) for k, v in S.items()}; J[nm] = o; print("%-50s %-18s" % (nm, o["word"]), "  ".join("%s %.2f +- %.2f" % (k, o[k]["share"], o[k]["err"]) for k in o if k.split()[-1] in ("together", "near", "far")), "\n      skies", o["skies"], flush=True)
    json.dump(J, open(os.path.join(E.DD.HERE, "wbm4_speeds.json"), "w"), indent=1)


if __name__ == "__main__":
    {"known": known, "angles": angles, "recipe": recipe}[sys.argv[1]]() if sys.argv[1] != "speeds" else speeds(int(sys.argv[2]))
