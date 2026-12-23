#!/usr/bin/env python3
"""BRK1 step 3: the simulation's companions reweighted for braking f, orphans kept o, hosts' halos h times as heavy. Used by the forecast and, later, by the fit. Information only; adopts nothing."""
import os, sys, pickle; sys.dont_write_bytecode = True; import numpy as np; from scipy.ndimage import gaussian_filter
HERE = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(os.path.dirname(os.path.dirname(HERE)), "_external_data", "brk1"); LM = (12.25, 12.5, 13., 13.5, 14.); LX = np.log(np.array([.006, .012, .025, .05, .1, .2, .35, .6, 1.])); XR = np.array([.0, .08, .15, .25, .4, .6, .85, 1.3])
MB = np.array([10.6, 10.9, 11.2, 11.7]); ED = np.array([30, 60, 100, 150, 250, 500.]); AR = np.diff(ED ** 2) / (1000. ** 2 - 700. ** 2); SM = ("near", "far", "deep"); NC = 5
def table(tag=""):
    """ln N(f)/N(1) at mass ratio (peak mass over the host's halo now), 3-D distance over the halo's edge and host mass; lightly smoothed; first axis = worlds"""
    T, names = [], None
    for lM in LM:
        d = np.load(os.path.join(X, f"orb_{lM:.2f}{tag}.npz")); names = [str(a) for a in d["names"]]; w = d["w"]; N = np.array([np.histogram2d(np.log(d["xi"])[r > 0], r[r > 0] / float(d["Rv"]), (LX, XR), weights=w[r > 0])[0] for r in d["r"]]); n = np.array([gaussian_filter(a, .6, mode="nearest") for a in N]); T.append(np.log(np.maximum(n, 1e-6) / np.maximum(n[names.index("1.0|1.0")], 1e-6)))
    return names, np.clip(np.array(T).transpose(1, 0, 2, 3), -6, 6)
class Box:
    def __init__(s, which="um", tag="", floor=.006):
        s.P = pickle.load(open(os.path.join(X, f"pairs_{which}.pkl"), "rb")); s.names, s.T = table(tag); s.f = np.array([float(a.split("|")[0]) for a in s.names[:11]]); xm = .5 * (XR[1:] + XR[:-1]); lx = .5 * (LX[1:] + LX[:-1])
        for S in SM:
            p = s.P[S]; key = p["H"][:, 0] * p["nh"] + p["H"][:, 1]; o = np.argsort(key); p["k"] = o[np.searchsorted(key[o], p["a"].astype(int) * p["nh"] + p["I"])]; k = p["k"]; g = lambda v, c: np.clip(np.interp(v, c, np.arange(len(c))), 0, len(c) - 1)
            a, b, c = g(np.log10(np.maximum(p["M"][k], 1e11)), np.array(LM)), g(np.log(np.maximum(p["xi"], 1e-4)), lx), g(p["r3"] / p["Rv"][k], xm); i, j, l = [np.minimum(v.astype(int), n - 2) for v, n in ((a, len(LM)), (b, len(lx)), (c, len(xm)))]; q = [a - i, b - j, c - l]; W = 0
            for u in range(8): e = [(u >> v) & 1 for v in range(3)]; W = W + np.prod([q[v] if e[v] else 1 - q[v] for v in range(3)], 0) * s.T[:, i + e[0], j + e[1], l + e[2]]
            p["W"] = np.where(p["own"] & (p["xi"] > floor), W, 0.).astype("f4"); p["cl"] = np.digitize(p["lm"], MB) - 1
    fy = 1.                                                              # braking the model itself needs to repeat this simulation (known answer 1); f below is in units of it
    def lnw(s, S, f, stars=None): return s.raw(S, f * s.fy, stars) - (s.raw(S, s.fy) if s.fy != 1. else 0.)
    def raw(s, S, f, stars=None):
        p = s.P[S]["W"]
        if stars is not None: return p[s.names.index(stars)]
        if f <= 0: return p[0]
        x = np.interp(np.arcsinh(f / .1), np.arcsinh(s.f / .1), np.arange(11)); i = min(int(x), 9); return p[i] * (1 - x + i) + p[i + 1] * (x - i)
    def count(s, S, f=1., o=1., h=1., stars=None, hw=None):
        """net companions per host: host class, companion mass bin, ring. h: hosts reweighted at equal star mass so that their halos' mean ln mass moves by ln h"""
        p = s.P[S]; w = hw if hw is not None else s.tilt(S, h); W = w[p["k"]] * np.exp(s.lnw(S, f, stars)) * np.where(p["orph"], o, 1.) / .804; N = np.bincount(p["cl"][p["k"]] * NC * 6 + p["c"] * 6 + p["rg"], W, 3 * NC * 6).reshape(3, NC, 6); H = np.bincount(p["cl"], w, 3)
        return (N[..., :5] - N[..., 5:] * AR) / H[:, None, None]
    def tilt(s, S, h):
        p = s.P[S]
        if h == 1.: return np.ones(len(p["lm"]))
        key = round(float(h), 4); s.c = getattr(s, "c", {})
        if (S, key) not in s.c:
            b = np.digitize(p["lm"], np.arange(10.6, 11.71, .1)); y = np.log(p["M"]); w = np.ones(len(y))
            for i in np.unique(b):
                k = b == i; v = y[k] - np.median(y[k]); v = np.clip(v, -3, 3); lo, hi = -12., 12.
                for _ in range(40): t = (lo + hi) / 2; e = np.exp(t * (v - v.max() if t > 0 else v - v.min())); lo, hi = (t, hi) if np.average(v, weights=e) - v.mean() < np.log(h) else (lo, t)
                w[k] = e / e.mean()
            s.c[S, key] = w
        return s.c[S, key]
if __name__ == "__main__":
    B = Box(sys.argv[1] if len(sys.argv) > 1 else "um", sys.argv[2] if len(sys.argv) > 2 else ""); np.set_printoptions(precision=2, suppress=True, linewidth=170)
    for S in SM:
        n1 = B.count(S); print(f"\n{S}: hosts by class", np.bincount(B.P[S]["cl"]), "; net companions per host inside 30 to 250 kpc, companions' star mass 9.5-10-10.3-10.6-10.9-11.55, one row per host class")
        r = lambda n: n[..., :4].sum(-1); print("  simulation, f = 1:\n", r(n1)); print("  mean peak mass over the host's halo:\n", np.array([[B.P[S]["xi"][(B.P[S]["cl"][B.P[S]["k"]] == c) & (B.P[S]["c"] == b) & (B.P[S]["rg"] < 4) & B.P[S]["own"]].mean() if ((B.P[S]["cl"][B.P[S]["k"]] == c) & (B.P[S]["c"] == b) & B.P[S]["own"]).sum() > 5 else np.nan for b in range(NC)] for c in range(3)]))
        for f in (0., .2, .5, .7, 1.4, 2., 3., 5.5): print(f"  ln N({f}) / N(1):", " / ".join(str(a) for a in np.log(np.maximum(r(B.count(S, f)), 1e-9) / np.maximum(r(n1), 1e-9))))
        print("  no orphans:", " / ".join(str(a) for a in np.log(np.maximum(r(B.count(S, o=0.)), 1e-9) / r(n1)))); print("  halos 0.7:", " / ".join(str(a) for a in np.log(np.maximum(r(B.count(S, h=.7)), 1e-9) / r(n1))))
