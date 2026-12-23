"""LDR3 one line through all sizes: ln(need / held) = a + b (log star mass - 11), fitted at once to every pair (30 to 300 kpc, 2000 km/s) of a sample, each host counting once, over a flat floor with its own share in 4 rings x 3 star masses. The law on what a galaxy holds: b = 0. The same fit is made on simulated halos. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from ldr3_core import *; from ldr3_fit import simset
RR = np.array([30., 75., 150., 220., 300.]); MC = np.array([10.9, 11.2]); GA, GB = np.linspace(-1.8, 1.2, 31), np.linspace(-2.5, 4.5, 29); GM = np.linspace(10., 14.2, 43); ZERR = dict(A=14., B=14., C=21., D=20., E=20.); WW = 2000.
PW, GAS, MINM = False, .9, 0.
ROW = {"main": {}, "each pair once": dict(PW=True), "30 to 200 kpc": dict(RR=np.array([30., 75., 130., 200.])), "75 to 300 kpc": dict(RR=np.array([75., 150., 220., 300.])), "no hot gas": dict(GAS=0.), "gas as measured 0.45": dict(GAS=.45), "gas rising 0.3 to 1.5": dict(GAS=(.9, 1.2)), "from 10.6 up": dict(MINM=10.6), "lone by 0.7 dex": {}}
def setrow(r): globals().update(ROW[r]); return "" if r == "main" else "_" + r.replace(" ", "_")
_T = {}
def table(npf, foot, key): return _T.setdefault((key, foot), np.array([slos(a_law(10 ** m, 0., A0[foot]), npf, 0.) for m in GM]))
def width(lnM, R, T):
    """the law's speed width for masses and radii, by a straight line in both logs"""
    y = np.log(T); lx = np.log(SX); u = np.clip((lnM / LN10 - GM[0]) / (GM[1] - GM[0]), 0, len(GM) - 1.001); i = u.astype(int); u = u - i; l = np.log(R); j = np.clip(np.searchsorted(lx, l, side="right") - 1, 0, len(lx) - 2); v = (l - lx[j]) / (lx[j + 1] - lx[j]); return np.exp((1 - u) * ((1 - v) * y[i, j] + v * y[i, j + 1]) + u * ((1 - v) * y[i + 1, j] + v * y[i + 1, j + 1]))
def places(S, w):
    """how the companions lie in radius, floor taken off ring by ring (LDR1's step)"""
    V = Vh(S["lm"][S["i"]], "canonical"); r = np.clip(np.searchsorted(ED, S["R"], side="right") - 1, 0, 9); n = np.zeros(10)
    for t in range(10):
        u = r == t
        if u.sum() > 20: n[t] = w[u].sum() * (1 - fit(S["dv"][u] / V[u], V[u], WW, w[None, u], np.zeros(u.sum(), int), 1)[1][0, 0])
    return nprof(n, ED)
def weights(S):
    """each host once; simulated hosts by the share of placings in which they count, repeated pairs merged by 'c'"""
    c = S.get("c", np.ones(len(S["i"]))); t = np.bincount(S["i"], c, len(S["lm"])); return c if PW else c / t[S["i"]] * (S["hw"][S["i"]] if "hw" in S else 1.)
def cells(S, use): i = S["i"]; n = len(RR) - 1; k = (S["R"] < RR[-1]) & (S["R"] >= RR[0]) & (S["lm"][i] >= max(EB[use[0]], MINM)) & S["ok"][i] & (np.abs(S["dv"]) < WW); return k, (np.searchsorted(MC, S["lm"][i], side="right") * n + np.clip(np.searchsorted(RR, S["R"], side="right") - 1, 0, n - 1))
def surface(S, LH, foot, nm, M, npf, key):
    """log-likelihood on the grid (draws, a, b); M: host multiplicities in rows"""
    k, ce = cells(S, USE[nm]); i, R, dv, ce = S["i"][k], S["R"][k].astype(float), S["dv"][k].astype(float), ce[k]; T = table(npf, foot, key); base = S["lm"][i] * LN10 + LH[i]; x = S["lm"][i] - 11.; w = weights(S)[k][None] * M[:, i]; w = w * (len(i) / w.sum(1, keepdims=True)) if "c" not in S else w * (1000. / w.sum(1, keepdims=True)); L = np.zeros((len(M), len(GA) * len(GB)))
    from math import pi
    g = np.empty((len(i), len(GA) * len(GB)), np.float32)
    for m, (a, b) in enumerate((a, b) for a in GA for b in GB): s = np.sqrt(width(base + a + b * x, R, T) ** 2 + ZERR[nm] ** 2); g[:, m] = np.exp(-.5 * (dv / s) ** 2) / (s * np.sqrt(2 * pi)) / erf(WW / (s * 2 ** .5)) * 2 * WW - 1
    for q in np.unique(ce):
        u = ce == q; G_ = g[u]; W_ = w[:, u].astype(np.float32)
        for d in range(len(M)):
            lo, hi = np.zeros(G_.shape[1], np.float32) + 1e-4, np.ones(G_.shape[1], np.float32) - 1e-4       # share of companions
            for _ in range(13): f = .5 * (lo + hi); p = (W_[d][:, None] * G_ / (1 + f * G_)).sum(0) > 0; lo, hi = np.where(p, f, lo), np.where(p, hi, f)
            L[d] += (W_[d][:, None] * np.log1p(.5 * (lo + hi) * G_)).sum(0)
    return L.reshape(len(M), len(GA), len(GB))
def peak(L):
    """a, b at the top and the matrix of second derivatives, by a paraboloid through the points within 2.5 of the top"""
    o = []
    for l in L:
        i, j = np.unravel_index(l.argmax(), l.shape); d = 2.5
        while True:
            u = (l > l.max() - d) & (np.abs(np.arange(len(GA))[:, None] - i) < 9) & (np.abs(np.arange(len(GB))[None] - j) < 9)
            if u.sum() >= 12: break
            d *= 1.5
        a, b = np.meshgrid(GA, GB, indexing="ij"); x, y = a[u] - GA[i], b[u] - GB[j]; c = np.linalg.lstsq(np.c_[np.ones(len(x)), x, y, x * x, x * y, y * y], l[u], rcond=None)[0]; H = np.array([[2 * c[3], c[4]], [c[4], 2 * c[5]]]); t = -np.linalg.solve(H, c[1:3]) if np.linalg.det(H) > 0 and c[3] < 0 else np.zeros(2); t = np.clip(t, [-.3, -.75], [.3, .75]); o.append([GA[i] + t[0], GB[j] + t[1]])
    return np.array(o)
def multi(S, nb, seed=5):
    H = np.unique(S["i"]); rng = np.random.default_rng(seed); M = np.zeros((nb + 1, len(S["lm"]))); M[0, H] = 1
    for b in range(nb): M[b + 1] = np.bincount(H[rng.integers(0, len(H), len(H))], minlength=len(S["lm"]))
    return M
def line3(S, LH, foot, nm, nb=0, key=None, seed=5):
    """a, b: value and redraws"""
    npf = places(S, weights(S)); return peak(surface(S, LH, foot, nm, multi(S, nb, seed), npf, key or id(S)))
def simlone(nm, no=0., area=AREA3, cut=-11.):
    """the simulated sample with repeated pairs merged"""
    S = simset(nm, no, area, cut); k = S["i"].astype(np.int64) * 10 ** 7 + np.round(S["R"] * 1e4).astype(np.int64) % 10 ** 7; _, f, c = np.unique(k, return_index=True, return_counts=True); [S.__setitem__(n, S[n][f]) for n in ("i", "R", "dv", "dl")]; S["c"] = c.astype(float); return ready(S)
def simheld(R, S, foot):
    """held baryons of simulated hosts: the real hosts' as a smooth function of star mass"""
    L = heldln(R, foot, g=GAS, nb=0)[0]; k = R["has"]; p = np.polyfit(R["lm"][k] - 11., L[k], 2); return np.polyval(p, S["lm"] - 11.)
if __name__ == "__main__":
    nm, no = sys.argv[1], float(sys.argv[2]); ar = sys.argv[3] if len(sys.argv) > 3 else AREA3; cut = float(sys.argv[4]) if len(sys.argv) > 4 else -11.; tag = setrow(sys.argv[5].replace("_", " ")) if len(sys.argv) > 5 else ""; assert (ISO == 1.) == ("0.7 dex" not in " ".join(sys.argv).replace("_", " ")); R = real(nm); S = simlone(nm, no, ar, cut); o = {}
    for f in FT: o[f] = line3(S, simheld(R, S, f), f, nm, nb=16, key=f"{nm}{no}{ar}{cut}").tolist()
    json.dump(o, open(os.path.join(T3, f"line_sim_{nm}_{no:g}_{ar}_{cut:g}{tag}.json"), "w")); print(nm, no, ar, cut, tag, "pairs", len(S["i"]), " ".join(f"[{f}] a {o[f][0][0]:+.2f} +- {np.std(np.array(o[f])[1:, 0]):.2f} b {o[f][0][1]:+.2f} +- {np.std(np.array(o[f])[1:, 1]):.2f}" for f in FT), flush=True)
