"""CNL1 engine: baryons that the law needs for the speeds of companions, for a group of hosts of about equal star mass, by one likelihood over all pairs (30 to 300 kpc): the law's own width at each pair's distance (Jeans step of RBS1, companions' measured number profile), over a flat floor with its own share in four rings. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing"""
from cnl1_lib import *; sys.path.insert(0, os.path.join(os.path.dirname(HC), "RBS1_red_blue_satellite_speeds")); import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): from rbs1_shape import slos, a_law, nprof, SX
from scipy.special import erf
RR4 = np.array([30., 75., 150., 220., 300.]); EDN = np.array([30., 50, 75, 100, 130, 165, 205, 250, 300]); LM = np.linspace(10., 15.0, 51); ZE = 20.; WW = 2000.
CELL = ((0, 0), (1, 1), (2, 2), (3, 4), (5, 7), (8, 99)); CN = ("0", "1", "2", "3-4", "5-7", "8+")
def profile_(R, w, share):
    """companions' number profile in space from ring counts, floor taken off"""
    k = np.clip(np.searchsorted(EDN, R, side="right") - 1, 0, 7); n = np.bincount(k, w, 8); a = np.diff(EDN ** 2); bg = share * w.sum() * a / a.sum(); return nprof(np.maximum(n - bg, .02 * n), EDN)
_T = {}; KIND = ["law"]                                              # "law": the law with no edge. "form": form B with its adopted rule 6 (the law inside the third caustic, the rest of the share beyond). "ref": the reference layout, 5.41 times the baryons in an ordinary halo's shape
def formacc(foot, kind):
    """pull (m/s^2) at RR for log baryon masses LM, z 0.1, from RGE1's layouts"""
    from rbs1_shape import RR, G, MS, KPC; p = os.path.join(XC, f"form_{foot}_{kind}.npz")
    if not os.path.exists(p):
        sys.path.insert(0, os.path.join(RP_, "closure_2026_11_29", "RGE1_euclid_lens_rows_adopted_rule")); import rge1_layout as L; o = []
        for m in LM: Y = L.layout(foot, float(m), .1) if kind == "form" else L.reference(foot, float(m), .1); x = RR * 3.0857e19 / Y["rM"]; c = np.asarray((Y["M3"] if kind == "form" else Y["C"])(np.minimum(x, Y["xta"])), float); o.append(G * MS * 10 ** m * (1 + c) / (RR * KPC) ** 2)
        np.savez(p, a=np.array(o))
    return np.load(p)["a"]
def table(npf, foot, beta=0.):
    k = (KIND[0], tuple(np.round(npf, 4)), foot, beta)
    if k not in _T: A = [a_law(10 ** m, 0., A0[foot]) for m in LM] if KIND[0] == "law" else formacc(foot, KIND[0]); _T[k] = np.array([slos(a, npf, beta) for a in A])
    return _T[k]
def solve(g, w, rk):
    """profile likelihood over the floor's share in each ring; g: signal over flat, [grid, pairs]; w [draws, pairs]"""
    L = np.zeros((len(w), len(g))); F = np.zeros((len(w), 4, len(g)))
    for r in range(4):
        q = rk == r
        if not q.any(): continue
        G = (g[:, q] - 1).astype("f4")
        for d in range(len(w)):
            W_ = w[d, q].astype("f4"); lo, hi = np.full(len(g), 1e-4, "f4"), np.full(len(g), 1 - 1e-4, "f4")
            for _ in range(14): f = .5 * (lo + hi); p = (W_ * G / (1 + f[:, None] * G)).sum(1) > 0; lo, hi = np.where(p, f, lo), np.where(p, hi, f)
            f = .5 * (lo + hi); L[d] += (W_ * np.log1p(f[:, None] * G)).sum(1); F[d, r] = f
    return L, F
def top(x, L):
    j = np.clip(L.argmax(1), 1, len(x) - 2); r = np.arange(len(L)); a, b, c = L[r, j - 1], L[r, j], L[r, j + 1]; return x[j] + np.clip(.5 * (a - c) / np.minimum(a - 2 * b + c, -1e-9), -1, 1) * (x[1] - x[0])
def draws(i, nb, seed, hw=None):
    """rows: all hosts once; hosts drawn again. Weight of each pair"""
    H, p = np.unique(i, return_inverse=True); g = np.random.default_rng(seed); M = np.ones((nb + 1, len(H)))
    for b in range(nb): M[b + 1] = np.bincount(g.integers(0, len(H), len(H)), minlength=len(H))
    return (M if hw is None else M * hw[H])[:, p]
def need(i, R, dv, lm, foot, nb=60, seed=11, hw=None, once=False, beta=0., rmin=30., rmax=300., ze=ZE, W=WW, npf=None):
    """ln (baryons needed / the host's DESI star mass): value and redraws; plain width in km/s; floor's share. i: host of each pair; lm: star mass of each pair's host"""
    if npf is None and (rmin, rmax) != (30., 300.): npf = need(i, R, dv, lm, "canonical", nb=0, seed=seed, hw=hw, once=once, W=W)["npf"]      # a row on part of the distances keeps the number profile of all of them (DEPARTURES D2)
    k = (R >= rmin) & (R < rmax) & (np.abs(dv) < W); i, R, dv, lm = i[k], R[k].astype(float), dv[k].astype(float), lm[k]; w = draws(i, nb, seed, hw)
    if once: _, p, n = np.unique(i, return_inverse=True, return_counts=True); w = w / n[p]
    w = w * (len(i) / w.sum(1, keepdims=True)); rk = np.clip(np.searchsorted(RR4, R, side="right") - 1, 0, 3); s = np.geomspace(50, 900, 60); gs = lambda sg: np.exp(-.5 * (dv / sg) ** 2) / (sg * np.sqrt(2 * np.pi)) / erf(W / (sg * 2 ** .5)) * 2 * W
    Ls, Fs = solve(gs(np.hypot(s, ze)[:, None]), w, rk); km = np.exp(top(np.log(s), Ls)); j = Ls[0].argmax(); fl = 1 - Fs[0, :, j]; share = float((fl * np.bincount(rk, w[0], 4)).sum() / w[0].sum()); npf = profile_(R, w[0], share) if npf is None else npf; T = table(npf, foot, beta); x = np.arange(-2., 5.6, .1); base = lm + 0.
    g = np.array([gs(np.hypot(np.exp(_w1(base + a / math.log(10), R, T)), ze)) for a in x]); L, F = solve(g, w, rk); return dict(q=top(x, L), kms=km, share=share, n=len(i), hosts=len(np.unique(i)), npf=npf, L=L[0], x=x)
def _w1(lM, R, T):
    """ln of the width at each pair's distance, for one log baryon mass per pair"""
    lx = np.log(SX); l = np.log(R); j = np.clip(np.searchsorted(lx, l, side="right") - 1, 0, len(lx) - 2); v = (l - lx[j]) / (lx[j + 1] - lx[j]); y = np.log(T); u = np.clip((lM - LM[0]) / (LM[1] - LM[0]), 0, len(LM) - 1.001); i = u.astype(int); u = u - i; f = lambda a, b: y[a, b]; return (1 - u) * ((1 - v) * f(i, j) + v * f(i, j + 1)) + u * ((1 - v) * f(i + 1, j) + v * f(i + 1, j + 1))
