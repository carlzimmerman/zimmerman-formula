"""WLS1 common part: light over the law's by ring, for sets of lenses, with the light of the galaxies round them taken off. Everything after the per-lens sums works on sums per patch of sky, class and ring. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing"""
import os, sys; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "LSP1_light_against_spin"))
import lsp1_grade as G1; from lsp1_grade import *; SW = os.path.join(E_, "wls1"); H = os.path.dirname(os.path.abspath(__file__)); import pickle
NEAR, OUT, NPT = (2, 7), (7, 10), 40; CUTS = np.array([50., 75, 100, 125, 150, 175, 200, 250, 300, 400, 500, 700, 1000, 2000])      # rings 45 to 300 and 300 to 1000 kpc; patches of sky per survey; where the law's extra mass may end
SETS = {"new, alone": lambda d: d.lone & ~d.old, "old, alone": lambda d: d.lone & d.old, "new, not alone": lambda d: ~d.lone & ~d.old, "old, not alone": lambda d: ~d.lone & d.old}
def lawcut(lm, foot, c):
    """the law's light with its extra mass ended at c kpc, ring means; WFI7's routine is right only for rings inside the end, so outside it the whole mass over the area is used"""
    lg = np.arange(7.5, 12.61, .05); a0 = A0K[foot]; M = 10 ** lg; m = M * (1 + np.sqrt(1 + 4 * a0 * c * c / (GK * M))) / 2; t = np.log(ring(np.array([np.where(RM > c, b / (np.pi * RM ** 2) / 1e6, law(a, foot, RM, c)) for a, b in zip(M, m)]))); x = np.clip((np.asarray(lm) - lg[0]) / .05, 0, len(lg) - 1.001); i = x.astype(int); f = (x - i)[:, None]; return np.exp((1 - f) * t[i] + f * t[i + 1])
class Field(Lenses):
    def __init__(F, reps=(("main", range(4), True), ("far", (2, 3), True), ("near", (0, 1), True), ("norep", range(4), False)), forecasts=True):
        F.what = "field"; F.d = d = pd.read_pickle(SW + "/all.pkl"); F.lm, F.cl, F.ra, F.z = d.lm.values, d.cl.values, d.ra.values, d.z.values; F.set = np.zeros(len(d), int)
        for i, f in enumerate(SETS.values()): F.set[f(d).values] = i
        F.raw = {}; F.Q = {}
        for sk in SKY:
            f = [np.load(q) for q in sorted(glob.glob(os.path.join(SW, f"field_{sk}_*_*.npz")))]; I = np.concatenate([q["I"] for q in f]); o = np.argsort(I); O, R = np.concatenate([q["O"] for q in f], 1)[:, o], np.concatenate([q["R"] for q in f], 2)[:, :, o]; I = I[o]; F.raw[sk] = I, O, R; z = F.z[I]; ra = N.con(F.ra[I]); u = F.cl[I] + 6 * F.set[I]
            if sk == "dec_": rs = [R[i] for i in (0, 1)]; O2 = N.repair(O, R, z, u, N.hidden(O, R, z, np.where(F.cl[I] == 0, 0, 1)))[0]
            for tag, bins, rep in reps:
                if sk == "kids": k = np.interp(z, KC["GR"], KC["cal"])[:, None, None]; o, r = O[0][:, :3].astype(float), R[:, 0][:, :, :3].sum(0); o[:, :2] *= k; r[:, :2] *= k
                else: o, r = W21.join(O2 if rep else O, z, ra, bins=bins, dz=.15)[:, :3], sum(W21.join(x, z, ra, bins=bins, dz=.15) for x in rs)[:, :3]
                F.Q[tag, sk] = I, o, r
        e = np.zeros((len(d), NR))
        for q in glob.glob(SW + "/around_*_*.npz"): v = np.load(q); e[v["I"]] = v["e"]
        F.E = e
        if forecasts: F.fore(); F.edges()
    def edges(F):
        """per lens: the law's light by spin with its extra mass ended at each c; ordinary halos that give the spin, ended as simulated halos are (Kernel, tau 2.6)"""
        s = F.s
        for ft in FT:
            m = lawmass(s, ft)
            for c in CUTS: F.T[f"law {ft} {c:.0f}"] = F.spread(lawcut(m, ft, c))
        lh, _, _ = spinhalo(s); M = 10 ** lh; c = cmr(M); r2 = (M / (4 / 3 * np.pi * 200 * 136.)) ** (1 / 3); K = pickle.load(open(S + "/kernel.pkl", "rb")); mu = lambda x: np.log(1 + x) - x / (1 + x); star = ring((1 / (np.pi * RM ** 2) / 1e6)[None])[0]; F.T["halo by spin, ended"] = F.spread(ring(K(M * mu(1.3 * c) / mu(c), 1.3 * r2, 1.3 * c, np.full(len(M), 1.))) + 10 ** s.mb.values[:, None] * star)
    def sums(F, names, tag="main", comp=0, cut=None, skies=SKY):
        """[patch, set, class, ring, k] with k = weight, shear, weight x around, shear x around, weight x around^2, random shear, random weight, weight x each forecast"""
        o = []
        for sk in skies:
            I, O, R = F.Q[tag, sk]; ra = F.ra[I] if sk == "kids" else N.con(F.ra[I]); p = np.clip(np.searchsorted(np.quantile(ra, np.linspace(0, 1, NPT + 1)[1:-1]), ra), 0, NPT - 1); g = p * 24 + F.set[I] * 6 + F.cl[I]; k = np.ones(len(I), bool) if cut is None else cut[I]; w, x, e = O[:, 2], O[:, comp], F.E[I]; f = [w, x, w * e, x * e, w * e * e, R[:, comp], R[:, 2]] + [w * F.T[n][I] for n in names]; g = g[k]
            o.append(np.stack([np.stack([np.bincount(g, y[k, r], NPT * 24) for r in range(NR)], -1) for y in f], -1).reshape(NPT, 4, 6, NR, len(f)))
        return np.concatenate(o)
    def tm(F): return np.array([lawlight(np.array([F.lm[F.cl == i].mean() + .35]), "canonical")[0] for i in range(6)])      # weights only
def bfit(B, sets=(0, 1), rg=(3, NR), cl=range(6)):
    """how much light the galaxies round a lens bend, per unit of what their halos should: from lenses of one class, set and ring that differ only in their surroundings, so that the lens's own light drops out"""
    b = B[:, list(sets)][:, :, list(cl)][:, :, :, slice(*rg)]; W, X, WE, XE, WEE, R0, R2 = (b[..., i] for i in range(7)); y = R0 / np.maximum(R2, 1e-9); n = (XE - WE * y) - WE / np.maximum(W, 1e-9) * (X - W * y); d = WEE - WE ** 2 / np.maximum(W, 1e-9); return n.sum() / d.sum()
def heights(B, m, sets, b, k, cl, rgs):
    """light less b times the light from around, over forecast k, in each range of rings"""
    A = B[:, list(sets)][:, :, list(cl)]; W, X, WE, R0, R2, WT = (A[..., i] for i in (0, 1, 2, 5, 6, 7 + k)); y = X - W * R0 / np.maximum(R2, 1e-9) - b * WE; mm = m[list(cl)][None, None]; return np.array([(mm * y)[..., slice(*r)].sum() / (mm * WT)[..., slice(*r)].sum() for r in rgs])
def jack(f, B):
    """f(sums over patches) with every patch left out once: value, error, covariance"""
    t = B.sum(0, keepdims=True); v = np.atleast_1d(f(t)); q = np.array([np.atleast_1d(f(t - B[i:i + 1])) for i in range(len(B))]); q -= q.mean(0); n = len(B); c = (n - 1) / n * q.T @ q; return v, np.sqrt(np.diag(c)), c
