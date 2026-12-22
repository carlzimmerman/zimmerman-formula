"""ENV2 second program: the ratio R. Signal of a part of the lenses over the signal of all of them, both weighted to one distribution of star mass and real redshift inside each gate mass bin,
random points taken off with the same weights, rings and mass bins joined with inverse-variance weights of the ring-by-ring ratios (template T = a smooth curve through the own stack of the WHOLE list V8,
fixed before any split; the ratio N/A of one ring has variance sigma^2/T^2, so R = sum T N/sigma^2 / sum T A/sigma^2, which has no bias from noisy denominators). Errors: 50 sky patches redrawn 300 times."""
from lib2 import *
c = catalogue(); s_ = np.load(os.path.join(C, "sel.npz")); row = s_["row"]; pt = s_["pt"]; NP = len(s_["cen"]); BOOT = np.array([np.bincount(np.random.default_rng(900 + k).integers(0, NP, NP), minlength=NP) for k in range(300)]).astype("f8")
def per(job, n=1): o = np.zeros((len(row), 15, 4), "f8"); [o.__setitem__(slice(i, None, n), np.load(os.path.join(C, f"{job}_{i}of{n}.npy"))) for i in range(n)]; return o
def v8(): q = [np.load(os.path.join(C, f"V8_{i}.npz")) for i in (0, 1)]; o = sum(x["o"] for x in q); return o[:, :, 0] / o[:, :, 2], o[:, :, 1] / o[:, :, 2], np.sqrt(o[:, :, 3]) / o[:, :, 2], sum(x["n"] for x in q)
def template():
    d, _, e, _ = v8(); x = np.log10(RC); u = RC > 0.05; return np.array([10 ** np.polyval(np.polyfit(x[u], np.log10(np.maximum(d[b][u], .05)), 2, w=(d[b] / e[b])[u]), x) for b in range(4)])
def cells(b, lm, z, sel, nz=5, nm=4):
    """cells of equal numbers: redshift fifths, and star mass quarters inside them, per mass bin; -1 outside sel"""
    o = np.full(len(b), -1); k = 0
    for x in range(4):
        i = np.where(sel & (b == x))[0]
        if not len(i): k += nz * nm; continue
        zc = np.argsort(np.argsort(z[i])) * nz // len(i)
        for y in range(nz):
            j = i[zc == y]
            if len(j): o[j] = k + np.argsort(np.argsort(lm[j])) * nm // len(j)
            k += nm
    return o
class Split:
    def __init__(s, D, Rn, b, cell, N, T, use=(0, 1, 2, 3), rand=True, comp=0, plain=False, iw=None):
        """D, Rn: per-lens sums of lenses and of their random points; N: True for the part (among cell >= 0)"""
        a = cell >= 0; nc = cell.max() + 1; iw = np.ones(len(b)) if iw is None else iw; nA = np.bincount(cell[a], weights=iw[a], minlength=nc); nN = np.bincount(cell[a & N], weights=iw[a & N], minlength=nc); ok = a & (nN[np.maximum(cell, 0)] > 0); s.lost = int((a & ~ok).sum()); f = np.where(nN > 0, nA / np.maximum(nN, 1e-9), 0)
        s.nA, s.nN = int(ok.sum()), int((ok & N).sum()); w = np.zeros(len(b)); w[ok & N] = (f[cell] * iw)[ok & N]; s.plain = plain; s.T = T; s.use = list(use); g = np.maximum(b, 0) * NP + pt
        def sums(X, m, u): i = np.where(m)[0]; o = np.zeros((4 * NP, 15, 2)); np.add.at(o, g[i], np.stack([X[i][:, :, comp], X[i][:, :, 2]], -1) * u[i][:, None, None]); return o.reshape(4, NP, 15, 2)
        one = iw; s.A, s.N = sums(D, ok, one), sums(D, ok & N, w); s.rA, s.rN = (sums(Rn, ok, one), sums(Rn, ok & N, w)) if rand else (None, None); v = np.array([D[ok & (b == x)][:, :, 3].sum(0) for x in range(4)]); d_ = s.A[..., 1].sum(1); s.sig = np.where(v > 0, np.sqrt(v) / np.where(v > 0, d_, 1), np.inf)
        s.effN = [float(w[ok & (b == x)].sum() ** 2 / max((w[ok & (b == x)] ** 2).sum(), 1e-9)) for x in range(4)]
    def prof(s, S, R, m):
        q = np.einsum("p,bprk->brk", m, S); o = q[..., 0] / np.where(q[..., 1] > 0, q[..., 1], np.inf)
        if R is not None: r = np.einsum("p,bprk->brk", m, R); o = o - r[..., 0] / np.where(r[..., 1] > 0, r[..., 1], np.inf)
        return o
    def join(s, A, N, rg, use=None):
        i = np.ix_(use or s.use, RI[rg]); W = (1 if s.plain else s.T[i]) / s.sig[i] ** 2; U = (W * (s.T[i])).sum(); return (W * N[i]).sum() / (W * A[i]).sum(), (W * A[i]).sum() / U, (W * N[i]).sum() / U
    def run(s, use=None, boot=True):
        """{range: (R, error, level of all, its error, level of the part, its error, part minus all, its error)}; levels are in units of the template"""
        o = np.ones(NP); A, N = s.prof(s.A, s.rA, o), s.prof(s.N, s.rN, o); out = {}; P = [(s.prof(s.A, s.rA, m), s.prof(s.N, s.rN, m)) for m in BOOT] if boot else []
        for k in RNG: v = s.join(A, N, k, use); q = np.array([s.join(*p, k, use) for p in P]) if boot else np.zeros((2, 3)); e = q.std(0, ddof=1); out[k] = (v[0], e[0], v[1], e[1], v[2], e[2], v[2] - v[1], (q[:, 2] - q[:, 1]).std(ddof=1))
        s.pA, s.pN = A, N
        if boot: s.eA, s.eN = np.std([p[0] for p in P], 0), np.std([p[1] for p in P], 0)
        return out
def word(R, e, all_=9., eall=1.):
    """the frozen words; where the signal of ALL is not 3 errors from zero the ratio has no meaning: CANNOT TELL (chosen before any real split)"""
    if not all_ >= 3 * eall: return "CANNOT TELL"
    return ("LOWER" if R < 1 else "HIGHER") if abs(R - 1) >= 2 * e else "SAME" if e <= 0.10 else "CANNOT TELL"
