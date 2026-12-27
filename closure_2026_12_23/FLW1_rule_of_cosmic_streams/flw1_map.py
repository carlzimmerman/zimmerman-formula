"""FLW1: stream maps under a rule 'drift goes as the pull to the power p'. Density, light weights and smoothing as in SND2's snd2_map.py (published strength 0.43 and outside flow). p = 1: ordinary gravity on large scales. p = 0.5: the law, g = sqrt(a0 gN), reaching everywhere.
For every p the pull field is the same kind of sum over the galaxies plus the outside pull; it is raised to the power p in size with its direction kept, made free of curl (as the law's own equation asks), and scaled so that its rms within 80 Mpc/h is that of p = 1. So only the SHAPE of the streams differs, never their overall size."""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "SND2_discs_on_tested_distances")); from snd2_map import *; from scipy import fft as F; HERE = os.path.dirname(os.path.abspath(__file__)); PF = os.path.join(TOP, "_external_data/flw1"); PS = (.25, .5, .75, 1., 1.25, 1.5); V0 = 300.
class Grid:
    def __init__(s, n=160, box=500., sm=4.):
        s.n, s.box, s.h = n, box, box / n; k = 2 * np.pi * np.fft.fftfreq(n, s.h); kz = 2 * np.pi * np.fft.rfftfreq(n, s.h); s.K = [q.astype(np.float32) for q in np.meshgrid(k, k, kz, indexing="ij", sparse=True)]; s.k2 = (s.K[0] ** 2 + s.K[1] ** 2 + s.K[2] ** 2).astype(np.float32); s.k2[0, 0, 0] = 1; s.S = np.exp(-.5 * s.k2 * sm ** 2); ax = (np.arange(n) + .5) * s.h - box / 2; s.ax = ax
        s.r2 = ax[:, None, None] ** 2 + ax[None, :, None] ** 2 + ax[None, None, :] ** 2; s.near = s.r2 < 80. ** 2
    def ij(s, X): return tuple(np.clip(((X + s.box / 2) / s.h).astype(int), 0, s.n - 1).T)
    def pull(s, d):
        """velocity of the linear rule at strength 1 from an overdensity"""
        dk = F.rfftn(d.astype(np.float32), workers=2) * s.S; dk[0, 0, 0] = 0; w = 1j * dk / s.k2 * 100; return np.stack([F.irfftn(q * w, s=d.shape, workers=2) for q in s.K]), F.irfftn(dk, s=d.shape, workers=2)
    def rule(s, W, p, project=True):
        if p == 1: return W
        a = np.sqrt((W ** 2).sum(0)) + 1e-3; U = W * (a / V0) ** (p - 1)
        if project:
            uk = [F.rfftn(u, workers=2) for u in U]; dv = sum(q * u for q, u in zip(s.K, uk)) / s.k2; m = [u[0, 0, 0] for u in uk]; out = []
            for q, m_ in zip(s.K, m): t = q * dv; t[0, 0, 0] = m_; out.append(F.irfftn(t, s=a.shape, workers=2))
            U = np.stack(out)
        return (U * np.sqrt((W[:, s.near] ** 2).sum(0).mean() / (U[:, s.near] ** 2).sum(0).mean())).astype(np.float32)
    def at(s, A, X): return map_coordinates(A, ((X + s.box / 2) / s.h - .5).T, order=1, mode="nearest")
    def radial(s, U, X, u): return sum(s.at(U[i], X) * u[:, i] for i in range(3))
class Sky:
    """galaxies of one sky; build(p) gives the settled map under rule p"""
    def __init__(s, u, cz, K, deep, comp, beta=BETA, vext=VEXT, R1=125., R2=200., fog=True, G=None):
        s.G = Grid() if G is None else G; s.u, s.K, s.deep, s.comp, s.beta, s.vext = u, K, deep, comp, beta, np.asarray(vext, float); s.cz = groups(u, cz) if fog else cz; g = s.G; ax = g.ax; X = np.stack(np.meshgrid(ax, ax, ax, indexing="ij"), -1).reshape(-1, 3); r = np.sqrt((X ** 2).sum(1)); lo = r < R2; dg = np.zeros(len(r), bool); dg[lo] = deep[cKDTree(u).query(X[lo] / np.maximum(r[lo], 1e-6)[:, None], workers=2)[1]]; s.ins = r < np.where(dg, R2, R1); s.Rm = np.where(deep, R2, R1); s.lim = np.where(deep, 12.5, 11.5)
    def density(s, r):
        M = s.K - 5 * np.log10(np.maximum(r, .5)) - 25; w = share(-19.) / share(np.minimum(s.lim - 5 * np.log10(np.maximum(r, .5)) - 25, -19.)); w = np.where(M < -19, w, 0) / s.comp * 10 ** (-.4 * (M - MS)); ok = (r < s.Rm) & (r > 1); rho = np.bincount(np.ravel_multi_index(s.G.ij(s.u[ok] * r[ok][:, None]), (s.G.n,) * 3), w[ok], s.G.n ** 3); return np.where(s.ins, rho / rho[s.ins].mean() - 1, 0).reshape((s.G.n,) * 3)
    def build(s, p, steps=9, r=None):
        g = s.G; r = np.maximum(s.cz / 100., 1.) if r is None else r
        for it in range(steps):
            f = min(1., (it + 1) / (steps - 3)); V, d = g.pull(s.density(r)); U = g.rule((s.beta * V + s.vext[:, None, None, None]).astype(np.float32), p); new = (s.cz - f * g.radial(U, s.u * r[:, None], s.u)) / 100.; r = np.clip(.5 * (r + np.maximum(new, .5)), .5, 400.)
        return U, d, r
def ratio(g, U, d, u, cz, sig=300.):
    """log10 of the map's distance over cz / 100, as in SND2"""
    cz = np.asarray(cz, float); t = np.linspace(-22, 22, 67); r0 = np.maximum(cz / 100., 3.); R = np.clip(r0[:, None] + t[None], 1., None); X = (u[:, None] * R[..., None]).reshape(-1, 3); uu = np.repeat(u, len(t), 0); v = g.radial(U, X, uu).reshape(R.shape); dd = np.clip(g.at(d, X).reshape(R.shape), -.9, None); w = np.exp(-.5 * ((cz[:, None] - 100 * R - v) / sig) ** 2) * R ** 2 * (1 + dd) + 1e-300; return (w * np.log10(R)).sum(1) / w.sum(1) - np.log10(cz / 100.)
