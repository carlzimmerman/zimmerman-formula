#!/usr/bin/env python3
"""TTG1 G8, own check of reviewer A's finding (DEPARTURES.md D19): does the static equation have ONE answer in a round, clumpy galaxy at early times?
For given ordinary matter the smooth pull u(r) (in a0) is a stationary point of   F[u] = Int d^3x { (4/V)(div u - div u_N)^2 + 2 W_Q(u) + n(r) e(l^2(X), u) },  X = |C u| (Gaussian, 1 kpc), V = T_eta_eta/2 = 9 xi (H67/c)^2 E(z)^n,
e = what one clump adds to the law's energy when it is seen through the filter length l(X) (ttg1_clumps.e3, a clump of own size s has l^2 + s^2). Shares no line with the reviewer's a_galaxy.py: own radial grid, own smoothing matrix, own table of e, own Newton steps.
e is taken at sqrt(u^2 + u_c^2), u_c the pull of a clump at the edge of its own share of space: with single clumps alone e grows without limit as u -> 0, which is not real between neighbours (my first run left this out and found a false second answer near u = 0).
The field is followed up and down in redshift; where the two roads differ there are two answers.
    python3 -B ttg1_two.py -> ttg1_two.out, .json ; exit 1 if any galaxy has two answers (it does).    A road counts only where the slope of F is below 1e-6 of a0.
Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED. Galaxy and clump numbers are the reviewer's, from memory. A road is followed in steps of 0.05 in z, so a window narrower than that can be missed."""
import os, sys, math, json, time, multiprocessing as mp
sys.dont_write_bytecode = True
import numpy as np
from scipy.interpolate import RectBivariateSpline
from ttg1_clumps import e3, wq, wq1, wq2, Lam, LO, HI, XC, G, MS, A0, PC, HERE
XI = {("canonical", 8): 1.29e4, ("alt", 8): 1.17e4, ("canonical", 10): 1.05e4, ("alt", 10): 9.5e3}; H1 = 67400 / 2.99792458e8 / 1e6
Vz = lambda z, foot, n: 9 * XI[foot, n] * H1 ** 2 * (0.315 * (1 + z) ** 3 + 9.2e-5 * (1 + z) ** 4 + 0.685) ** (n / 2)
OUT, TWO = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
_T = {}
def table(foot, M, s):
    """ln e on (ln pull, ln effective length)"""
    if (foot, M, s) not in _T:
        lu = np.linspace(math.log(1e-3), math.log(60.0), 90); ll = np.linspace(math.log(math.hypot(LO[foot], s)) - 1e-9, math.log(math.hypot(HI, s)) + 1e-9, 60); _T[foot, M, s] = RectBivariateSpline(lu, ll, np.log([[e3(complex(math.exp(a)), complex(math.exp(b)), M, foot).real for b in ll] for a in lu]), kx=4, ky=4)
    return _T[foot, M, s]
class Gal:
    def __init__(s, Mb, h, f, M, size, foot, N, R=None):
        s.R = R or max(10 * h, 9000.0); q = (np.arange(N + 1) / N) ** 1.35; s.f = s.R * q[1:]; edge = s.R * q; s.c = 0.5 * (edge[1:] + edge[:-1]); s.vc = (edge[1:] ** 3 - edge[:-1] ** 3) / 3; df = np.diff(np.concatenate([[0], s.c, [s.R]])); s.vf = s.f ** 2 * df[1:]                      # shells / 4 pi
        s.D = (np.diag(s.f ** 2) - np.diag(s.f[:-1] ** 2, -1)) / s.vc[:, None]                                                                                              # divergence on cells from pulls on faces
        m = lambda r: 1 - np.exp(-r / h) * (1 + r / h + 0.5 * (r / h) ** 2); s.uN = G * Mb * MS / A0[foot] / PC ** 2 * m(s.f) / s.f ** 2; s.n = f * Mb / M * np.exp(-s.f / h) / (8 * math.pi * h ** 3); s.lam = Lam(LO[foot], HI, XC); s.T = table(foot, M, size); s.size = size; sg = 1000.0; s.uc = G * M * MS / A0[foot] / PC ** 2 * (4 * math.pi * s.n / 3) ** (2 / 3)      # pull of a clump half way to the next one: below it a clump no longer stands alone, so e stops growing
        r, p = s.f[:, None], s.f[None]; x = r * p / sg ** 2; i1 = np.where(x < 1e-3, x / 3, (1 + np.exp(-2 * x)) / (2 * np.maximum(x, 1e-9)) - (1 - np.exp(-2 * x)) / (2 * np.maximum(x, 1e-9) ** 2)); s.C = 4 * math.pi * s.vf[None] * (2 * math.pi * sg ** 2) ** -1.5 * np.exp(-(r - p) ** 2 / (2 * sg ** 2)) * i1      # smoothing of a radial pull
        s.out = 0.0
    def parts(s, u, V, full=True):
        X = s.C @ u; au, aX = np.maximum(abs(u), 1e-12), abs(X); ue = np.sqrt(u * u + s.uc ** 2); ut = np.clip(ue, 1.001e-3, 59.9); sX = np.sign(X); l2, d1, d2 = s.lam(aX); L2 = l2 + s.size ** 2; lu, ll = np.log(ut), 0.5 * np.log(L2); ev = lambda a, b: s.T.ev(lu, ll, dx=a, dy=b); e = np.exp(ev(0, 0)); r = s.D @ (u - s.uN); E = float((s.vc * (4 / V) * r * r).sum() + (s.vf * (2 * wq(au) + s.n * e)).sum())
        if not full: return E
        in_ = ut == ue; a, b = ev(1, 0) * in_, ev(0, 1); p1, p2 = d1 / (2 * L2), d2 / (2 * L2) - d1 ** 2 / (2 * L2 ** 2); q1 = np.abs(u) / np.maximum(ue, 1e-12); e1 = e * a / ut; eu = e1 * q1; eX = e * b * p1; euu = e * (a * a + ev(2, 0) * in_ - a) / ut ** 2 * q1 ** 2 + e1 * s.uc ** 2 / np.maximum(ue, 1e-12) ** 3; eXX = e * ((b * b + ev(0, 2)) * p1 ** 2 + b * p2); euX = e * (a * b + ev(1, 1) * in_) * p1 / ut * q1; su = np.sign(u)
        g = s.D.T @ (s.vc * (8 / V) * r) + s.vf * (2 * wq1(au) + s.n * eu) * su + s.C.T @ (s.vf * s.n * eX * sX); q = s.C * (s.vf * s.n * euX * su * sX)[:, None]; H = s.D.T @ ((s.vc * 8 / V)[:, None] * s.D) + np.diag(s.vf * (2 * wq2(au) + s.n * euu)) + s.C.T @ ((s.vf * s.n * eXX)[:, None] * s.C) + q + q.T; return E, g, 0.5 * (H + H.T), aX
    def low(s, H): w = 1 / np.sqrt(s.vf); return np.linalg.eigvalsh(H * w[:, None] * w[None])[:2] / 4                                                                          # lambda + 2k^2/V
    def solve(s, u, V, it=400):
        """down the energy: Newton steps with the curvature made positive, halved until F falls; at the end plain Newton on the slope"""
        E, g, H, X = s.parts(u, V); D = np.sqrt(s.vf); res = lambda g: float(abs(g / s.vf).max() / 8)
        for i in range(it):
            w, Q = np.linalg.eigh(H / D[:, None] / D[None]); st = Q @ (-(Q.T @ (g / D)) / np.maximum(abs(w), 1e-6)) / D; t = 1.0; best = None
            while t > 1e-12:
                E1 = s.parts(u + t * st, V, False)
                if E1 <= E + 1e-15 * abs(E): break
                t /= 2
            u = u + t * st; E, g, H, X = s.parts(u, V)
            if res(g) < 1e-10 or t <= 1e-12: break
        for i in range(40):
            if res(g) < 1e-12: break
            st = np.linalg.solve(H, -g); u1 = u + st; q = s.parts(u1, V)
            if res(q[1]) >= res(g): break
            u, (E, g, H, X) = u1, q
        return u, E, s.low(H), X, res(g)
def roads(name, Mb, h, f, foot, n, zs, N, M=1e6, size=3.0):
    g = Gal(Mb, h, f, M, size, foot, N); A, B = {}, {}; zs = np.round(zs, 3)
    for rd, S in ((zs, A), (zs[::-1], B)):
        u = None
        for z in rd: S[z] = g.solve(g.uN.copy() if u is None else u, Vz(z, foot, n)); u = S[z][0].copy()
    d = {z: float(abs(A[z][0] - B[z][0]).max() / abs(A[z][0]).max()) for z in zs}; two = [float(z) for z in zs if d[z] > 1e-3 and max(A[z][4], B[z][4]) < 1e-6]; low = min(min(A[z][2][0], B[z][2][0]) for z in zs); r = dict(name=name, Mb=Mb, half=2.674 * h, share=f, foot=foot, n=n, N=N, two=two, lowest=float(low), residual=max(max(A[z][4], B[z][4]) for z in zs))
    if two:
        z = two[len(two) // 2]; a, b = A[z], B[z]; r["at"] = z; r["pull_at_h"] = [float(np.interp(h, g.f, q[0])) for q in (a, b)]; r["newton_at_h"] = float(np.interp(h, g.f, g.uN)); V_ = Vz(z, foot, n); r["extra_at_h"] = [float(np.interp(h, g.f, -(2 / V_) * (g.D.T @ (g.vc * (g.D @ (q[0] - g.uN)))) / g.vf)) for q in (a, b)]; r["energies"] = [a[1], b[1]]; r["lows"] = [float(a[2][0]), float(b[2][0])]; V = Vz(z, foot, n); D = np.sqrt(g.vf); K = 25; W = np.array([a[0] + (b[0] - a[0]) * t for t in np.linspace(0, 1, K)])
        for it in range(600):                                                                                                                                                    # a string of fields between the two; its top, then Newton on the slope, is the third answer
            for m in range(1, K - 1): E, gr, H, X = g.parts(W[m], V); t = (W[m + 1] - W[m - 1]) * D; t /= np.linalg.norm(t); q = gr / D; q -= t * (q @ t); W[m] -= 0.3 * q / (abs(np.diag(H)) / D ** 2 + 1) / D
            s_ = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(W, axis=0) * D, axis=1))]); s_ /= s_[-1]; W = np.array([np.interp(np.linspace(0, 1, K), s_, W[:, j]) for j in range(W.shape[1])]).T
        u = W[int(np.argmax([g.parts(q, V, False) for q in W]))].copy()
        for it in range(200):
            E, gr, H, X = g.parts(u, V); st = np.linalg.solve(H, -gr); t = 1.0; n0 = np.linalg.norm(gr / D)
            while t > 1e-8 and np.linalg.norm(g.parts(u + t * st, V)[1] / D) > n0 * (1 - 1e-4 * t): t /= 2
            u = u + t * st
            if abs(t * st).max() < 1e-11: break
        E, gr, H, X = g.parts(u, V); lo = g.low(H); r["third"] = dict(energy=E, lowest=[float(q) for q in lo], residual=float(abs(gr / g.vf).max() / 8), above=E - max(a[1], b[1]), between=bool(min(a[0].max(), b[0].max()) < u.max() < max(a[0].max(), b[0].max())))
    return r
CASES = (("no clumps", 1e11, 1000.0, 0.0, "canonical", 10, 4.8, 6.6), ("share 0.1", 1e11, 1000.0, 0.1, "canonical", 10, 4.8, 6.6), ("share 0.6", 1e11, 1000.0, 0.6, "canonical", 10, 4.8, 6.6), ("share 0.6, smaller", 1e11, 700.0, 0.6, "alt", 10, 5.2, 7.0), ("all in clumps", 1e11, 1400.0, 1.0, "canonical", 8, 7.0, 8.8), ("share 0.3, small", 1e11, 500.0, 0.3, "alt", 10, 6.0, 7.5))
def one(a): c, N = a; r = roads(*c[:6], np.arange(c[6], c[7] + 1e-9, 0.05), N); r["z"] = [c[6], c[7]]; return r
if __name__ == "__main__":
    P("TTG1 G8, own check: one static answer or two, in round clumpy galaxies at early times? Information only; footings never pooled; kappa = 1/2 FITTED"); t0 = time.time(); R = []
    g = Gal(1e11, 1000.0, 0.6, 1e6, 3.0, "canonical", 160); V = Vz(5.7, "canonical", 10); u = g.uN * np.linspace(0.3, 0.6, 160); rg = np.random.default_rng(1); d = np.sin(g.f / 700.0) * 0.1; e = 1e-5; E, gr, H, X = g.parts(u, V); num = (g.parts(u + e * d, V, False) - g.parts(u - e * d, V, False)) / (2 * e); hn = (g.parts(u + e * d, V)[1] - g.parts(u - e * d, V)[1]) @ d / (2 * e); ok = abs(gr @ d / num - 1) < 1e-5 and abs(d @ H @ d / hn - 1) < 1e-4; P(f"{'PASS' if ok else 'FAIL'} slope_and_curvature: by differences {num:.6e}, {hn:.6e}; written out {gr @ d:.6e}, {d @ H @ d:.6e}")
    c = g.C @ g.f; j = int(np.argmin(abs(g.f - 3000))); ok2 = abs(c[j] / g.f[j] - 1) < 2e-3; P(f"{'PASS' if ok2 else 'FAIL'} smoothing: a pull growing as r comes back unchanged at 3 kpc to {c[j] / g.f[j] - 1:+.1e}"); u0 = g.solve(g.uN.copy(), Vz(0.0, "canonical", 10))[0]; ok3 = abs(u0 / g.uN - 1).max() < 1e-3; P(f"{'PASS' if ok3 else 'FAIL'} today: with today's range term the pull is Newton's of the ordinary matter to {abs(u0 / g.uN - 1).max():.1e} (static limit)")
    with mp.get_context("spawn").Pool(6) as pool:
        for r in pool.imap(one, [(c, N) for c in CASES for N in (160, 240)]):
            R.append(r); s = f"[{r['foot']}] {r['name']}: {r['Mb']:.0e} Msun, half inside {r['half'] / 1000:.1f} kpc, share in 1e6 Msun clumps {r['share']}, n {r['n']}, grid {r['N']}: "
            s += (f"TWO answers at z {r['two'][0]:.2f} to {r['two'][-1]:.2f}; at z {r['at']:.2f} smooth pull at the scale radius {r['pull_at_h'][0]:.3f} or {r['pull_at_h'][1]:.3f} a0, law's extra pull {r['extra_at_h'][0]:.3f} or {r['extra_at_h'][1]:.3f} (Newton of the ordinary matter {r['newton_at_h']:.1f}); lowest eigenvalues {r['lows'][0]:+.3f}, {r['lows'][1]:+.3f}; third answer between them, lowest {r['third']['lowest'][0]:+.3f}, next {r['third']['lowest'][1]:+.3f}, residual {r['third']['residual']:.0e}" if r["two"] else f"one answer, z {r['z'][0]} to {r['z'][1]}, lowest eigenvalue {r['lowest']:+.3f}") + f"; largest residual {r['residual']:.0e} [{time.time() - t0:.0f} s]"; P(s); json.dump(R, open(os.path.join(HERE, "ttg1_two.json"), "w"), indent=1)
    tw = [r for r in R if r["two"]]; P(f"{'FAIL' if tw else 'PASS'} one_answer: {len(tw)} of {len(R)} runs have two static answers"); P("The jump is small (see the pulls) and the window narrow, but the range term only falls with time, so such a galaxy must cross it."); open(os.path.join(HERE, "ttg1_two.out"), "w").write("\n".join(q.split(" [" + q.split(" [")[-1])[0] if q.endswith(" s]") else q for q in OUT) + "\n"); sys.exit(1 if tw or not (ok and ok2 and ok3) else 0)
