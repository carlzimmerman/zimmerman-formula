#!/usr/bin/env python3
"""Controls 1 and 2 (run before section 5). 1: a lone halo, put in as a lens and put in as somebody else's halo at the same place and half a megaparsec off, against its own profile worked out a second way.
2: random points in the made sky give no light bending. -> b3_controls.out; exit 1 if one fails"""
from b3_made import *; import b3_box as X; from scipy.integrate import quad
P = Out("b3_controls"); D = ctypes.c_double; f4 = lambda a: np.ascontiguousarray(a, "f4"); i4 = lambda a: np.ascontiguousarray(a, "i4"); lib = cc("b3_env"); K1 = np.ascontiguousarray(X.kernels(1.)); bad = 0; use = (RR > .05); lr = np.log(RR)[None]
def call(gx, gy, gz, own, hw, hx, hy, hz, hb, wt, hid, nc=100):
    c = (hx / (250. / nc)).astype("i8") * nc + (hy / (250. / nc)).astype("i8"); o = np.argsort(c, kind="stable"); st = np.searchsorted(c[o], np.arange(nc * nc + 1)).astype("i8"); t = np.zeros((len(gx), 5, NR), "f4")
    lib.env(ctypes.c_int64(len(gx)), *map(ptr, (f4(gx), f4(gy), f4(gz))), ptr(i4(own)), ptr(f4(hw)), D(250.), D(np.log(AB / HB)), D(9.4 * HB / AB), D(X.ZW), nc, ptr(st), *map(ptr, (f4(hx[o]), f4(hy[o]), f4(hz[o]), i4(hb[o]), f4(wt[o]), i4(hid[o]))), len(X.LGM), X.NLIGHT, X.ND, D(X.LD0), D(X.DLD), NR, ptr(K1), ptr(K1), ptr(K1), ptr(t)); return t.astype(float)
def second_way(M):
    """density written out, projected along the sight line by adaptive steps, averaged over the disc: nothing shared with the tables but the profile's formula"""
    R = rvir(M); c = cvir(M); rs = R / c; r = np.geomspace(1e-4, 50, 6000); m = M * mu(r / rs) / mu(c); Rm = np.interp(-200, -(m / (4 * np.pi / 3 * r ** 3) / RHOM), r); nu = np.interp(np.log10(M), [11, 11.5, 12, 12.5, 13, 13.5, 14, 14.5], [.68, .76, .86, 1., 1.2, 1.48, 1.85, 2.35]); rt = (1.9 - .18 * nu) * Rm
    f = lambda q: 1 / ((q / rs) * (1 + q / rs) ** 2) / (1 + (q / rt) ** 4) ** 2; n = quad(lambda u: 4 * np.pi * np.exp(3 * u) * f(np.exp(u)), np.log(1e-6), np.log(R), limit=300)[0]; Rg = np.geomspace(2e-4, 12, 260)
    S = np.array([2 * a * quad(lambda t: f(a * np.cosh(t)) * np.cosh(t), 0, np.arccosh(60 / a), limit=300)[0] for a in Rg]) * M / n / 1e12; I = np.r_[0, np.cumsum(.5 * (S[1:] * Rg[1:] ** 2 + S[:-1] * Rg[:-1] ** 2) * np.diff(np.log(Rg)))] * 2 + S[0] * Rg[0] ** 2; return Rg, S, I / Rg ** 2
s = object.__new__(Made)
for lg in (11.6, 12.4, 13.3, 14.2):
    M = 10 ** lg; Rg, S, Sb = second_way(M); true = np.interp(np.log(RR), np.log(Rg), Sb - S)
    for k, v in dict(fr=1., kr=1., m=M, mp=M, ms=0.).items(): setattr(s, k, np.array([v]))
    s.sat = np.array([False]); s.j = np.array([0]); s.kap = 1.; a = s.terms(np.array([0]), np.zeros((1, 5, NR)))[0].sum(0) - s.terms(np.array([0]), np.zeros((1, 5, NR)))[0][[6, 7, 9, 10, 12]].sum(0) - s.terms(np.array([0]), np.zeros((1, 5, NR)))[0][0]
    hb = i4([np.clip(np.round((lg - X.LGM[0]) / .15), 0, 99)]); Mc = 10 ** X.LGM[hb[0]]; one = np.array([100.]); b = shift(call(one, one, one, [7], [0], one, one, one, hb, np.array([M / Mc]), np.array([3]))[0, :1], lr)[0]
    Rc, Sc, Sbc = second_way(Mc); cen = np.interp(np.log(RR), np.log(Rc), Sbc - Sc) * M / Mc
    k0 = int((np.log(.5) - X.LD0) / X.DLD); ds = np.exp(X.LD0 + X.DLD * (k0 - 1 + (np.arange(12) + .5) / 4)); n = len(ds); q = call(one[0] + ds * HB / AB, np.full(n, 100.), np.full(n, 100.), np.full(n, 7), np.zeros(n), one, one, one, hb, np.array([M / Mc]), np.array([3]))[:, 0].mean(0)      # twelve lenses 0.42 to 0.58 Mpc off, together: the program keeps distances in steps of 11 per cent
    e2 = (np.arange(4000) + .5) * np.pi / 4000; fine = np.geomspace(1e-3, 4.5, 900); wide = 0.
    for dd in ds:
        az = np.array([np.interp(np.log(np.sqrt(R * R + dd * dd - 2 * R * dd * np.cos(e2))), np.log(Rc), Sc).mean() for R in fine]) * M / Mc; cum = np.r_[0, np.cumsum(.5 * (az[1:] * fine[1:] ** 2 + az[:-1] * fine[:-1] ** 2) * np.diff(np.log(fine)))] * 2 / fine ** 2
        wide = wide + np.array([np.interp(np.log(np.geomspace(l, h, 9)), np.log(fine), cum - az).mean() for l, h in zip(EE, EE[1:])]) / n
    g = (RG > .05) & (RG < 2.7)
    ra, rb = a[use] / true[use] - 1, b[use] / cen[use] - 1; r3 = (q - wide)[g] / np.abs(wide[g]).max(); ok = abs(ra).max() < .02; x2 = max(abs(rb).max(), abs(r3).max()) < .02; bad += not ok
    P(f"control 1, lone halo 10^{lg}: as a lens, largest miss {100*abs(ra).max():.2f} per cent -> {'PASS' if ok else 'FAIL'} | extra checks: as another halo on the spot {100*abs(rb).max():.2f}; 0.42 to 0.58 Mpc off {100*abs(r3).max():.2f} (of its largest value) -> {'inside 2 per cent' if x2 else 'NOT inside 2 per cent'}")
B = np.load(os.path.join(W, "box.npz")); hp, hm = B["hp"], B["hm"]; hb = np.clip(np.round((np.log10(hm) - X.LGM[0]) / .15), 0, len(X.LGM) - 1).astype(int); rng = np.random.default_rng(9); T = []
for ax in range(3):
    t = [i for i in range(3) if i != ax]; n = 40000; g = rng.uniform(0, 249.99, (n, 3)); w = lambda a: np.minimum(a, 249.9999); e = call(g[:, 0], g[:, 1], g[:, 2], np.full(n, -5), np.zeros(n), w(hp[:, t[0]]), w(hp[:, t[1]]), w(hp[:, ax]), hb, hm / 10 ** X.LGM[hb], np.arange(len(hm)))
    e = e - np.load(os.path.join(W, "zero.npy"))[None]; v = shift(e[:, 0] + float(B["kap"]) * e[:, 2], np.repeat(lr, n, 0)); c = (g[:, 0] // 50 * 5 + g[:, 1] // 50).astype(int); T.append(np.array([v[c == k].mean(0) for k in range(25)]))
T = np.concatenate(T)
for nm, r in (("0.05 to 0.4", slice(2, 8)), ("0.4 to 1.1", slice(8, 12)), ("1.1 to 2.6", slice(12, 15))):
    x = T[:, r].mean(1); m, e = x.mean(), x.std(ddof=1) / np.sqrt(len(x)); ok = abs(m) < 2 * e; bad += not ok; P(f"control 2, 120,000 random points, {nm} Mpc: {m:+.3f} +- {e:.3f} Msun/pc^2 -> {'PASS' if ok else 'FAIL'}")
P.save(); sys.exit(1 if bad else 0)
