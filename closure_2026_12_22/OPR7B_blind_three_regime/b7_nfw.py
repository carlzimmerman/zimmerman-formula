"""OPR7B control, no vote: ordinary halos through my gate G6. Choices in DEPARTURES.md item 17, committed before this file. python3 -B b7_nfw.py check | sat | net <tag> | join
tags: A, B (what k multiplies), Athin, Bthin (small galaxies inside a larger one's halo carry baryons only), Az (link at redshift 0.25), As (scatter 0.25). Footings enter only through the law's stack both amplitudes are divided by."""
import b7_kids as K; from b7_kids_nb import *
RC0 = 3 * (70e3 / Mp) ** 2 / (8 * np.pi * Go) / Mo * (Mp / 1e3) ** 3   # critical density at redshift 0, h 0.7, Msun/kpc^3
nm = lambda x: np.log1p(x) - x / (1 + x); U4 = 4 * Go * Mo / (Mp / 1e3) ** 2; hc_ = np.loadtxt(HERE + "/../DSC1_disc_ladder_fair_halos/halo_counts.csv", delimiter=",", skiprows=1); LH, NH = hc_[:, 0], hc_[:, 1]
class Link:
    def __init__(s, z=0.0, sc=0.15):
        q = z / (1 + z); x = LH - (11.590 + 1.195 * q); s.ms = LH + np.log10(2 * (0.0351 - 0.0247 * q)) - np.log10(10 ** (-(1.376 - 0.826 * q) * x) + 10 ** ((0.608 + 0.329 * q) * x)); s.sc = sc; s.rho = RC0 * (0.3 * (1 + z) ** 3 + 0.7)
        s.lc = lambda m: (0.520 + 0.385 * np.exp(-0.617 * z ** 1.21) if z else 0.905) + (-0.101 + 0.026 * z) * (m - 12 + np.log10(0.7)); s.R = lambda m: (3 * 10 ** m / (800 * np.pi * s.rho)) ** (1 / 3)
        s.G_ = np.arange(6.0, 14.01, 0.02); P_ = s.p(s.G_); s.Z = np.linspace(-4, 4, 161); from scipy.stats import norm; cdf = np.cumsum(P_, 1) - P_ / 2; s.Q = np.array([np.interp(norm.cdf(s.Z), c, LH) for c in cdf])
    def p(s, m):
        """chance of each halo mass (on LH, per step) at log star mass m, the halo counts weighed in"""
        w = np.log(np.maximum(NH, 1e-300))[None] - 0.5 * ((np.atleast_1d(m)[:, None] - s.ms) / s.sc) ** 2; w = np.exp(w - w.max(1, keepdims=True)); return w / w.sum(1, keepdims=True)
    def draw(s, m, n):
        a = np.clip((m - s.G_[0]) / 0.02, 0, len(s.G_) - 1.001); b = np.clip((n + 4) / 0.05, 0, 159.999); i, j = a.astype(int), b.astype(int); a, b = a - i, b - j; q = s.Q; return (1 - a) * ((1 - b) * q[i, j] + b * q[i, j + 1]) + a * ((1 - b) * q[i + 1, j] + b * q[i + 1, j + 1])
YG = np.unique(np.r_[np.geomspace(1e-5, 0.9, 260), 1 - np.geomspace(0.1, 1e-6, 60)])
def cut(y, c, top=1.0):
    """excess surface density over M200/(pi R200^2) of an NFW halo that ends at top R200: direct sum over shells, r = y cosh t"""
    o = np.empty(len(y))
    for i, Y in enumerate(y):
        if Y >= top: o[i] = nm(c * top) / nm(c) / Y ** 2; continue
        t = np.linspace(0, np.arccosh(top / Y), 801); r = Y * np.cosh(t); dM = c * c * r / (1 + c * r) ** 2 / nm(c); w = np.full(801, t[1]); w[1:-1:2] *= 4 / 3; w[2:-1:2] *= 2 / 3; w[[0, -1]] /= 3
        o[i] = (nm(c * Y) / nm(c) + (w * dm_(dM, Y, t)).sum()) / Y ** 2 - (w * dM / (2 * r)).sum()
    return o
def dm_(dM, Y, t): return dM * Y * np.sinh(t) * (1 - np.tanh(t))
def wb(y, c):
    """the same without an end: Wright and Brainerd's closed form"""
    x = np.where(np.abs(c * y - 1) < 1e-5, 1 + 1e-5, c * y); s = np.sqrt(np.abs(x * x - 1)); h = np.where(x < 1, np.arccosh(np.maximum(1 / x, 1)), np.arccos(np.minimum(1 / x, 1))) / s; F = (1 - h) / (x * x - 1); g = h + np.log(x / 2); return c * c / nm(c) * (2 * g / x ** 2 - F) / 2
def own(L_, end=True):
    """mean over each cell of the bending of a halo of each mass, m/s^2: (lens mass grid, cell, halo mass)"""
    R = np.sqrt(Go * Mo * 10 ** MG[:, None, None] / GB) / (Mp / 1e3); lR = np.log(R); S = np.empty((len(MG), 10, len(LH)))
    for h, m in enumerate(LH):
        c, rv = 10 ** L_.lc(m), L_.R(m); y = R / rv; g = np.where(y < 1, np.interp(lR - np.log(rv), np.log(YG), cut(YG, c)), 1 / y ** 2) if end else wb(y, c); S[:, :, h] = np.where(good, (g * wg).sum(-1) / 2, 0) * 10 ** m / np.pi / rv ** 2 * U4
    return S
_x = np.arange(6, 13.5, 0.001); lMs = np.interp(MG, _x + np.log10(1 + 10 ** (-0.69 * _x + 6.63)), _x)   # log star mass on the lens mass grid
def table(L_, S, rd):
    """cells for each k of the fit's grid, with the baryons as a point"""
    ba = np.where(good, (4 / np.pi * GB * wg).sum(-1) / 2, 0); o = []
    for k in KK:
        lk = np.log10(k)
        if rd == "A": q = L_.p(lMs + lk)
        else: f = (lk) / 0.025; a = int(np.floor(f)); w = f - a; n = len(LH); p0 = L_.p(lMs); q = np.zeros_like(p0); [np.add.at(q, (slice(None), np.clip(np.arange(n) + a + e, 0, n - 1)), p0 * v) for e, v in ((0, 1 - w), (1, w))]
        o.append(np.einsum("mch,mh->mc", S, q) * (rd != "0") + k * ba)
    return np.array(o)
KZ = np.array([0.25, 0.4, 0.6, 0.9, 1.3, 1.8, 2.5, 4.0, 8.0]); gz = np.random.default_rng([7012, 99]).standard_normal(len(mm))
def clib():
    import ctypes as C, subprocess
    so, src = SC + "/b7n.so", HERE + "/b7_nfw.c"
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): subprocess.check_call(["clang", "-O3", "-shared", "-fPIC", "-o", so, src, "-lm"])
    f = C.CDLL(so).nfwterm; pd, pi = C.POINTER(C.c_double), C.POINTER(C.c_int); f.argtypes = [C.c_long, pi, pi] + [pd] * 8 + [pi, C.c_uint64, pd]; f.restype = None; return f, pd, pi
def bend(li, jn, d, A_, B_, RH_, MH, RV, Cc, MB, nd, seed, n):
    f, pd, pi = clib(); D_ = lambda a: np.ascontiguousarray(a, float).ctypes.data_as(pd); I_ = lambda a: np.ascontiguousarray(a, np.int32).ctypes.data_as(pi); out = np.zeros((n, 10)); f(len(li), I_(li), I_(jn), D_(d), D_(A_), D_(B_), D_(RH_), D_(MH), D_(RV), D_(Cc), D_(MB), I_(nd), seed, D_(out)); return out * U4
def sat():
    """galaxies inside the R200 on the sky of one at least 0.3 dex heavier in stars, within 230 Mpc in depth"""
    fn = SC + "/sat.npz"
    if os.path.exists(fn): return np.load(fn)["s"]
    L_ = Link(); o = np.zeros(len(mm), bool); DN = cN / (1 + zz) * 1e3; Rv = L_.R(L_.draw(mm, np.zeros(len(mm))))
    for b in np.arange(8, mm.max() + 0.1, 0.1):
        H_ = np.where((mm >= b) & (mm < b + 0.1))[0]; J_ = np.where(mm < b + 0.1 - 0.3)[0]
        if not len(H_) or not len(J_): continue
        T = cKDTree(xN[J_])
        for a in range(0, len(H_), 2000):
            q = H_[a:a + 2000]; Ls = T.query_ball_point(xN[q], 2 * np.sin(np.minimum(Rv[q] / DN[q], 0.5) / 2)); n = np.array([len(v) for v in Ls])
            if n.sum() == 0: continue
            k = np.repeat(q, n); j = J_[np.concatenate([np.array(v, int) for v in Ls if v])]; g = (mm[j] <= mm[k] - 0.3) & (np.abs(cN[j] - cN[k]) < 230); o[j[g]] = True
    np.savez(fn, s=o); return o
LINK = lambda tag: Link(0.25 if tag == "Az" else 0.0, 0.25 if tag == "As" else 0.15)
def masses(L_, k, rd, thin):
    h = L_.draw(mm + (np.log10(k) if rd == "A" else 0), gz) + (0 if rd == "A" else np.log10(k)); MH = 10 ** h; nd = np.clip(np.ceil(4 * (MH / 1e12) ** (2 / 3)), 4, 64); return np.where(thin, 0, MH), L_.R(h), 10 ** L_.lc(h), k * Mn, nd
def nnet(tag):
    fn = f"{SC}/nfw_{tag}.npz"
    if os.path.exists(fn): return np.load(fn)["t"]
    L_ = LINK(tag); th = sat() if "thin" in tag else np.zeros(len(mm), bool); t = np.zeros((len(KZ), len(li0), 10)); A_, B_ = np.where(okc, r1, 1.0), np.where(okc, r2, 0.0)
    for i in range(NSH + 1):
        li, jn, d = pairs(i)
        for ik, k in enumerate(KZ): t[ik] += (1 if i == 0 else -1 / NSH) * bend(li, jn, d, A_, B_, RH, *masses(L_, k, tag[0], th), 991 + 10 * i + ik, len(li0))
    np.savez(fn, t=t); return t
def extra(t):
    import b7_kids_nb as N; old = N.KN; N.KN = KZ
    try: return N.extra_of(t)
    finally: N.KN = old
def score(C, ex=None): K.cells = lambda a0, k, Xf, direct=False: C[np.argmin(np.abs(KK - k))]; return {f: grade(A0[f], None, ex) for f in A0}
def tell(r): return "no fit" if r is None else line(r).split(", k ")[0] + f"; k all/late/early {r['all']['k']:.2f}/{r['late']['k']:.2f}/{r['early']['k']:.2f}; largest {r['worst']:.2f} -> {'PASS' if r['PASS'] else 'FAIL'}"
if __name__ == "__main__":
    md = sys.argv[1]; O = []; P_ = lambda s: (O.append(s), print(s, flush=True))
    if md == "sat": s = sat(); print(f"inside a larger one's halo: {s.sum():,} of {len(s):,} catalogued galaxies"); sys.exit()
    if md == "net": nnet(sys.argv[2]); sys.exit()
    if md == "check":
        bad = False; L_ = Link(); rs = np.random.default_rng(5)
        for c in (4.0, 8.0, 16.0):
            y = np.geomspace(1e-3, 0.999, 40); a = np.abs(cut(y, c, 1e4) / wb(y, c) - 1).max(); x = np.unique(np.r_[np.geomspace(1e-6, 0.9, 6000), 1 - np.geomspace(0.1, 1e-9, 3000)]) * c; x = x[np.abs(x - 1) > 1e-6]; e = np.maximum(c * c - x * x, 0); s = np.abs(x * x - 1)
            F = np.where(x < 1, -np.sqrt(e) / ((1 - x * x) * (1 + c)) + np.arccosh(np.maximum((x * x + c) / (x * (1 + c)), 1)) / s ** 1.5, np.sqrt(e) / ((x * x - 1) * (1 + c)) - np.arccos(np.minimum((x * x + c) / (x * (1 + c)), 1)) / s ** 1.5); Mc = np.r_[0, np.cumsum(0.5 * (x[1:] * F[1:] + x[:-1] * F[:-1]) * np.diff(x))] / nm(c); g = Mc / (x / c) ** 2 - c * c * F / 2 / nm(c); b = np.abs(np.interp(y, x / c, g) / cut(y, c) - 1).max(); m = abs(Mc[-1] - 1); bad |= max(a, b, m) > 0.005
            P_(f"c {c:g}: without an end, shells against the closed form {a:.1e}; cut, against the closed form of Takada and Jain {b:.1e}; whole mass in the closed form {m:.1e} (line 0.005)")
        S = own(L_); iL = int(np.argmin(np.abs(MG - 10.95))); RM = np.sqrt(Go * Mo * 10 ** MG[iL] / E[[b + 1 for b in BINS]]) / Mp * 1e3; RX = np.sqrt(np.minimum(Go * Mo * 10 ** MG[iL] / E[BINS], R2)) / Mp * 1e3
        for lm_ in (11.5, 12.5, 13.5):
            rv, c = L_.R(lm_), 10 ** L_.lc(lm_); arg = lambda D, N: (np.zeros(N, int), np.zeros(N, int), np.full(N, D), RM[None], RX[None], np.array([3000.]), np.array([10 ** lm_]), np.array([rv]), np.array([c]), np.array([0.0]), np.array([64]), 7, 1); N = 20000; v = bend(*arg(0.0, N))[0] / N; w = np.array([np.interp(lm_, LH, S[iL, q]) for q in range(10)]); ok = good[iL]; a = np.abs(v / w - 1)[ok].max()
            D = 700.0; v = bend(*arg(D, N))[0] / N; rr = np.geomspace(1e-4, 1, 3000); fac = 10 ** lm_ / np.pi / rv ** 2 * U4   # direct: mean tangential shear on circles round the lens = mean inside minus mean on the ring
            def ring(R): ph = (np.arange(4000) + .5) * np.pi / 4000; q = np.sqrt(R * R + D * D - 2 * R * D * np.cos(ph)) / rv; return np.where(q < 1, np.interp(q, YG, SG), 0).mean()
            t_ = [np.linspace(0, np.arccosh(1 / Y), 401) for Y in YG]; SG = np.array([np.trapz(c * c / (1 + c * Y * np.cosh(t)) ** 2 / nm(c) / 2, t) for Y, t in zip(YG, t_)]); g_ = np.r_[0, np.geomspace(1, 3000, 900)]; g_ = np.unique(np.r_[g_, np.linspace(max(D - 1.05 * rv, 1), D + 1.05 * rv, 1500)]); sr = np.array([ring(R) for R in g_]); In = np.r_[0, np.cumsum(0.5 * (sr[1:] * g_[1:] + sr[:-1] * g_[:-1]) * np.diff(g_))]; dS = np.r_[0, 2 * In[1:] / g_[1:] ** 2] - sr
            w = []
            for q in range(10):
                if not ok[q]: w.append(np.nan); continue
                R = np.sqrt(np.linspace(RM[q] ** 2, RX[q] ** 2, 4001)); w.append(np.interp(R, g_, dS).mean() * fac)
            w = np.array(w); big = np.nanmax(np.abs(w)); b = np.nanmax(np.abs(v - w)) / big; bad |= max(a, b) > 0.02; P_(f"halo 10^{lm_}: neighbour program at distance 0 against the own-halo table {a:.4f}; at 700 kpc against the direct average {b:.4f} of its largest cell (line 0.02)")
        for m in (9.5, 10.9): z_ = rs.standard_normal(400000); a = (10 ** L_.draw(np.full(400000, m), z_)).mean() / (L_.p(m)[0] @ 10 ** LH) - 1; bad |= abs(a) > 0.02; P_(f"log stars {m}: mean halo mass 10^{np.log10(L_.p(m)[0] @ 10**LH):.3f}, middle 10^{L_.draw(np.array([m]), np.zeros(1))[0]:.3f}; drawn mean off by {a:+.4f} (line 0.02)")
        keep = {nm_: s["g"].copy() for nm_, s in SET.items()}
        for rd, k0 in (("A", 1.2), ("B", 0.8)):
            C = table(L_, S, rd); f = np.interp(np.log(k0), np.log(KK), np.arange(60)); i = int(f); C0 = (1 - f + i) * C[i] + (f - i) * C[i + 1]
            for nm_, s in SET.items(): s["g"][:] = np.einsum("pmb,mb->pb", s["K"], C0) / 4 / Go * (1 + 1e-3 * rs.standard_normal(s["g"].shape))
            r = score(C)["canonical"]; a = max(abs(r[q]["diff"]) for q in ("all", "late", "early")); b = max(abs(r[q]["k"] / k0 - 1) for q in ("all", "late", "early")); bad |= a > 0.005 or b > 0.02; P_(f"made-up data, reading {rd}, k {k0}: shape ratio comes back within {a:.1e} (line 0.005), k within {b:.4f} (line 0.02)")
        for nm_, s in SET.items(): s["g"][:] = keep[nm_]
        r = score(table(L_, S, "0")); bad |= r["canonical"] is not None and r["canonical"]["PASS"]; P_("sabotage, no halo at all: canonical " + tell(r["canonical"])); P_("CHECKS " + ("FAIL" if bad else "PASS"))
    if md == "join":
        RES = {}; S0 = None
        for tag in ("A", "B", "Az", "As"):
            L_ = LINK(tag); S = own(L_); C = table(L_, S, tag[0]); S0 = C if tag == "A" else S0; runs = [("own halo only", None)]
            if tag in "AB": runs += [("own halo without an end", "open")]
            runs += [("with neighbours", tag)] + ([("with neighbours, lower end", tag + "thin")] if tag in "AB" else [])
            for nm_, w in runs:
                r = score(table(L_, own(L_, False), tag[0]) if w == "open" else C, None if w in (None, "open") else extra(nnet(w)))
                for f in A0: RES[f"{tag}|{nm_}|{f}"] = r[f]; P_(f"{tag:3s} {nm_:28s} {f:9s}: {tell(r[f])}")
        json.dump(RES, open(HERE + "/b7_nfw.json", "w"), indent=0)
    open(HERE + f"/b7_nfw{'_check' if md == 'check' else ''}.out", "w").write("\n".join(O) + "\n")
