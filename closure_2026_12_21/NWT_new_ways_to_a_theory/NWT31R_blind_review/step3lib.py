#!/usr/bin/env python3
"""NWT31R step 3, library: the lump with an edge and with surroundings like those of simulated isolated galaxies. Both arms always get the same edge and surroundings.
Edges: cut (at R200, the lane's word), long (NFW to 4 R200, the lane's side), soft (Diemer and Kravtsov 2014: NFW times (1 + (r/r_t)^4)^-2, r_t = (1.9 - 0.18 nu) R200m; from memory, PROVISIONAL).
Surroundings: none; dk (their mean outer profile for all halos, rho_m b_e (r / 5 R200m)^-1.5 with b_e 1, PROVISIONAL); mock (measured in projection round isolated centrals, mock_env.py);
all (the same with no isolation); mock3 (the mock's as mass inside spheres, so that the larger-of rule can see it); nb (KiDS only: the counted neighbours, each with its own lump everywhere).
Scatter of the lump mass at fixed baryons as in the mock, off or on. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from rlib import *
AH = .842842 / .678; ZL = .3
GN = np.array([-2.85697, -1.35563, 0., 1.35563, 2.85697]); GW = np.array([.0112574, .2220759, .5333333, .2220759, .0112574])     # five Gauss-Hermite nodes for a normal
SG = lambda lg: np.interp(lg, [9.5, 10., 10.5, 10.75, 11., 11.3], [.16, .19, .22, .26, .31, .37])                               # dex, kept centrals of the mock
rm = lambda z: 3 * (H / 1e3) ** 2 * OM * (1 + z) ** 3 / (8 * math.pi * Gk)
def r200m(M, z, cf):
    c = cf * duffy(M, z); R2 = (3 * M / (800 * math.pi * rhoc(z))) ** (1 / 3); x = np.geomspace(.8, 3, 400)
    d = M * mu(x * c) / mu(c) / (4 * math.pi / 3 * (x * R2) ** 3) / rm(z); return R2 * float(np.interp(-200, -d, x))
def soft(M, r, z, s, cf):
    c = cf * duffy(M, z); R2 = (3 * M / (800 * math.pi * rhoc(z))) ** (1 / 3); rs = R2 / c; Rm = r200m(M, z, cf)
    nu = np.interp(np.log10(M), [11, 11.5, 12, 12.5, 13, 13.5, 14, 14.5], [.68, .76, .86, 1., 1.2, 1.48, 1.85, 2.35]); rt = (1.9 - .18 * nu) * Rm
    y = r / rs; f = y * y / (1 + y) ** 2 * (1 + (r / rt) ** 4) ** -2; l = np.log(r); m0 = mu(y[0])
    m = np.r_[m0, m0 + np.cumsum(.5 * (f[1:] + f[:-1]) * np.diff(l))]; return s * FC * M * m / mu(c), Rm
def outer(Rm, r, z, be=1.): return 4 * math.pi * rm(z) * be * (5 * Rm) ** 1.5 * np.minimum(r, 1e4) ** 1.5 / 1.5
# ---- the mock's surroundings
def _all(stem): return [np.load(p) for p in (os.path.join(HERE, "cache", f"{stem}_{i}.npz") for i in range(3)) if os.path.exists(p)]
B = np.load(os.path.join(HERE, "cache", "bias.npz")); EN = [e for e in _all("env") if "M2l_all_3" in e.files]; E3 = _all("env3")
RC = E3[0]["RC"]; RP = RC * AH; EB = E3[0]["EB"]; NBN = len(EB) - 1
KAP = 1 + (1 - float(B["fb"])) / float(B["low"])                              # light hosts stand for themselves and for the clustering matter outside resolved halos
def env2(sel, wt, kap=None, half=None):
    """mean excess surface density (Msun/pc^2) at RP, lens weights wt over the stellar mass bins"""
    k = KAP if kap is None else kap; o = np.zeros(len(RC)); W = 0.
    for b in range(NBN):
        if wt[b] <= 0: continue
        n = 0.; M = np.zeros(len(RC))
        for i, E in enumerate(EN):
            for h in (0, 1):
                if half is not None and (2 * i + h) % 2 != half: continue
                nn = E[f"nh_{sel}_{b}"][h]; n += nn
                M += E[f"M2h_{sel}_{b}"][h] - nn * E["sb"] * math.pi * RC ** 2 + k * (E[f"M2l_{sel}_{b}"][h] - nn * E["sbl"] * math.pi * RC ** 2)
        if n > 30: o += wt[b] * M / n; W += wt[b]
    M = o / W; return (M / (math.pi * RP ** 2) - np.gradient(M, np.log(RP)) / (2 * math.pi * RP ** 2)) / 1e12
def env3(sel, lgm, r):
    b = int(np.clip(np.searchsorted(EB, lgm) - 1, 0, NBN - 1)); M = np.mean([E[f"M3_{sel}_{b}"] + KAP * E[f"M3l_{sel}_{b}"] for E in E3], 0)
    return np.interp(np.log(r / 1e3), np.log(RP), M, left=0.)
LGS = np.linspace(8.5, 12.2, 200); LGB_ = np.log10(10 ** LGS * (1 + 10 ** (-.69 * LGS + 6.63))); star = lambda lgb: float(np.interp(lgb, LGB_, LGS))
# ---- one system
def fun(arm, f, edge, env, s, cf, con="C20", scat=False, sel="li", z=ZL):
    def F(Mb, r):
        r = np.maximum(np.asarray(r, float), 1e-6); lg = math.log10(Mb); sg = SG(lg) if scat else 0.; A = law(Mb, r, f); T = 0.
        for x, w in (zip(GN, GW) if scat else ((0., 1.),)):
            M = float(m200(Mb)) * 10 ** (sg * x); Rm = None
            if edge == "soft": C, Rm = soft(M, r, z, s, cf)
            else: C = lump(M, r, z, s, cf, 4. if edge == "long" else None)
            C = contract(C, Mb, con)
            if env == "dk": C = C + outer(Rm or r200m(M, z, cf), r, z)
            if env in ("mock3", "all3"): C = C + env3(sel if env == "mock3" else "all", star(lg), r)
            T = T + w * combine(arm, A, Mb + 0 * r, C)
        return T
    return F
K = KRR(); L = LI(); _N = np.load(os.path.join(HERE, "cache", "nb_full.npz")); NBF = _N["NBF"].astype(float); LGN = _N["lgn"]
def nbf(F, dlg=0.):
    o = np.zeros(60)
    for j, lg in enumerate(LGN):
        if NBF[:, j].any(): o += (NBF[:, j] @ np.diff(F(10 ** (lg + dlg), K.RG), prepend=0.)).reshape(60)
    return o
pop = np.load(os.path.join(NW, "NWT12R_blind_review", "blind_pop.npz"))["lm"]; KLm = np.load(os.path.join(DATA, "lensing_rar", "lr_lenses.npz"))["logM"]; hist = lambda v: np.histogram(np.clip(v, EB[0] + .01, EB[-1] - .01), EB)[0].astype(float)
WLI = hist(pop); WKI = [hist(KLm[(KLm >= a) & (KLm < b)]) for a, b in zip((8.5, 10.3, 10.6, 10.8), (10.3, 10.6, 10.8, 11.))]; RK = K.Z["RR"]; lin = lambda x, R: np.interp(np.log(R), np.log(RP), x)
SLI = {}; SKI = {}
if EN:
    SLI = {"mock": lin(env2("li", WLI), L.R), "all": lin(env2("all", WLI), L.R)}; SKI = {"mock": np.concatenate([lin(env2("kids", w), RK) for w in WKI]), "all": np.concatenate([lin(env2("all", w), RK) for w in WKI])}
def li(arm, f, edge, env, s, cf, con="C20", scat=False, z=ZL, dlg=0., full=False, add=0.):
    F = fun(arm, f, edge, env if env in ("dk", "mock3", "all3") else "none", s, cf, con, scat, "li", z); a, b = L.parts(F, dlg=dlg); m = a + b + (SLI[env] if env in SLI else 0.) + add
    return (L.chi2(m), *L.level(m), m) if full else L.chi2(m)
def krr(arm, f, edge, env, s, cf, con="C20", scat=False, dlg=0., full=False, add=0.):
    """neighbours: the harness as it stands for env none; for nb all counted neighbours with their own lumps; for dk / mock / all the surroundings replace the neighbours' baryons and cold,
    and the law arm keeps what the law adds to its counted neighbours beyond their baryons and lumps, so nothing is counted twice"""
    q = FEET.index(f); G_ = lambda ar, ev: fun(ar, f, edge, ev, s, cf, con, scat, "kids"); F0 = G_(arm, "none"); F = G_(arm, env) if env in ("dk", "mock3", "all3") else F0; Lz, Nn, Ho, P = K.parts(q, F, dlg=dlg, funh=F0, funn=F0)
    if env == "none": m = Lz + Nn + Ho + P
    elif env == "nb": m = Lz + Ho + nbf(F0, dlg)
    else: m = Lz + Ho + (SKI[env] if env in SKI else 0.) + ((nbf(F0, dlg) - nbf(G_("bc", "none"), dlg)) if arm == "max" and env in SKI else 0.)
    m = m + add; return (K.chi2(m), m) if full else K.chi2(m)
