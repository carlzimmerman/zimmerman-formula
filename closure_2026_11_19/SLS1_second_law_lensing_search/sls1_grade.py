#!/usr/bin/env python3
"""SLS1 grade: which galaxy property carries the early-type lensing excess (criteria FROZEN_CRITERIA.md + AMENDMENT_A1.md).
Run from this folder after sls1_prep.py and sls1_nb.py:  python3 sls1_grade.py -> sls1_grade.out, sls1_grade.json
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Footings never pooled."""
import os, sys, json, math, time, hashlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "4"
import numpy as np
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
T0 = time.time(); OUT = []; RES = {}
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")
for f in ("FROZEN_CRITERIA.md", "AMENDMENT_A1.md", "AMENDMENT_A2.md", "AMENDMENT_A3.md"):
    P(f"{f} sha256 " + hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest())
G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; kpc = Mpc / 1e3
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOT = ("canonical", "alt"); NPAT = 50
COLS = np.arange(1, 15); HART = (NPAT - len(COLS) - 2) / (NPAT - 1)

# ------------------------------------------------------------------ data (host-free only)
ln = np.load(os.path.join(DATA, "lr_lenses.npz")); PL = np.load(os.path.join(DATA, "cfg110_perlens.npz"))
NB_ = np.load(os.path.join(HERE, "sls1_nb.npz")); PR = np.load(os.path.join(HERE, "sls1_lensprops.npz"))
I = NB_["I"]; n = len(I)
check("host-free count 40,667", n == 40667, f"{n:,}")
WG = PL["WG"][I]; WW = PL["WW"][I]; EDGES = PL["gbar_edges"]; NB = 15
patch = np.load(os.path.join(DATA, "cfg96_stack.npz"))["patch"][I]
zl = ln["z"][I]; typ = ln["typ"][I]; Mg = ln["Mgal"][I] * Msun; lMb = np.log10(ln["Mgal"][I])
ur = PR["ur"][I]; ssfr = (PR["sfr"] - PR["mbest"])[I]
LATE, EARLY = typ == 0, typ == 1

# ------------------------------------------------------------------ the law (ILC1's projection, copied)
XG, WGL = np.polynomial.legendre.leggauss(24); R3 = (3.0 * Mpc) ** 2
def nodes(Mg_arr):
    t_lo = G * Mg_arr[:, None] / EDGES[None, 1:]; t_hi = np.minimum(G * Mg_arr[:, None] / EDGES[None, :-1], R3)
    ok = t_hi > t_lo
    t = t_lo[..., None] + (t_hi - t_lo)[..., None] * (XG + 1) / 2
    return np.sqrt(np.where(ok[..., None], t, 1.0)), ok
def cellmean(f, ok): return np.where(ok, (f * WGL).sum(-1) / 2, 0.0)
def law_profile():
    dm = lambda x: 2 * x / math.sqrt(1 + 4 * x * x)
    Xs = np.logspace(-3, 3.5, 400); out = []
    for X in Xs:
        sig = quad(lambda u: dm(math.sqrt(X * X + u * u)) / (2 * math.pi * (X * X + u * u)), 0, np.inf, limit=400)[0]
        inner = (math.sqrt(1 + 4 * X * X) - 1) / 2
        outer = quad(lambda x: dm(x) * (1 - math.sqrt(1 - X * X / (x * x))), X, np.inf, limit=400)[0]
        out.append(4 * ((1.0 + inner + outer) / (math.pi * X * X) - sig))
    return Xs, np.array(out)
LX, LF = law_profile()
def law_cells(a0):
    R, ok = nodes(Mg); rM = np.sqrt(G * Mg / a0)[:, None, None]
    return cellmean(a0 * np.exp(np.interp(np.log(R / rM), np.log(LX), np.log(LF))), ok)
LAW = {f: law_cells(A0[f]) for f in FOOT}
P(f"law cells done  [{time.time() - T0:.0f} s]")

# ------------------------------------------------------------------ stacks and fits (bins 1-14, joint jackknife)
def fit(mask, cell, w=None, WGx=None):
    WGx = WG if WGx is None else WGx
    w = np.ones(n) if w is None else w
    pm = patch[mask]; ww = (w[:, None] * WW)[mask]; wg = (w[:, None] * WGx)[mask]; wm = ww * cell[mask]
    bc = lambda a: np.stack([np.bincount(pm, weights=a[:, k], minlength=NPAT) for k in COLS], 1)
    Sg, Sw, Sm = bc(wg), bc(ww), bc(wm)
    tg, tw, tm = Sg.sum(0), Sw.sum(0), Sm.sum(0)
    D = 4 * G * tg / tw; M = tm / tw
    with np.errstate(invalid="ignore", divide="ignore"):
        Dl = 4 * G * (tg - Sg) / (tw - Sw); Ml = (tm - Sm) / (tw - Sw)
    C = (NPAT - 1) / NPAT * (Dl - Dl.mean(0)).T @ (Dl - Dl.mean(0))
    Ci = np.linalg.inv(C) * HART
    A = float(M @ Ci @ D / (M @ Ci @ M)); r = D - A * M
    Al = np.einsum("pk,kj,pj->p", Ml, Ci, Dl) / np.einsum("pk,kj,pj->p", Ml, Ci, Ml)
    return dict(A=A, s=float(1 / math.sqrt(M @ Ci @ M)), chi2=float(r @ Ci @ r), Al=Al, ratio=D / (A * M),
                serr=np.sqrt(np.diag(C)) / (A * M), M=M, D=D, Ci=Ci, N=int(mask.sum()))
def jks(x):
    x = np.asarray(x); return float(math.sqrt((NPAT - 1) / NPAT * ((x - x.mean()) ** 2).sum()))
def diff(a, b):
    d = a["A"] - b["A"]; s = jks(a["Al"] - b["Al"]); return d, s

# ------------------------------------------------------------------ R0 reproduction
P("\n== R0: LTP1 amplitudes (bins 1-14)")
BASE = {}
target = {("late", "canonical"): 1.270, ("late", "alt"): 1.161, ("early", "canonical"): 1.766, ("early", "alt"): 1.611}
for tn, tm in (("late", LATE), ("early", EARLY)):
    for f in FOOT:
        r = fit(tm, LAW[f]); BASE[(tn, f)] = r
        P(f"  {tn:5s} {f:9s}: A {r['A']:.4f} +- {r['s']:.4f}  chi2 {r['chi2']:.2f}/13  N {r['N']:,}")
        check(f"R0 {tn} {f}", abs(r["A"] - target[(tn, f)]) < 0.001, f"{r['A']:.4f} vs {target[(tn, f)]}")
    P("  per-bin data/(A law) bins 1-14 canonical: " + " ".join(f"{x:.2f}" for x in BASE[(tn, 'canonical')]["ratio"])
      + "   (+-) " + " ".join(f"{x:.2f}" for x in BASE[(tn, 'canonical')]["serr"]))
for f in FOOT:
    d, s = diff(BASE[("early", f)], BASE[("late", f)])
    rr = BASE[("early", f)]["A"] / BASE[("late", f)]["A"]; rs = jks(BASE[("early", f)]["Al"] / BASE[("late", f)]["Al"])
    P(f"  type contrast {f}: A_E - A_L {d:+.3f} +- {s:.3f};  A_E / A_L {rr:.3f} +- {rs:.3f}")
RES["base"] = {f"{k[0]}_{k[1]}": dict(A=v["A"], s=v["s"], chi2=v["chi2"], N=v["N"]) for k, v in BASE.items()}

# ------------------------------------------------------------------ H1: neighbour term
P(f"\n== H1 NEIGHBOURS  [{time.time() - T0:.0f} s]")
RHO = NB_["RHO"] * kpc; ME = NB_["ME"]; NM = len(ME) - 1; NR = len(RHO)
SE = np.concatenate([[0.0], RHO]); sc = np.sqrt(np.maximum(SE[:-1], RHO[0] / 4) * SE[1:]); sc[0] = RHO[0] / 2
Mj = 10 ** (ME[:-1] + 0.05) * Msun
grp = NB_["grp"]; Ng = NB_["Ng"]; NG = len(Ng)
# unit law object (M = 1, r_M = 1): cylinder mass mu_unit(X) by direct projection on a log grid
XX = np.logspace(-5, 8, 5200)
def Munit(x): return (1 + np.sqrt(1 + 4 * x * x)) / 2
def proj_cyl(rgrid, Mr, rho):
    """cylinder mass inside rho of a spherical enclosed-mass profile Mr on rgrid (log grid): M(rho) + int dM (1 - sqrt(1 - rho^2/r^2))."""
    lr = np.log(rgrid); dM = np.gradient(Mr, lr)
    out = np.empty(len(rho))
    for i, p in enumerate(rho):
        m = rgrid > p
        rr = np.concatenate([[p], rgrid[m]]); dd = np.concatenate([[np.interp(np.log(p), lr, dM)], dM[m]])
        out[i] = np.interp(np.log(p), lr, Mr) + np.trapz(dd * (1 - np.sqrt(np.maximum(0, 1 - (p / rr) ** 2))), np.log(rr))
    return out
Xq = np.logspace(-4, 6.5, 1500)
mu_unit = proj_cyl(XX, Munit(XX), Xq)
hX = mu_unit - 1.0                                                   # projected halo mass inside X
dhX = np.gradient(hX, Xq)
dh = np.diff(hX); Xm = np.sqrt(Xq[1:] * Xq[:-1])
UG, WUG = np.polynomial.legendre.leggauss(96)
def h_of(X):
    return np.where(X < Xq[0], hX[0] * (X / Xq[0]) ** 2, np.exp(np.interp(np.log(np.maximum(X, Xq[0])), np.log(Xq), np.log(hX))))
def hp_of(X):
    return np.where(X < Xq[0], 2 * hX[0] * X / Xq[0] ** 2, np.exp(np.interp(np.log(np.maximum(X, Xq[0])), np.log(Xq), np.log(dhX))))
def mu_halo(rho_hat, s_hat):
    """projected halo mass of a unit law object at offset s_hat inside a circle of radius rho_hat (arrays, same shape):
    h(|rho - s|) [rho > s] + int_{|rho-s|}^{rho+s} frac(X) h'(X) dX (Gauss-Legendre, 96 nodes)."""
    lo = np.abs(rho_hat - s_hat); hi = rho_hat + s_hat
    X = lo[:, None] + (hi - lo)[:, None] * (UG[None, :] + 1) / 2
    a = (X ** 2 + s_hat[:, None] ** 2 - rho_hat[:, None] ** 2) / (2 * X * s_hat[:, None])
    fr = np.arccos(np.clip(a, -1, 1)) / math.pi
    mid = ((hi - lo) / 2) * (fr * hp_of(X) * WUG[None, :]).sum(1)
    return np.where(rho_hat > s_hat, h_of(lo), 0.0) + mid
# KA1
P("  KA1 offset law object")
rh_ = np.array([0.5, 3.0, 30.0, 300.0])
z0 = mu_halo(rh_, np.full(4, 1e-6)) + 1; ex = np.interp(np.log(rh_), np.log(Xq), np.log(mu_unit)); ex = np.exp(ex)
check("KA1a near-zero offset = own cylinder mass (1e-3)", np.max(np.abs(z0 / ex - 1)) < 1e-3, f"max rel {np.max(np.abs(z0 / ex - 1)):.1e}")
rng = np.random.default_rng(7); worst = 0
for (p, s) in ((1.0, 1.0), (10.0, 3.0), (100.0, 150.0)):
    Xmax = p + s; k = Xm < Xmax; cdf = np.cumsum(dh[k]); cdf /= cdf[-1]
    xs = np.interp(rng.random(2_000_000), cdf, Xm[k]); ph = rng.random(2_000_000) * 2 * math.pi
    inside = (xs * np.cos(ph) + s) ** 2 + (xs * np.sin(ph)) ** 2 < p * p
    mc = inside.mean() * (np.interp(np.log(Xmax), np.log(Xq), hX) - hX[0]) + (hX[0] if p > s else 0)
    tb = mu_halo(np.array([p]), np.array([s]))[0]; worst = max(worst, abs(mc / tb - 1))
check("KA1b Monte Carlo offset law object (2e-2)", worst < 2e-2, f"max rel {worst:.1e}")
# annulus cell from mu(rho) (kg) on the RHO grid
LRH = np.log(RHO)
R1 = np.sqrt(G * Mg[:, None] / EDGES[None, 1:]); R2 = np.minimum(np.sqrt(G * Mg[:, None] / EDGES[None, :-1]), 3 * Mpc); OKB = R2 > R1
from scipy.interpolate import CubicSpline
RHOF = np.exp(np.linspace(LRH[0], LRH[-1], 16 * (NR - 1) + 1)); LRF = np.log(RHOF)   # AMENDMENT_A2: cubic spline in ln rho to a 16x finer grid
def cells_from_mu(mu, which):
    """mu: (n_groups, NR) in kg on RHO; which: group index per lens (or None: one row for all). returns (n, 15) 4 G DeltaSigma annulus means."""
    mu = CubicSpline(LRH, mu, axis=1)(LRF)
    Icum = np.concatenate([np.zeros((mu.shape[0], 1)), np.cumsum(0.5 * (mu[:, 1:] + mu[:, :-1]) * np.diff(LRF)[None, :], 1)], 1)
    out = np.zeros((n, NB))
    rows = np.zeros(n, int) if which is None else which
    for g in np.unique(rows):
        ii = np.where(rows == g)[0]
        a1, a2 = np.log(np.clip(R1[ii], RHO[0], RHO[-1])), np.log(np.clip(R2[ii], RHO[0], RHO[-1]))
        m1, m2 = np.interp(a1, LRF, mu[g]), np.interp(a2, LRF, mu[g]); i1, i2 = np.interp(a1, LRF, Icum[g]), np.interp(a2, LRF, Icum[g])
        with np.errstate(invalid="ignore", divide="ignore"):
            v = 4 * G * (m1 - m2 + 2 * (i2 - i1)) / (math.pi * (R2[ii] ** 2 - R1[ii] ** 2))
        out[ii] = np.where(OKB[ii], v, 0.0)
    return out
# KA3: central point mass
mu_pt1 = np.full((1, NR), 1e11 * Msun); cpt = cells_from_mu(mu_pt1, None)
expect = np.where(OKB, 4 * G * 1e11 * Msun * np.log(R2 / R1) * 2 / (math.pi * (R2 ** 2 - R1 ** 2)), 0)
ok = OKB & (R1 >= RHO[0]) & (R2 <= RHO[-1])
check("KA3 central point mass = KO1 kernel (1e-9)", np.max(np.abs(cpt[ok] / expect[ok] - 1)) < 1e-9, f"max rel {np.max(np.abs(cpt[ok] / expect[ok] - 1)):.1e}")
# KA2: numeric projection of the lens alone reproduces ILC1's law cells (200 lenses, canonical)
RR = np.logspace(np.log10(1e-2 * kpc), np.log10(1e7 * kpc), 6000)
def law_dyn(Mb_r, a0):
    gN = G * Mb_r / RR ** 2; ag = np.abs(gN)
    return np.sign(gN) * (ag + np.sqrt(ag * ag + 4 * ag * a0)) / 2 * RR ** 2 / G
sel = np.random.default_rng(3).choice(n, 200, replace=False); worst = 0
for i in sel:
    mu = proj_cyl(RR, law_dyn(np.full(len(RR), Mg[i]), A0["canonical"]), RHO)[None, :]
    c = cells_from_mu(mu, None)[i]; okk = OKB[i] & (R1[i] >= RHO[0])
    worst = max(worst, np.max(np.abs(c[okk] / LAW["canonical"][i][okk] - 1)))
check("KA2 numeric projection of the lens alone = law cells (1e-3)", worst < 1e-3, f"max rel {worst:.1e}")
P(f"  checks done  [{time.time() - T0:.0f} s]")

# completeness factors (Baldry et al. 2012 double Schechter + the gas formula)
lmg = np.linspace(7.0, 12.5, 2000); x = 10 ** (lmg - 10.66)
phi = math.log(10) * np.exp(-x) * (3.96e-3 * x ** (-0.35 + 1) + 0.79e-3 * x ** (-1.47 + 1))
mb = 10 ** lmg * (1 + 10 ** (-0.69 * lmg + 6.63))
zc_g = 0.1 + 0.05 * ((np.arange(NG) // 2) % 8) + 0.025
mlim_g = np.interp(zc_g, 0.5 * (NB_["zb"][1:] + NB_["zb"][:-1]), NB_["mlim"])
def Ffac(wt):
    tot = np.trapz(wt * phi, lmg)
    return np.array([tot / np.trapz(np.where(lmg >= m, wt * phi, 0), lmg) for m in mlim_g])
F_a, F_b = Ffac(np.sqrt(mb)), Ffac(mb)
P("  completeness F_a / F_b at z 0.125, 0.225, 0.325, 0.425: " + ", ".join(f"{F_a[g]:.2f}/{F_b[g]:.2f}" for g in (0, 4, 8, 12)))

MHC = {}
def MHtab(foot):
    if foot not in MHC:
        rM = np.sqrt(G * Mj / A0[foot]); MH = np.zeros((NR, NM, NR))          # halo cylinder mass per (s bin, M bin, rho)
        for m in range(NM):
            MH[:, m, :] = mu_halo(np.tile(RHO / rM[m], NR), np.repeat(sc / rM[m], NR)).reshape(NR, NR) * Mj[m]
        MHC[foot] = MH
    return MHC[foot]
def group_mu(H, foot):
    """bracket (a) and point-mass mu per group (kg), from excess histogram H (NG, NR, NM)."""
    MH = MHtab(foot)
    Hm = H * Mj[None, None, :]                                           # mass per (g, s, M)
    pt = np.cumsum(Hm.sum(2), 1)                                         # mass with s < rho_i (bin b <= i)
    halo = np.einsum("gsm,smr->gr", H, MH)
    norm = np.maximum(Ng, 1)[:, None]
    return (pt + halo) / norm, pt / norm
Mmed = np.array([np.median(Mg[grp == g]) if (grp == g).any() else 1e41 for g in range(NG)])
def group_mu_b(pt, foot, c):
    out = np.zeros_like(pt)
    for g in range(NG):
        if Ng[g] == 0: continue
        Mnb = c * np.interp(np.log(RR), LRH, pt[g])                    # constant beyond the grid
        Mnb[RR < RHO[0]] *= (RR[RR < RHO[0]] / RHO[0]) ** 2
        tot = proj_cyl(RR, law_dyn(Mmed[g] + Mnb, A0[foot]), RHO); lone = proj_cyl(RR, law_dyn(np.full(len(RR), Mmed[g]), A0[foot]), RHO)
        out[g] = tot - lone
    return out
NBC = {}                                                                 # (foot, W, bracket, corr) -> (n, 15)
for f in FOOT:
    for W in (230, 460):
        mu_a, pt = group_mu(NB_[f"ex{W}"].astype(np.float64), f)
        ca = cells_from_mu(mu_a, grp)
        NBC[(f, W, "a", "raw")] = ca; NBC[(f, W, "a", "F")] = ca * F_a[grp][:, None]
        for cname, cc in (("b", 0.544), ("bcyl", 1.0)):
            for corr, Fv in (("raw", np.ones(NG)), ("F", F_b)):
                mub = group_mu_b(pt * Fv[:, None], f, cc)
                NBC[(f, W, cname, corr)] = cells_from_mu(mub, grp)
        if W == 230:
            mk, _ = group_mu(NB_["ka4_230"].astype(np.float64), f); NBC[(f, 230, "ka4", "raw")] = cells_from_mu(mk, grp)
    P(f"  neighbour cells {f} done  [{time.time() - T0:.0f} s]")

def dratio(r_law, mask, cell):
    """model ratio of the neighbour term to the law with the data's inverse covariance."""
    pm = WW[mask][:, COLS]; Mn = (pm * cell[mask][:, COLS]).sum(0) / pm.sum(0); Ml = r_law["M"]
    return float(Ml @ r_law["Ci"] @ Mn / (Ml @ r_law["Ci"] @ Ml))
H1 = {}
for f in FOOT:
    P(f"\n  -- footing {f}")
    for tn, tm in (("late", LATE), ("early", EARLY)):
        b = BASE[(tn, f)]
        for key in [(W, br, co) for W in (230, 460) for br in ("a", "b", "bcyl") for co in ("raw", "F")] + [(230, "ka4", "raw")]:
            cell = LAW[f] + NBC[(f,) + key]
            r = fit(tm, cell); d = dratio(b, tm, NBC[(f,) + key])
            fc = (b["A"] / r["A"] - 1) / (b["A"] - 1); fcl = (b["Al"] / r["Al"] - 1) / (b["Al"] - 1)
            H1[(f, tn) + key] = dict(A=r["A"], s=r["s"], chi2=r["chi2"], d=d, fc=fc, fcs=jks(fcl), ratio=r["ratio"], Al=r["Al"])
            P(f"    {tn:5s} W{key[0]} {key[1]:4s} {key[2]:3s}: neighbour/law d {d:+.4f} | A_tot {r['A']:.3f} +- {r['s']:.3f} "
              f"chi2 {r['chi2']:5.1f} | f_c {fc:+.3f} +- {jks(fcl):.3f}")
    # type ratio for the generous bracket and noise of the neighbour term (type-level patch jackknife)
    gen = max(((W, br, co) for W in (230, 460) for br in ("a", "b") for co in ("raw", "F")), key=lambda k: H1[(f, "early") + k]["fc"])
    e, l = H1[(f, "early") + gen], H1[(f, "late") + gen]
    tr = e["A"] / l["A"]; trs = jks(e["Al"] / l["Al"])
    P(f"    generous bracket {gen}: f_c {e['fc']:+.3f} +- {e['fcs']:.3f}; A_tot,E {e['A']:.3f} +- {e['s']:.3f}; "
      f"A_tot,E / A_tot,L {tr:.3f} +- {trs:.3f}")
    # neighbour-term noise: type-level mu with one patch deleted at a time (bracket a, W 230)
    for tn, t, tm in (("late", 0, LATE), ("early", 1, EARLY)):
        PH = NB_["Pex230"].astype(np.float64)[t * NPAT:(t + 1) * NPAT]; PK = NB_["Pka4_230"].astype(np.float64)[t * NPAT:(t + 1) * NPAT]
        nt = np.bincount(patch[tm], minlength=NPAT).astype(float)
        def dtype(Hs, N):
            mu = ((np.cumsum((Hs * Mj[None, :]).sum(1)) + np.einsum("sm,smr->r", Hs, MHtab(f))) / N)[None, :]
            return dratio(BASE[(tn, f)], tm, cells_from_mu(mu, None))
        d_all = dtype(PH.sum(0), nt.sum()); dl = [dtype(PH.sum(0) - PH[p], nt.sum() - nt[p]) for p in range(NPAT)]
        k_all = dtype(PK.sum(0), nt.sum()); kl = [dtype(PK.sum(0) - PK[p], nt.sum() - nt[p]) for p in range(NPAT)]
        H1[(f, tn, "dnoise")] = (d_all, jks(dl), k_all, jks(kl))
        P(f"    {tn} type-level neighbour term (a, W230, raw): d {d_all:+.4f} +- {jks(dl):.4f};  KA4 background-only d {k_all:+.4f} +- {jks(kl):.4f}")
        if f == "canonical":
            check(f"KA4 background-only term consistent with 0 ({tn})", abs(k_all) < 3 * jks(kl), f"{k_all:+.4f} +- {jks(kl):.4f}")
    P(f"    early per-bin data/(A model), lens only vs generous: " + " ".join(f"{a:.2f}/{c:.2f}" for a, c in zip(BASE[('early', f)]['ratio'], e['ratio'])))
    P(f"  [{time.time() - T0:.0f} s]")
RES["H1"] = {"|".join(map(str, k)): {kk: (float(vv) if np.isscalar(vv) else None) for kk, vv in v.items()} if isinstance(v, dict) else v
             for k, v in H1.items()}

# ------------------------------------------------------------------ splits
def zbin(z): return np.clip(np.floor((z - 0.1) / 0.05).astype(int), 0, 7)
def mbin(m): return np.clip(np.floor((m - 9.6) / 0.1).astype(int), 0, 15)
def reweight(sub, typemask, var):
    """weights for lenses in sub so their histogram of var matches the type's."""
    K = int(var.max()) + 1
    w = np.zeros(n); ht = np.bincount(var[typemask], minlength=K).astype(float); hs = np.bincount(var[sub], minlength=K).astype(float)
    ratio = np.where(hs > 0, ht / np.maximum(hs, 1) * hs.sum() / ht.sum(), 0); w[sub] = ratio[var[sub]]; return w
def halves(V, tmask, use_colour=True, seed=0, shuffle=False):
    rg = np.random.default_rng(seed); lab = np.full(n, -1)
    key = (np.floor(lMb / 0.2).astype(np.int64) * 10 ** 6 + np.floor(zl / 0.05).astype(np.int64) * 10 ** 3
           + (np.floor(ur / 0.15).astype(np.int64) if use_colour else 0))
    for kk in np.unique(key[tmask]):
        ii = np.where(tmask & (key == kk))[0]
        if len(ii) < 2: continue
        v = V[ii].copy()
        if shuffle: v = rg.permutation(v)
        o = ii[np.argsort(v + 1e-9 * rg.random(len(ii)), kind="stable")]
        h = len(o) // 2; lab[o[:h]] = 0; lab[o[len(o) - h:]] = 1
        if len(o) % 2: lab[o[h]] = 0
    return lab
def tertiles(V, tmask, rw_var, shuffle_key=None, seed=0):
    lab = np.full(n, -1); e = np.percentile(V[tmask], [100 / 3, 200 / 3])
    lab[tmask] = np.digitize(V[tmask], e)
    if shuffle_key is not None:
        rg = np.random.default_rng(seed)
        for kk in np.unique(shuffle_key[tmask]):
            ii = np.where(tmask & (shuffle_key == kk))[0]; lab[ii] = rg.permutation(lab[ii])
    return lab
def split_fit(lab, tmask, f, cell=None, rw=None, WGx=None):
    cell = LAW[f] if cell is None else cell; out = []
    for v in sorted(set(lab[tmask]) - {-1}):
        sub = tmask & (lab == v); w = reweight(sub, tmask, rw) if rw is not None else None
        out.append(fit(sub, cell, w=w, WGx=WGx))
    return out
def slope(rs, xs):
    A = np.array([r["A"] for r in rs]); s = np.array([r["s"] for r in rs]); x = np.array(xs); wv = 1 / s ** 2
    def sl(a): xm = (wv * x).sum() / wv.sum(); return float((wv * (x - xm) * (a - (wv * a).sum() / wv.sum())).sum() / (wv * (x - xm) ** 2).sum())
    S = sl(A); Sl = np.array([sl(np.array([r["Al"][p] for r in rs])) for p in range(NPAT)])
    return S, jks(Sl)
ZB, MBn = zbin(zl), mbin(lMb)
URB = np.clip(np.floor(ur / 0.15).astype(int), 0, 29)
ZBo, MBo = ZB, MBn                                           # frozen z-only / M_b-only weights (reported beside, A3)
ZB = ZBo * 30 + URB; MBn = MBo * 30 + URB                    # AMENDMENT_A3: joint with colour
SPL = {}
for f in FOOT:
    P(f"\n== splits, footing {f}  [{time.time() - T0:.0f} s]")
    for tn, tm in (("late", LATE), ("early", EARLY)):
        AE = BASE[(tn, f)]["A"]
        # H2 / H4: log M_b tertiles, z-reweighted
        lab = tertiles(lMb, tm, ZB); rs = split_fit(lab, tm, f, rw=ZB)
        xs = [np.average(lMb[tm & (lab == v)], weights=reweight(tm & (lab == v), tm, ZB)[tm & (lab == v)]) for v in range(3)]
        S, Ss = slope(rs, xs); Shalf = 0.5 * (AE - 1) / (max(xs) - min(xs))
        dl = diff(rs[0], BASE[("late", f)])
        SPL[(f, tn, "Mb")] = dict(A=[r["A"] for r in rs], s=[r["s"] for r in rs], chi2=[r["chi2"] for r in rs], x=xs, S=S, Ss=Ss, Shalf=Shalf,
                                  bottom_minus_late=dl, frac=(rs[2]["A"] - rs[0]["A"]) / (rs[2]["A"] - 1))
        P(f"  {tn:5s} log M_b tertiles (z-matched) mean {', '.join(f'{x:.3f}' for x in xs)}: A " +
          ", ".join(f"{r['A']:.3f}+-{r['s']:.3f} (chi2 {r['chi2']:.1f}, N {r['N']})" for r in rs) +
          f" | slope {S:+.3f} +- {Ss:.3f} per dex ({S / Ss:+.2f} sigma); S_half {Shalf:.3f}; bottom - late {dl[0]:+.3f} +- {dl[1]:.3f}")
        rso = split_fit(lab, tm, f, rw=ZBo); xso = [np.average(lMb[tm & (lab == v)], weights=reweight(tm & (lab == v), tm, ZBo)[tm & (lab == v)]) for v in range(3)]
        So, Sso = slope(rso, xso)
        P(f"        (frozen-as-written z-only weights: A " + ", ".join(f"{r['A']:.3f}" for r in rso) + f", slope {So:+.3f} +- {Sso:.3f})")
        # H4: z tertiles, M_b-reweighted
        labz = tertiles(zl, tm, MBn); rz = split_fit(labz, tm, f, rw=MBn)
        xz = [np.average(zl[tm & (labz == v)], weights=reweight(tm & (labz == v), tm, MBn)[tm & (labz == v)]) for v in range(3)]
        Sz, Szs = slope(rz, xz)
        SPL[(f, tn, "z")] = dict(A=[r["A"] for r in rz], s=[r["s"] for r in rz], x=xz, S=Sz, Ss=Szs)
        P(f"  {tn:5s} z tertiles (M_b-matched) mean {', '.join(f'{x:.3f}' for x in xz)}: A " + ", ".join(f"{r['A']:.3f}+-{r['s']:.3f}" for r in rz)
          + f" | slope {Sz:+.3f} +- {Szs:.3f} per unit z ({Sz / Szs:+.2f} sigma)")
        # halves: environment, colour, sSFR
        env = NB_["env"]
        for name, V, uc in (("env", env, True), ("colour", ur, False), ("sSFR", ssfr, True)):
            lb = halves(V, tm, use_colour=uc); r0, r1 = split_fit(lb, tm, f)
            d, s = diff(r1, r0)
            SPL[(f, tn, name)] = dict(A0=r0["A"], A1=r1["A"], s0=r0["s"], s1=r1["s"], d=d, ds=s, N0=r0["N"], N1=r1["N"],
                                      chi0=r0["chi2"], chi1=r1["chi2"])
            P(f"  {tn:5s} {name:6s} halves: low {r0['A']:.3f}+-{r0['s']:.3f} (N {r0['N']}), high {r1['A']:.3f}+-{r1['s']:.3f} (N {r1['N']}) | "
              f"high - low {d:+.3f} +- {s:.3f} ({d / s:+.2f} sigma)")
            if name == "env":
                # H1's predicted rich / poor ratio (bracket a, corrected, W 230)
                nbcell = NBC[(f, 230, "a", "F")]
                d0 = dratio(r0, tm & (lb == 0), nbcell); d1 = dratio(r1, tm & (lb == 1), nbcell)
                obs = r1["A"] / r0["A"]; obss = jks(r1["Al"] / r0["Al"])
                SPL[(f, tn, "env_pred")] = dict(pred=(1 + d1) / (1 + d0), obs=obs, obss=obss, d0=d0, d1=d1)
                P(f"         H1 predicts A_rich / A_poor = {(1 + d1) / (1 + d0):.3f} (d rich {d1:+.4f}, poor {d0:+.4f}); observed {obs:.3f} +- {obss:.3f}")
                nr = NBC[(f, 230, "a", "raw")]; e0 = dratio(r0, tm & (lb == 0), nr); e1 = dratio(r1, tm & (lb == 1), nr)
                SPL[(f, tn, "env_pred_raw")] = dict(pred=(1 + e1) / (1 + e0), d0=e0, d1=e1)
                P(f"         POST HOC: uncorrected bracket (a) W230 predicts A_rich / A_poor = {(1 + e1) / (1 + e0):.3f} (d rich {e1:+.4f}, poor {e0:+.4f})")
                rt0 = fit(tm & (lb == 0), LAW[f] + nr); rt1 = fit(tm & (lb == 1), LAW[f] + nr); dd_ = diff(rt1, rt0)
                P(f"         POST HOC: halves against law + uncorrected neighbours (a, W230): poor {rt0['A']:.3f}+-{rt0['s']:.3f}, rich {rt1['A']:.3f}+-{rt1['s']:.3f}, rich - poor {dd_[0]:+.3f} +- {dd_[1]:.3f}")
                if tn == "early": ENVH = lb

# ------------------------------------------------------------------ MU1 shuffled-label nulls, MU2 planted signals (early types)
P(f"\n== MU1 / MU2 (early types)  [{time.time() - T0:.0f} s]")
MBK = MBn                                                   # cells for z-tertile shuffles (A3)
ZK = ZB                                                     # cells for M_b-tertile shuffles (A3)
for f in FOOT:
    for name in ("env", "colour", "sSFR", "Mb", "z"):
        vals = []
        for sd in range(40):
            if name in ("env", "colour", "sSFR"):
                V = {"env": NB_["env"], "colour": ur, "sSFR": ssfr}[name]
                lb = halves(V, EARLY, use_colour=(name != "colour"), seed=100 + sd, shuffle=True); r0, r1 = split_fit(lb, EARLY, f)
                d, s = diff(r1, r0); vals.append(d / s)
            elif name == "Mb":
                lab = tertiles(lMb, EARLY, ZB, shuffle_key=ZK, seed=100 + sd); rs = split_fit(lab, EARLY, f, rw=ZB)
                xs = SPL[(f, "early", "Mb")]["x"]; S, Ss = slope(rs, xs); vals.append(S / Ss)          # AMENDMENT_A2: real tertile positions
            else:
                lab = tertiles(zl, EARLY, MBn, shuffle_key=MBK, seed=100 + sd); rs = split_fit(lab, EARLY, f, rw=MBn)
                xs = SPL[(f, "early", "z")]["x"]; S, Ss = slope(rs, xs); vals.append(S / Ss)
        vals = np.array(vals); mn, sd_ = float(vals.mean()), float(vals.std(ddof=1))
        check(f"MU1 {f} {name} shuffled null (mean {mn:+.2f}, sd {sd_:.2f})", abs(mn) <= 0.5 and 0.6 <= sd_ <= 1.5, f"40 shuffles")
    # MU2 planted p = 1.3 on (i) rich env half, (ii) low-sSFR half, (iii) top M_b tertile
    Ab = BASE[("early", f)]["A"]
    for name in ("env", "sSFR", "Mb"):
        if name == "Mb":
            lab = tertiles(lMb, EARLY, ZB); tgt = EARLY & (lab == 2)
        else:
            lb = halves(NB_["env"] if name == "env" else ssfr, EARLY); tgt = EARLY & (lb == (1 if name == "env" else 0))
        WGp = WG.copy(); WGp[tgt] += 0.3 * Ab * WW[tgt] * LAW[f][tgt] / (4 * G)
        if name == "Mb":
            r = split_fit(lab, EARLY, f, rw=ZB); rp = split_fit(lab, EARLY, f, rw=ZB, WGx=WGp)
            got = rp[2]["A"] - r[2]["A"]; s = r[2]["s"]
        else:
            r0, r1 = split_fit(lb, EARLY, f); p0, p1 = split_fit(lb, EARLY, f, WGx=WGp)
            got = (p1["A"] - p0["A"]) - (r1["A"] - r0["A"]); got = got if name == "env" else -got; s = diff(r1, r0)[1]
        check(f"MU2 {f} planted {name}", abs(got - 0.3 * Ab) < 2 * s, f"recovered {got:+.3f} vs planted {0.3 * Ab:+.3f} (sigma {s:.3f})")

# ------------------------------------------------------------------ H5 post hoc (ungraded)
P(f"\n== H5 POST HOC (ungraded)  [{time.time() - T0:.0f} s]")
NORTH = ln["dec"][I] > -15
for f in FOOT:
    lb = halves(NB_["env"], EARLY)
    P(f"  {f}: early env halves: KiDS-N share poor {np.mean(NORTH[EARLY & (lb == 0)]):.3f}, rich {np.mean(NORTH[EARLY & (lb == 1)]):.3f}")
    for nm, reg in (("KiDS-N", NORTH), ("KiDS-S", ~NORTH)):
        r0, r1 = fit(EARLY & reg & (lb == 0), LAW[f]), fit(EARLY & reg & (lb == 1), LAW[f]); d, s_ = diff(r1, r0)
        P(f"    env inside {nm}: poor {r0['A']:.3f}+-{r0['s']:.3f} (N {r0['N']}), rich {r1['A']:.3f}+-{r1['s']:.3f} (N {r1['N']}), rich - poor {d:+.3f} +- {s_:.3f}")
    lc = halves(ur, EARLY, use_colour=False)
    for a in (0, 1):
        for c in (0, 1):
            r = fit(EARLY & (lb == a) & (lc == c), LAW[f])
            P(f"    env {'rich' if a else 'poor'} x colour {'red' if c else 'bluer'}: A {r['A']:.3f}+-{r['s']:.3f} chi2 {r['chi2']:.1f} N {r['N']}")
    for a in (0, 1):
        for nm, m in (("sSFR < -15", ssfr < -15), ("sSFR >= -15", ssfr >= -15)):
            r = fit(EARLY & (lb == a) & m, LAW[f])
            P(f"    env {'rich' if a else 'poor'} x {nm}: A {r['A']:.3f}+-{r['s']:.3f} N {r['N']}")
    q = np.full(n, -1); 
    for kk in np.unique(np.floor(lMb / 0.2).astype(int) * 1000 + np.floor(zl / 0.05).astype(int)):
        ii = np.where(EARLY & (np.floor(lMb / 0.2).astype(int) * 1000 + np.floor(zl / 0.05).astype(int) == kk))[0]
        if len(ii) < 4: continue
        o = ii[np.argsort(NB_["env"][ii], kind="stable")]; q[o] = (np.arange(len(o)) * 4) // len(o)
    rq = [fit(EARLY & (q == k), LAW[f]) for k in range(4)]
    P(f"    early env quartiles (M_b, z matched): " + ", ".join(f"{r['A']:.3f}+-{r['s']:.3f} (median env {np.median(NB_['env'][EARLY & (q == k)]):.2e})" for k, r in enumerate(rq)))
    lq = np.full(n, -1)
    for kk in np.unique(np.floor(lMb / 0.2).astype(int) * 1000 + np.floor(zl / 0.05).astype(int)):
        ii = np.where(LATE & (np.floor(lMb / 0.2).astype(int) * 1000 + np.floor(zl / 0.05).astype(int) == kk))[0]
        if len(ii) < 2: continue
        o = ii[np.argsort(NB_["env"][ii], kind="stable")]; lq[o] = (np.arange(len(o)) * 2) // len(o)
    P(f"    median env: early {np.median(NB_['env'][EARLY]):.2e}, late {np.median(NB_['env'][LATE]):.2e}; early poor half {np.median(NB_['env'][EARLY & (lb == 0)]):.2e}, rich {np.median(NB_['env'][EARLY & (lb == 1)]):.2e}")
    nr = NBC[(f, 230, "a", "raw")]
    P(f"  {f}: against law + uncorrected neighbours (a, W230), POST HOC:")
    for nm, m in (("early, sSFR < -15", EARLY & (ssfr < -15)), ("early, sSFR >= -15", EARLY & (ssfr >= -15)),
                  ("early bluer half", EARLY & (lc == 0)), ("early red half", EARLY & (lc == 1)),
                  ("early poor, sSFR >= -15", EARLY & (lb == 0) & (ssfr >= -15)), ("early rich, sSFR >= -15", EARLY & (lb == 1) & (ssfr >= -15)),
                  ("early poor, sSFR < -15", EARLY & (lb == 0) & (ssfr < -15)), ("early rich, sSFR < -15", EARLY & (lb == 1) & (ssfr < -15)),
                  ("late, all", LATE), ("late KiDS-N", LATE & NORTH), ("late KiDS-S", LATE & ~NORTH),
                  ("early KiDS-N", EARLY & NORTH), ("early KiDS-S", EARLY & ~NORTH)):
        r = fit(m, LAW[f] + nr); r0 = fit(m, LAW[f])
        P(f"    {nm:26s}: A_tot {r['A']:.3f}+-{r['s']:.3f} chi2 {r['chi2']:.1f} | lens only {r0['A']:.3f}+-{r0['s']:.3f} | N {r['N']}")
for f in ("canonical",):
    zero = EARLY & (ssfr < -15); rest = EARLY & (ssfr >= -15)
    for nm, m in (("early, LePhare sSFR < -15 (no SF in template)", zero), ("early, sSFR >= -15", rest)):
        r = fit(m, LAW[f]); P(f"  {nm}: A {r['A']:.3f} +- {r['s']:.3f} chi2 {r['chi2']:.1f} N {r['N']}")
    for lo, hi in ((1.6, 1.9), (1.9, 2.0), (2.0, 2.1), (2.1, 2.25), (2.25, 2.4), (2.4, 3.5)):
        m = (ur > lo) & (ur <= hi); r = fit(m, LAW[f])
        P(f"  u-r ({lo}, {hi}]: A {r['A']:.3f} +- {r['s']:.3f} chi2 {r['chi2']:.1f} N {r['N']}  median log M_b {np.median(lMb[m]):.2f}")
    hiz = zl > np.median(zl)
    for nm, m in (("early KiDS-N (dec > -15)", EARLY & (ln["dec"][I] > -15)), ("early KiDS-S", EARLY & (ln["dec"][I] <= -15))):
        r = fit(m, LAW[f]); P(f"  {nm}: A {r['A']:.3f} +- {r['s']:.3f} N {r['N']}")

# ------------------------------------------------------------------ labels
P("\n== LABELS")
allok = all(CHK.values())
LAB = {}
def L(name, f, word, why):
    LAB[(name, f)] = word; P(f"  {name:3s} {f:9s}: {word}  ({why})")
for f in FOOT:
    gen = max(((W, br, co) for W in (230, 460) for br in ("a", "b") for co in ("raw", "F")), key=lambda k: H1[(f, "early") + k]["fc"])
    e = H1[(f, "early") + gen]; l = H1[(f, "late") + gen]
    fcs_all = [H1[(f, "early", W, br, co)]["fc"] for W in (230, 460) for br in ("a", "b") for co in ("raw", "F")]
    tr = e["A"] / l["A"]; trs = jks(e["Al"] / l["Al"])
    if not all(v for k, v in CHK.items() if k.startswith(("R0", "KA", "host"))): w = "NO VERDICT"
    elif e["fcs"] > 0.5: w = "NO POWER"
    elif e["fc"] >= 0.8 and abs(e["A"] - 1) < 2 * e["s"] and abs(tr - 1) < 2 * trs: w = "CARRIES THE EXCESS"
    elif e["fc"] >= 0.2: w = f"CARRIES PART (f_c {min(fcs_all):+.2f} to {max(fcs_all):+.2f})"
    else: w = "DOES NOT CARRY IT"
    L("H1", f, w, f"generous {gen}: f_c {e['fc']:+.3f} +- {e['fcs']:.3f}, range over brackets {min(fcs_all):+.3f} to {max(fcs_all):+.3f}")
    m = SPL[(f, "early", "Mb")]; S, Ss, Sh = m["S"], m["Ss"], m["Shalf"]; bl, bls = m["bottom_minus_late"]
    base_ok = all(v for k, v in CHK.items() if k.startswith(("R0", "host")))
    ok_for = lambda names: base_ok and all(v for k, v in CHK.items() if k.startswith("MU") and f" {f} " in k and any(f" {nm} " in k for nm in names))
    okmu = ok_for(["Mb"])                                              # H2 rests on the M_b tertile null and plant
    if not okmu: w = "NO VERDICT"
    elif S > 2 * Ss and abs(bl) < 2 * bls: w = "CARRIES THE EXCESS"
    elif S > 2 * Ss: w = f"CARRIES PART (fraction {m['frac']:.2f})"
    elif S + 2 * Ss < Sh: w = "DOES NOT CARRY IT"
    else: w = "NO POWER"
    L("H2", f, w, f"S_E {S:+.3f} +- {Ss:.3f}, S_half {Sh:.3f}, bottom - late {bl:+.3f} +- {bls:.3f}")
    h = SPL[(f, "early", "sSFR")]; dA = -h["d"]                                      # low - high
    okmu = ok_for(["sSFR"])
    w = "NO VERDICT" if not okmu else (f"CARRIES PART (fraction {dA / (2 * (BASE[('early', f)]['A'] - 1)):.2f})" if dA > 2 * h["ds"] else "NO POWER")
    L("H3", f, w, f"proxy sSFR: A_low - A_high {dA:+.3f} +- {h['ds']:.3f}; dispersion arm: feasibility gate")
    dev = {"Mb": abs(S) / Ss, "z": abs(SPL[(f, 'early', 'z')]['S']) / SPL[(f, 'early', 'z')]['Ss'],
           "env": abs(SPL[(f, 'early', 'env')]['d']) / SPL[(f, 'early', 'env')]['ds'], "colour": abs(SPL[(f, 'early', 'colour')]['d']) / SPL[(f, 'early', 'colour')]['ds']}
    nd = sum(v >= 2.5 for v in dev.values())
    okmu = ok_for(["env", "colour", "Mb", "z"])
    if not okmu: w = "NO VERDICT"
    elif nd == 0 and S + 2 * Ss < Sh: w = "CARRIES THE EXCESS"
    elif nd == 0: w = "NO POWER"
    elif nd == 1: w = "CARRIES PART"
    else: w = "DOES NOT CARRY IT"
    L("H4", f, w, "deviations (sigma) " + ", ".join(f"{k} {v:.2f}" for k, v in dev.items()) + f"; M_b slope excludes S_half: {S + 2 * Ss < Sh}")
RES["labels"] = {f"{k[0]}|{k[1]}": v for k, v in LAB.items()}
RES["splits"] = {"|".join(k): {kk: (vv if not isinstance(vv, np.ndarray) else vv.tolist()) for kk, vv in v.items()} for k, v in SPL.items()}
RES["checks"] = CHK
P(f"\nall checks pass: {all(CHK.values())}   [{time.time() - T0:.0f} s]")
json.dump(RES, open(os.path.join(HERE, "sls1_grade.json"), "w"), indent=1, default=lambda o: o.tolist() if isinstance(o, np.ndarray) else float(o))
open(os.path.join(HERE, "sls1_grade.out"), "w").write("\n".join(OUT) + "\n")
