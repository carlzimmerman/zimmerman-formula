#!/usr/bin/env python3
"""KESC1 (criteria FROZEN_CRITERIA.md, committed alone first): kappa from the Milky Way's escape-speed curve and from the
LMC's disc, FORECAST AND FEASIBILITY. KDR4's model (kdr4_scan.py, CFG553's RM-v form B curve, nu_mono) is imported
read-only; a0 = A0[footing] x kappa / 0.5. No new data; the frozen DR4 curve file is read for its R and sigma_stat only.
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 and P9 stay ADOPTED. Adopts nothing.

  nice -n 17 python3 -I -B kesc1.py --checks         K1-K4 only -> kesc1_checks.out
  nice -n 17 python3 -I -B kesc1.py                  checks K1-K4, then sections 1-6, twin T1; -> kesc1.out, kesc1.json
  KESC1_MUTATE=1 nice -n 17 python3 -I -B kesc1.py   twin T2 (a0 ~ kappa^2 in the fit model): K2 must fail; -> kesc1_checks_MUTATE1.out
"""
import os, sys, io, json, math, contextlib, warnings, importlib.util
sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
warnings.filterwarnings("ignore")
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = os.environ.get("KESC1_MUTATE", "0")
CHECKS_ONLY = "--checks" in sys.argv
OUTNAME = "kesc1_checks_MUTATE1.out" if MUT == "1" else ("kesc1_checks.out" if CHECKS_ONLY else "kesc1.out")
_OUT = open(os.path.join(HERE, OUTNAME), "w")


def P(s=""):
    print(s, flush=True); _OUT.write(str(s) + "\n"); _OUT.flush()


# ------------------------------------------------------------------ KDR4's model, read-only
_spec = importlib.util.spec_from_file_location("kdr4_ro", os.path.join(ROOT, "closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/kdr4_scan.py"))
K = importlib.util.module_from_spec(_spec)
with contextlib.redirect_stdout(io.StringIO()):
    _spec.loader.exec_module(K)
G, A0, RS, Mtab, nu_mono, b1mix, ZC0 = K.G, K.A0, K.RS, K.Mtab, K.nu_mono, K.b1mix, K.ZC0   # G kpc (km/s)^2 / Msun; A0 (km/s)^2 / kpc
FOOTS = ("canonical", "alt")
KPC_M = 3.0857e19
A0_SI = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
TO_SI = 1e6 / KPC_M                                        # (km/s)^2/kpc -> m/s^2
R0 = 8.122
RJ = float(K.GR.Rc[-1])                                  # DEPARTURE D1: RM-v at every radius of its grid (was min(40, grid edge))
MB_CEN, MSTAR_CEN = 6.6814e10, 5.43e10
G_EXT_SI = 1.1913e-12
G_EXT = G_EXT_SI / TO_SI
MHOT, RHOT, PHOT = 4.3e10, 250.0, 1.5
S_PRI, H_PRI, T_PRI = 0.105, 1.0, 1.0
CONVS = ("E1", "E2", "E3", "E4")
RTAB = [8.122, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 70.0, 100.0]
X8, X2050 = [8.122], [20.0, 30.0, 40.0, 50.0]
SCEN = {"X8": X8, "X2050": X2050, "Xall": X8 + X2050}
ERRS = (0.03, 0.05, 0.10)
RGRID = np.geomspace(5.0, 3000.0, 6000)
TRAPZ = getattr(np, "trapezoid", None) or np.trapz
_MIX = {}


def mix_of(s):
    k = round(float(s), 8)
    if k not in _MIX:
        _MIX[k] = b1mix(s)[0]
    return _MIX[k]


def a0_of(kappa, foot, mut=False):
    return A0[foot] * ((kappa / 0.5) ** 2 if mut else kappa / 0.5)


def mhot(r, h):
    r = np.asarray(r, float)
    return h * MHOT * np.minimum(r / RHOT, 1.0) ** PHOT


def nu(y):
    return nu_mono(np.maximum(np.asarray(y, float), 1e-300))


def dnu(y):
    s = math.sqrt(y); ex = math.exp(-s); n = 1.0 / (1.0 - ex); return -n * n * ex / (2 * s)


def g_in(mix, a0, R, h):
    """KDR4's RM-v in-plane radial field (vc^2/R), with the corona term; equals vc_rmv^2/R at h = 0."""
    R = np.asarray(R, float)
    g = np.abs(mix.gNplane) + G * mhot(RS, h) / RS ** 2
    Mc = RS * (RS * nu_mono(g / a0) * g) / G - (mix.Menc + mhot(RS, h))
    z = np.full_like(R, ZC0)
    dR = sum(c * b.m.gRz(R, z)[0] for b, c in mix.parts)
    r = np.sqrt(R ** 2 + z ** 2)
    return dR + G * mhot(R, h) / R ** 2 + G * Mtab(Mc, r) / r ** 2 * R / r


def mb_of(s, h=0.0):
    return MB_CEN + (s - 1.0) * MSTAR_CEN


def g_out(r, a0, s, h):
    r = np.asarray(r, float)
    gN = G * (mb_of(s) + mhot(r, h)) / r ** 2
    return nu(gN / a0) * gN


def e_N(a0):
    x = G_EXT / a0
    return math.exp(brentq(lambda le: math.log(float(nu(math.exp(le))) * math.exp(le)) - math.log(x), -40, 5))


def take(a0, s, h):
    e = e_N(a0); Mt = mb_of(s) + h * MHOT
    rt = math.sqrt(G * Mt / (e * a0)); Ms = (float(nu(e)) + e * dnu(e) / 3.0) * Mt
    return e, rt, Ms


class Pot:
    """cumulative int g dr on RGRID for one (kappa, footing, s, h)."""

    def __init__(self, kappa, foot, s=1.0, h=0.0, mut=False):
        self.a0 = a0_of(kappa, foot, mut); self.s, self.h = s, h
        mix = mix_of(s)
        inner = RGRID <= RJ
        g = np.empty_like(RGRID)
        g[inner] = g_in(mix, self.a0, RGRID[inner], h)
        g[~inner] = g_out(RGRID[~inner], self.a0, s, h)
        self.g = g
        lr = np.log(RGRID); f = g * RGRID
        self.I = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(lr))])
        self.e, self.rt, self.Ms = take(self.a0, s, h)

    def Iat(self, r):
        return np.interp(np.log(r), np.log(RGRID), self.I)

    def vesc(self, R, conv):
        R = np.atleast_1d(np.asarray(R, float))
        if conv in ("E1", "E2"):
            ro = self.rt
        else:
            ro = 300.0 if conv == "E3" else 460.0
        v2 = 2 * (self.Iat(ro) - self.Iat(R))
        if conv == "E1":
            v2 = v2 + 2 * G * self.Ms / self.rt
        return np.sqrt(v2)


# ------------------------------------------------------------------ the DR4 curve: R and sigma_stat only (no V enters a model)
_A = json.load(open(os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json")))
_RC = np.array(_A["curve"]["R"]) * 8.122 / float(_A.get("R0_kpc", 8.178))
_ST = np.array(_A["curve"]["sigma_stat"]); _VD = np.array(_A["curve"]["V"])
_keep = (_RC >= 5.0) & (_RC <= 27.0)
CR, CST, CVD = _RC[_keep], _ST[_keep], _VD[_keep]
FLOOR, NORM = 0.02, 0.03


def vcurve(kappa, foot, s, h, R):
    return np.sqrt(np.maximum(R * g_in(mix_of(s), a0_of(kappa, foot), R, h), 0))


def ccov(M, st, norm=None, floor=None):
    norm = NORM if norm is None else norm; floor = FLOOR if floor is None else floor
    u = norm * M
    return np.diag(st ** 2 + (floor * M) ** 2) + np.outer(u, u)


def fisher_curve(foot, R=None, st=None, norm=None, floor=None):
    """F over (ln kappa, ln s, h) at the fiducial, KDR4's covariance with the model in place of V."""
    R = CR if R is None else R; st = CST if st is None else st
    M0 = vcurve(0.5, foot, 1.0, 0.0, R)
    d = 0.02
    J = np.vstack([(vcurve(0.5 * math.exp(d), foot, 1.0, 0.0, R) - vcurve(0.5 * math.exp(-d), foot, 1.0, 0.0, R)) / (2 * d),
                   (vcurve(0.5, foot, math.exp(d), 0.0, R) - vcurve(0.5, foot, math.exp(-d), 0.0, R)) / (2 * d),
                   (vcurve(0.5, foot, 1.0, 0.25, R) - vcurve(0.5, foot, 1.0, -0.25, R)) / 0.5]).T
    return J.T @ np.linalg.solve(ccov(M0, st, norm, floor), J)


def sig0(F, prior_diag):
    """sigma of parameter 0 after adding Gaussian priors (inf = flat, 0 = fixed)."""
    F = F.copy(); keep = [0]
    for i, p in enumerate(prior_diag):
        if i == 0:
            continue
        if p == 0:
            continue
        keep.append(i)
        if np.isfinite(p):
            F[i, i] += 1.0 / p ** 2
    Fk = F[np.ix_(keep, keep)]
    return float(math.sqrt(np.linalg.inv(Fk)[0, 0])), Fk, keep


def ellipse(F, prior_diag):
    s0, Fk, keep = sig0(F, prior_diag)
    C = np.linalg.inv(Fk)
    if 1 in keep:
        j = keep.index(1); return s0, float(math.sqrt(C[j, j])), float(C[0, j] / math.sqrt(C[0, 0] * C[j, j]))
    return s0, float("nan"), float("nan")


# ------------------------------------------------------------------ escape Fisher
def esc_derivs(foot):
    """d ln v_esc / d(ln kappa, ln s, h) under E1 at every R of RTAB, and Delta_conv."""
    d = 0.02
    P0 = Pot(0.5, foot)
    base = {c: np.log(P0.vesc(RTAB, c)) for c in CONVS}
    pk, mk = Pot(0.5 * math.exp(d), foot), Pot(0.5 * math.exp(-d), foot)
    ps, ms = Pot(0.5, foot, s=math.exp(d)), Pot(0.5, foot, s=math.exp(-d))
    ph, mh = Pot(0.5, foot, h=0.25), Pot(0.5, foot, h=-0.25)
    D = {}
    for c in CONVS:
        D[c] = dict(k=(np.log(pk.vesc(RTAB, c)) - np.log(mk.vesc(RTAB, c))) / (2 * d),
                    s=(np.log(ps.vesc(RTAB, c)) - np.log(ms.vesc(RTAB, c))) / (2 * d),
                    h=(np.log(ph.vesc(RTAB, c)) - np.log(mh.vesc(RTAB, c))) / 0.5)
    L = np.vstack([base[c] for c in CONVS])
    dconv = (L.max(0) - L.min(0)) / 2.0
    return P0, base, D, dconv


def fisher_esc(D, dconv, radii, err, conv="E1"):
    idx = [RTAB.index(r) for r in radii]
    J = np.vstack([D[conv]["k"][idx], D[conv]["s"][idx], D[conv]["h"][idx], dconv[idx]]).T
    return J.T @ J / err ** 2


def pad3to4(F3):
    F = np.zeros((4, 4)); F[:3, :3] = F3; return F


# ------------------------------------------------------------------ checks
def checks():
    ok = []
    PS = json.load(open(os.path.join(ROOT, "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json")))
    R2 = np.arange(5.0, 27.0 + 1e-9, 1.0)
    for f in FOOTS:
        sealed = np.array(PS["predictions"][f]["RMv"]["B1_s1"]["P2"]["Vc"])
        mine = vcurve(0.5, f, 1.0, 0.0, R2)
        dev = float(np.max(np.abs(mine / sealed - 1)))
        ok.append(dev < 1e-6); P(("PASS" if ok[-1] else "FAIL") + f" K1 [{f}] wrapper at kappa 1/2, s 1, h 0 vs CFG553 sealed P2 V_c: max rel dev {dev:.2e} (< 1e-6)")
    kg = np.round(np.arange(0.300, 0.800 + 1e-9, 0.0025), 4)
    Rx = np.array(SCEN["Xall"])
    for f in FOOTS:
        dat = np.log(Pot(0.60, f).vesc(Rx, "E1"))                      # truth with the linear law, independent of MUT
        c2 = np.array([np.sum(((np.log(Pot(k, f, mut=(MUT == "1")).vesc(Rx, "E1")) - dat) / 0.05) ** 2) for k in kg])
        kb = float(kg[np.argmin(c2)])
        ok.append(abs(kb - 0.60) <= 0.005); P(("PASS" if ok[-1] else "FAIL") + f" K2 [{f}] planted kappa 0.60 (E1, Xall, 5 %) recovered {kb:.4f} (within 0.005)")
    for f in FOOTS:                                                   # K3 as restated in DEPARTURE D1
        a0 = a0_of(0.5, f); rr = np.array([40.0, 100.0, 300.0, 800.0])
        rat = g_in(mix_of(1.0), a0, rr, 0.0) / g_out(rr, a0, 1.0, 0.0)
        ok.append(abs(rat[1] - 1) < 0.02); P(("PASS" if ok[-1] else "FAIL") + f" K3 [{f}] RM-v / spherical law at 100 kpc {rat[1]:.4f} (within 2 %);"
                                             f" at 40 / 300 / 800 kpc {rat[0]:.4f} / {rat[2]:.4f} / {rat[3]:.4f}")
    if MUT != "1":
        ref = {"canonical": 0.155, "alt": 0.153}
        for f in FOOTS:
            s, _, _ = sig0(fisher_curve(f), [None, 0, 0])
            ok.append(abs(s / ref[f] - 1) < 0.25); P(("PASS" if ok[-1] else "FAIL") + f" K4 [{f}] curve Fisher, s and h fixed: sigma(kappa)/kappa {s:.4f} vs KDR4's {ref[f]:.3f} (within 25 %)")
    P(f"{sum(ok)}/{len(ok)} checks pass" + (" (KESC1_MUTATE=1: K2 must fail)" if MUT == "1" else ""))
    return all(ok)


# ------------------------------------------------------------------ main
def rivals():
    c = 2.99792458e8; Mpc = 3.0856775814913673e22; H0 = 67.4e3 / Mpc; OL = 0.685
    DEN_L, DEN_C = 2 * 9.3603e-11, 2 * 1.1312e-10
    a_mil = c * H0 / (2 * math.pi); a_hor = a_mil * math.sqrt(OL)
    return {"canonical": {"1/sqrt(pi)": 1 / math.sqrt(math.pi), "0.6": 0.6, "cH0/2pi": a_mil / DEN_L, "cH_Lambda/2pi": a_hor / DEN_L},
            "alt": {"1/sqrt(pi)": 1 / math.sqrt(math.pi), "0.6": 0.6, "cH0/2pi": a_mil / DEN_C}}


def word_esc(r):
    return "SHARPER THAN THE CURVE" if r < 0.8 else ("COMPARABLE" if r <= 1.25 else "WEAKER")


def lmc_section(RES):
    P("\n" + "=" * 110); P("5. ROUTE (2): THE LMC, arithmetic in SI (inputs: record RFX1; TEXTBOOK values labelled PROVISIONAL)"); P("=" * 110)
    G_SI, MSUN = 6.674e-11, 1.989e30
    ML, D, W = 3.2e9, 49.08, 320.1
    VTB = {1.0: 40.0, 4.0: 90.0, 8.0: 92.0}; RD = 1.5; INC = math.radians(30.0)
    NPZ = np.load(os.path.join(ROOT, "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz"), allow_pickle=True)
    LMG = NPZ["LMG"]; ZG = NPZ["ZG"]; IV = list(NPZ["variants"]).index("c"); IZ = int(np.argmin(abs(ZG)))
    out = {}
    Rl = np.arange(1.0, 8.0 + 1e-9, 1.0)

    def mb_lmc(R, M):
        x = np.asarray(R, float) / RD; return M * (1 - (1 + x) * np.exp(-x))

    def v_iso(R, a0, M):
        gN = G * mb_lmc(R, M) / R ** 2; return np.sqrt(R * nu(gN / a0) * gN)

    MU = np.linspace(-1.0, 1.0, 4001)

    def v_efe(R, a0, M, eN):
        R = np.atleast_1d(R); res = []
        for r in R:
            gb = G * float(mb_lmc(r, M)) / r ** 2 / a0
            gm = np.sqrt(gb * gb + eN * eN + 2 * gb * eN * MU)
            geff = float(TRAPZ(nu(gm) * (gb + eN * MU), MU) / 2.0) * a0
            res.append(math.sqrt(max(r * geff, 0)))
        return np.array(res)

    def v_S(R, a0, M, RA):
        R = np.atleast_1d(R); gN = G * mb_lmc(R, M) / R ** 2
        return np.where(R <= RA, np.sqrt(R * nu(gN / a0) * gN), np.sqrt(R * gN))

    def gmw(kappa, f):
        a0 = a0_of(kappa, f); return float(g_in(mix_of(1.0), a0, np.array([D]), 0.0)[0]), a0   # D1: RM-v in-plane field at 49.08 kpc

    for f in FOOTS:
        g, a0 = gmw(0.5, f)
        eN = math.exp(brentq(lambda le: math.log(float(nu(math.exp(le))) * math.exp(le)) - math.log(g / a0), -40, 5))
        Vmw = math.sqrt(g * D)
        gint = {R: v ** 2 / R for R, v in VTB.items()}
        RA_b = 2 * G * ML / W ** 2; RA_d = 2 * (VTB[8.0] ** 2 * 8.0) / W ** 2
        gpar = G * ML / (RD * W ** 2)
        Om2 = (Vmw / D) ** 2
        def rj(mfun):
            r = 5.0
            for _ in range(200):
                r = (G * mfun(r) / (2 * Om2)) ** (1 / 3)
            return r
        rj_law = rj(lambda r: r * r * float(nu(G * mb_lmc(r, ML) / r ** 2 / a0)) * G * float(mb_lmc(r, ML)) / r ** 2 / G)
        rj_bar = rj(lambda r: float(mb_lmc(r, ML)))
        R3T = np.log10(NPZ["R3_kpc"][list(NPZ["foots"]).index(f), IV, :, IZ]); FIT = np.polyfit(LMG, R3T, 1)
        def R3(lM):
            return float(10 ** np.interp(lM, LMG, R3T)) if LMG[0] <= lM <= LMG[-1] else float(10 ** np.polyval(FIT, lM))
        r3_l, r3_mw = R3(math.log10(ML)), R3(10.825)
        vi = v_iso(Rl, a0, ML); vk = v_efe(Rl, a0, ML, eN); vs = v_S(Rl, a0, ML, RA_b)
        P(f"\n[{f}] a0 {A0_SI[f]:.4e} m/s^2 at kappa 1/2")
        P(f"  (a) Milky Way field at {D} kpc: {g * TO_SI:.3e} m/s^2 = {g / a0:.3f} a0 (V_c {Vmw:.1f} km/s); e_N there {eN:.4f}")
        for R in VTB:
            P(f"  (b) LMC internal field at {R:.0f} kpc (TEXTBOOK v {VTB[R]:.0f} km/s): {gint[R] * TO_SI:.3e} m/s^2 = {gint[R] / a0:.3f} a0;"
              f" Milky Way / internal = {g / gint[R]:.2f}")
        P(f"  (d) speed through the Milky Way's field {W} km/s; R_A = 2GM/w^2: baryons {RA_b:.3f} kpc, dynamical (8 kpc, TEXTBOOK) {RA_d:.2f} kpc;"
          f" gpar = {gpar:.3f} (XF2's LOST cell: gpar 0.09)")
        P(f"  (e) Jacobi radius (flat-curve form, crude): law mass {rj_law:.1f} kpc, baryons only {rj_bar:.1f} kpc")
        P(f"  (f) R_3: LMC (log M_b {math.log10(ML):.3f}) {r3_l:.1f} kpc; Milky Way (log 10.825) {r3_mw:.2f} kpc (KA: 99.49 / 99.45); LMC at {D} kpc is inside the Milky Way's R_3")
        P("      R [kpc]   isolated law   reading K (law + MW external field)   reading S (Newtonian beyond R_A)   TEXTBOOK")
        for i, R in enumerate(Rl):
            P(f"      {R:5.1f}      {vi[i]:6.1f}            {vk[i]:6.1f}                             {vs[i]:6.1f}                  {VTB.get(R, float('nan')):5.0f}")
        # kappa sensitivity and Fisher, per reading
        d = 0.02

        def lnv_K(lk, lM=0.0, lg=0.0):
            kap = 0.5 * math.exp(lk); gg, aa = gmw(kap, f); gg *= math.exp(lg)
            ee = math.exp(brentq(lambda le: math.log(float(nu(math.exp(le))) * math.exp(le)) - math.log(gg / aa), -40, 5))
            return np.log(v_efe(Rl, aa, ML * math.exp(lM), ee))

        def lnv_S(lk, lM=0.0):
            kap = 0.5 * math.exp(lk); aa = a0_of(kap, f); return np.log(v_S(Rl, aa, ML * math.exp(lM), RA_b))

        res_f = dict(g_mw_a0=g / a0, e_N=eN, V_mw=Vmw, g_int_a0={str(R): gint[R] / a0 for R in VTB}, ratio_mw_int={str(R): g / gint[R] for R in VTB},
                     R_A_baryons=RA_b, R_A_dyn=RA_d, gpar=gpar, r_J_law=rj_law, r_J_bar=rj_bar, R3_lmc=r3_l, R3_mw=r3_mw,
                     v_iso=vi.tolist(), v_K=vk.tolist(), v_S=vs.tolist())
        for name, fn, terms in (("K", lnv_K, ("M", "i", "g", "neq", "bar")), ("S", lnv_S, ("M", "i", "neq", "bar"))):
            dk = (fn(d) - fn(-d)) / (2 * d)
            cols = {"k": dk, "M": (fn(0.0, d) - fn(0.0, -d)) / (2 * d),
                    "i": np.full_like(Rl, -1.0 / math.tan(INC)), "neq": (Rl >= 4.0).astype(float), "bar": (Rl == 1.0).astype(float)}
            if name == "K":
                cols["g"] = (fn(0.0, 0.0, d) - fn(0.0, 0.0, -d)) / (2 * d)
            pri = {"M": 0.30, "i": math.radians(5.0), "g": 0.10, "neq": 0.05, "bar": 0.20}

            def sk(use, pri=pri):
                if np.max(np.abs(cols["k"])) < 1e-6:
                    return float("inf")
                names = ["k"] + list(use)
                J = np.vstack([cols[n] for n in names]).T; F = J.T @ J / 0.05 ** 2
                for j, n in enumerate(names[1:], 1):
                    F[j, j] += 1 / pri[n] ** 2
                return float(math.sqrt(np.linalg.inv(F)[0, 0]))
            stat = sk(()); alone = {t: sk((t,)) for t in terms}; allt = sk(terms)
            P(f"  reading {name}: d ln v / d ln kappa at 1..8 kpc: " + " ".join(f"{x:+.3f}" for x in dk))
            P(f"    sigma(kappa)/kappa, 5 % errors at 1-8 kpc: statistical only {stat:.3f}; with each term alone: "
              + ", ".join(f"{t} {alone[t]:.3f}" for t in terms) + f"; all terms {allt:.3f}")
            res_f["reading_" + name] = dict(dlnv_dlnk=dk.tolist(), stat=stat, alone=alone, all=allt)
            if name == "K":
                pri2 = dict(pri); pri2["i"] = math.radians(1.0); pri2["M"] = 0.10
                tight = sk(terms, pri2)
                P(f"    [D2, information] reading K, all terms with inclination prior 1 deg and mass prior 10 %: {tight:.3f}")
                res_f["reading_K"]["D2_tight"] = tight
        out[f] = res_f
    # word
    def kdep(rd):
        return any(abs(x) >= 0.05 for x, R in zip(rd["dlnv_dlnk"], Rl) if R >= 4.0)
    usable = {f: [n for n in ("K", "S") if kdep(out[f]["reading_" + n]) and out[f]["reading_" + n]["all"] <= 0.5] for f in FOOTS}
    mwi = {f: (out[f]["ratio_mw_int"]["8.0"] < 0.1 and out[f]["r_J_law"] > 8.0) for f in FOOTS}
    agree = {f: all(abs(out[f]["v_K"][i] / out[f]["v_S"][i] - 1) <= 0.10 for i in (3, 7)) for f in FOOTS}
    words = {}
    for f in FOOTS:
        if not usable[f]:
            words[f] = "NOT A KAPPA ROUTE"
        elif agree[f] and mwi[f] and out[f]["reading_K"]["all"] <= RES["curve_sigma"][f]:
            words[f] = "A CLEAN ROUTE"
        else:
            words[f] = "A ROUTE THAT FIRST NEEDS THE FRAME QUESTION"
        P(f"\n  [{f}] Milky-Way-independent: {'HOLDS' if mwi[f] else 'DOES NOT HOLD'} (MW/internal at 8 kpc {out[f]['ratio_mw_int']['8.0']:.2f}, r_J {out[f]['r_J_law']:.1f} kpc);"
          f" readings agree within 10 % at 4 and 8 kpc: {agree[f]}; readings usable for kappa (dependence and sigma <= 0.5): {usable[f] or 'none'}")
        P(f"  [{f}] LMC WORD: **{words[f]}**")
    out["words"] = words; out["mw_independent"] = mwi; out["readings_agree"] = agree
    return out


def main():
    P("KESC1: kappa from the Milky Way's escape-speed curve and from the LMC; FORECAST AND FEASIBILITY" + (" [KESC1_MUTATE=1]" if MUT == "1" else ""))
    P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    P(f"Model: KDR4's RM-v (kdr4_scan.py, read-only), nu_mono, at every radius to {RJ:.0f} kpc (D1); g_ext {G_EXT_SI:.4e} m/s^2 (actual field)")
    P("\n--- checks K1-K4" + (" (twin T2)" if MUT == "1" else ""))
    good = checks()
    if MUT == "1" or CHECKS_ONLY:
        return 0 if good else 1
    if not good:
        P("NOT READY: a known answer failed; no forecast or word printed."); return 1
    RES = {"checks": "pass"}
    RV = rivals()
    P("\n" + "=" * 110); P("1. ESCAPE SPEED v_esc(R) [km/s] by convention, kappa, footing"); P("=" * 110)
    tab = {}
    for f in FOOTS:
        tab[f] = {}
        for kap in (0.40, 0.45, 0.50, 0.55, 0.60):
            Pk = Pot(kap, f)
            tab[f][str(kap)] = {c: Pk.vesc(RTAB, c).tolist() for c in CONVS}
            tab[f][str(kap)]["r_take"] = Pk.rt; tab[f][str(kap)]["e_N"] = Pk.e; tab[f][str(kap)]["M_sat"] = Pk.Ms
            P(f"[{f}] kappa {kap:.2f}: e_N {Pk.e:.6f}, r_take {Pk.rt:.0f} kpc, M_sat {Pk.Ms / 1e11:.1f}e11 Msun")
            for c in CONVS:
                P(f"     {c}: " + "  ".join(f"{R:g}:{v:.0f}" for R, v in zip(RTAB, tab[f][str(kap)][c])))
        P0 = Pot(0.5, f)
        vc = np.sqrt(RGRID * P0.g)
        P(f"[{f}] v_c at kappa 1/2 (information): " + "  ".join(f"{R:g}:{np.interp(R, RGRID, vc):.1f}" for R in RTAB))
        P(f"[{f}] E1 speed to climb from 30 kpc to infinity: {math.sqrt(2 * (P0.Iat(P0.rt) - P0.Iat(30.0)) + 2 * G * P0.Ms / P0.rt):.0f} km/s"
          f" (DPR1 row 14, different model: {'490' if f == 'canonical' else '507'}; information, no check)")
    RES["vesc_table"] = tab

    P("\n" + "=" * 110); P("1b. SENSITIVITIES at kappa 1/2, s 1, h 0 (d ln v_esc / d ln kappa, d ln s, dh per MB15 corona; Delta_conv)"); P("=" * 110)
    DER = {}
    for f in FOOTS:
        P0, base, D, dconv = esc_derivs(f)
        DER[f] = (D, dconv)
        P(f"[{f}]   R:         " + "".join(f"{R:>8g}" for R in RTAB))
        for c in CONVS:
            P(f"   {c} dlnv/dlnk " + "".join(f"{x:8.3f}" for x in D[c]["k"]))
        P(f"   E1 dlnv/dlns " + "".join(f"{x:8.3f}" for x in D["E1"]["s"]))
        P(f"   E1 dlnv/dh   " + "".join(f"{x:8.3f}" for x in D["E1"]["h"]))
        P(f"   Delta_conv   " + "".join(f"{x:8.3f}" for x in dconv))
        RES.setdefault("sens", {})[f] = {c: {k: v.tolist() for k, v in D[c].items()} for c in CONVS}
        RES["sens"][f]["Delta_conv"] = dconv.tolist()

    P("\n" + "=" * 110); P("2-3. FORECAST: escape against the curve (priors: ln s 0.105, h 1, t 1)"); P("=" * 110)
    RES["curve_sigma"], RES["esc"], RES["joint"], RES["twin_T1"] = {}, {}, {}, {}
    t1_ok = True
    FC = {}
    for f in FOOTS:
        Fc = pad3to4(fisher_curve(f)); FC[f] = Fc
        sc, ss, rho = ellipse(Fc, [None, S_PRI, H_PRI, 0])
        sc_flat, ss_flat, rho_flat = ellipse(Fc, [None, np.inf, H_PRI, 0])
        RES["curve_sigma"][f] = sc
        P(f"[{f}] curve (KDR4's errors): sigma(kappa)/kappa {sc:.4f} with the census prior; {sc_flat:.4f} with no prior on s"
          f" (ellipse: sigma ln s {ss_flat:.3f}, corr {rho_flat:+.3f})")
        D, dconv = DER[f]
        RES["esc"][f] = {}
        for nm, radii in SCEN.items():
            for e in ERRS:
                Fe = fisher_esc(D, dconv, radii, e)
                se, _, _ = ellipse(Fe, [None, S_PRI, H_PRI, T_PRI])
                se0, _, _ = ellipse(Fe, [None, S_PRI, H_PRI, 0])
                t1 = bool(se0 < se); t1_ok = t1_ok and t1
                r = se / sc
                RES["esc"][f][f"{nm}_{int(e * 100)}"] = dict(sigma=se, sigma_conv_known=se0, ratio=r, word=word_esc(r))
                P(f"   {nm:5s} {int(e * 100):2d} %: escape sigma(kappa)/kappa {se:.4f} (convention known: {se0:.4f}; T1 {'ok' if t1 else 'FAIL'});"
                  f" ratio to curve {r:.2f} -> {word_esc(r)}")
        Fe = fisher_esc(D, dconv, SCEN["Xall"], 0.05)
        one = {n: ellipse(Fe, pr)[0] for n, pr in (("s only", [None, S_PRI, 0, 0]), ("h only", [None, 0, H_PRI, 0]), ("t only", [None, 0, 0, T_PRI]), ("none", [None, 0, 0, 0]))}
        P(f"   [D2, information] escape Xall 5 %, one nuisance free at a time: " + ", ".join(f"{k} {v:.4f}" for k, v in one.items()))
        RES.setdefault("D2", {}).setdefault(f, {})["esc_one_nuisance"] = one
        se_flat, sse, rhoe = ellipse(Fe, [None, np.inf, H_PRI, T_PRI])
        Fj = Fc + Fe
        sj_flat, ssj, rhoj = ellipse(Fj, [None, np.inf, H_PRI, T_PRI])
        sj, _, _ = ellipse(Fj, [None, S_PRI, H_PRI, T_PRI])
        q = sj_flat / sc_flat
        wd = "BREAKS IT" if q <= 0.5 else ("PARTLY" if q <= 0.8 else "DOES NOT")
        P(f"[{f}] ellipses, no prior on s (h, t priors kept): curve (sig ln k {sc_flat:.3f}, sig ln s {ss_flat:.3f}, corr {rho_flat:+.3f});"
          f" escape Xall 5 % ({se_flat:.3f}, {sse:.3f}, {rhoe:+.3f}); joint ({sj_flat:.3f}, {ssj:.3f}, {rhoj:+.3f})")
        P(f"[{f}] joint with census prior: sigma(kappa)/kappa {sj:.4f}; degeneracy q = {q:.3f} -> **{wd}**")
        P(f"[{f}] HEADLINE (Xall, 5 %): **{RES['esc'][f]['Xall_5']['word']}** (ratio {RES['esc'][f]['Xall_5']['ratio']:.2f})")
        RES["joint"][f] = dict(curve_flat=[sc_flat, ss_flat, rho_flat], esc_flat=[se_flat, sse, rhoe], joint_flat=[sj_flat, ssj, rhoj],
                               joint_prior=sj, q=q, word=wd)
    RES["twin_T1"] = t1_ok
    P(f"T1 twin (convention known must read sharper in every scenario): {'PASS' if t1_ok else 'FAIL -> NOT READY'}")
    if not t1_ok:
        P("NOT READY: twin T1 did not bite."); json.dump(RES, open(os.path.join(HERE, "kesc1.json"), "w"), indent=1); return 1

    P("\n" + "=" * 110); P("4. ROUTE (1), what would improve it (curve Fisher; h prior 1)"); P("=" * 110)
    RES["route1"] = {}
    for f in FOOTS:
        Fc = FC[f]; row = {}
        for lab, p in (("10.5 %", 0.105), ("5 %", 0.05), ("2 %", 0.02), ("fixed", 0)):
            row[lab] = ellipse(Fc, [None, p, H_PRI, 0])[0]
        dR = float(np.median(np.diff(CR[-11:]))); fr = float(np.median(CST[CR > 22.0] / CVD[CR > 22.0]))
        Rext = np.concatenate([CR, np.arange(CR[-1] + dR, 40.0 + 1e-9, dR)])
        Sext = np.concatenate([CST, fr * vcurve(0.5, f, 1.0, 0.0, np.arange(CR[-1] + dR, 40.0 + 1e-9, dR))])
        Fx = pad3to4(fisher_curve(f, Rext, Sext))
        ext = {lab: ellipse(Fx, [None, p, H_PRI, 0])[0] for lab, p in (("10.5 %", 0.105), ("5 %", 0.05), ("2 %", 0.02), ("fixed", 0))}
        d2 = {lab: ellipse(pad3to4(fisher_curve(f, norm=nm, floor=fl)), [None, S_PRI, H_PRI, 0])[0]
              for lab, nm, fl in (("no normalisation", 0.0, FLOOR), ("no floor", NORM, 0.0), ("neither", 0.0, 0.0))}
        P(f"[{f}] [D2, information] curve with the census prior: " + ", ".join(f"{k} {v:.4f}" for k, v in d2.items()))
        RES.setdefault("D2", {}).setdefault(f, {})["curve_terms"] = d2
        P(f"[{f}] sigma(kappa)/kappa by stellar-mass prior: " + ", ".join(f"{k} {v:.4f}" for k, v in row.items()))
        P(f"[{f}] curve extended to 40 kpc ({len(Rext) - len(CR)} extra bins, spacing {dR:.3f} kpc, frac stat {fr:.4f}): "
          + ", ".join(f"{k} {v:.4f}" for k, v in ext.items()) + "  [distance scale beyond ~13 kpc NOT in this error model: MWD1, OCR1]")
        RES["route1"][f] = dict(by_prior=row, extended_40=ext, n_extra=len(Rext) - len(CR), spacing=dR, frac_stat=fr)

    LM = lmc_section(RES)
    RES["lmc"] = LM

    P("\n" + "=" * 110); P("6. ALL ROUTES TOGETHER"); P("=" * 110)
    RES["best"] = {}
    kern = {"canonical": 0.0125 / 0.580, "alt": 0.0075 / 0.4825}
    for f in FOOTS:
        D, dconv = DER[f]
        add_lmc = LM["words"][f] != "NOT A KAPPA ROUTE"
        best = {}
        for e in (0.05, 0.03):
            Fj = FC[f] + fisher_esc(D, dconv, SCEN["Xall"], e)
            if add_lmc:
                Fj = Fj.copy(); Fj[0, 0] += 1.0 / LM[f]["reading_K"]["all"] ** 2
            s, _, _ = ellipse(Fj, [None, S_PRI, H_PRI, T_PRI])
            best[f"{int(e * 100)}"] = dict(sigma=s, with_kernel=math.hypot(s, kern[f]))
        P(f"[{f}] best sigma(kappa)/kappa (curve + escape Xall{' + LMC reading K' if add_lmc else ''}): at 5 % {best['5']['sigma']:.4f}"
          f" ({best['5']['with_kernel']:.4f} with the kernel term {kern[f]:.4f}); at 3 % {best['3']['sigma']:.4f} ({best['3']['with_kernel']:.4f})")
        P(f"[{f}] CFG493 floor 0.093; rivals (gap to 1/2 in kappa / as a fraction; 2-sigma needs sigma(kappa)/kappa <= gap/2/0.5):")
        gaps = {}
        for n, k in RV[f].items():
            need = abs(k - 0.5) / 2 / 0.5
            gaps[n] = dict(kappa=k, gap=abs(k - 0.5), need=need, separated_at_5=best["5"]["with_kernel"] <= need, separated_at_3=best["3"]["with_kernel"] <= need)
            P(f"     {n:14s} kappa {k:.4f}  gap {abs(k - 0.5):.4f}  needs <= {need:.4f}  reached at 5 %: {gaps[n]['separated_at_5']}; at 3 %: {gaps[n]['separated_at_3']}")
        RES["best"][f] = dict(best=best, kernel_term=kern[f], rivals=gaps, lmc_added=add_lmc)
    json.dump(RES, open(os.path.join(HERE, "kesc1.json"), "w"), indent=1, default=float)
    P("\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
