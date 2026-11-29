#!/usr/bin/env python3
"""HYF1 library (FROZEN_CRITERIA.md, eb42065eba, section 1): a COPY of BJ1's bj1_lib.py
(closure_2026_11_14/BJ1_charge_budget_junction) with one change: BJ1's budget_row / budget_fn (the charge-budget junction)
are replaced by h_row / h_fn, JNC1's hybrid junction H (closure_2026_11_21/JNC1_which_junction, FROZEN_CRITERIA.md
section 2 item U; jnc1_account.py row_h), and tables() takes the kinds "H" (H at caustic k = f), "HM" (H with R_h forced
to r_ta: the MUTATE twin, by construction XJ1's exact junction) and "K" (XJ1's own exact_fn at caustic k, the control) in
place of BJ1's "B". install(), the EXTRA-node grid wrapper rgrid_B and rows_at are BJ1's unchanged. XJ1's xj1_lib2 is
imported read-only, as BJ1 imports it.
  H, per halo below v*(z) (not regime L, R_k > 0): C = C_B for r <= R_k; C = C_B(R_k) + t_h [C_R(r) - C_R(R_k)] for
  R_k < r <= R_h, t_h = [C_R(R_h) - C_B(R_k)] / [C_R(R_h) - C_R(R_k)]; C = C_R beyond R_h; R_h = R_zv (XJ1's reader,
  column 3, capped at r_ta) if R_zv > R_k, R_zv < r_ta and t_h >= 0, else R_h = r_ta (H = XJ1's exact junction there).
BJ1's docstring follows (its budget items no longer apply).
BJ1 library: the charge-budget junction on FRZ1's halo model. XJ1's xj1_lib2.py imported read-only: install() (XJ1's
shell runs, FLD1's five series columns plus R_1, R_2, R_3 in columns 5, 6, 7), its caustic reader rsurf_com and, through
it, FWN1R's library. rgrid_B: FZS1's rgrid_S wrapped once more, in memory, to insert the nodes listed in EXTRA. With
EXTRA empty it returns FZS1's grid unchanged. The layouts are pointwise analytic functions of r on the grid, so a node
added at r gives C_B(r) and C_R(r) exactly as the layout defines them, and every other node keeps its value.
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, math
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
XJ1 = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface")
sys.path.insert(0, XJ1)
import xj1_lib2 as XL                                       # read-only
sys.path.pop(0)
X = XL.X
FOOTS, ZB, ANCH, KT = X.FOOTS, X.ZB, X.ANCH, X.KT
COL_K = {1: 5, 2: 6, 3: 7}                                  # XJ1's shell runs: R_1_kpc (= R_fold), R_2_kpc, R_3_kpc
COL_FOLD = XL.COL_FOLD
EXTRA = []
_INST = [False]
def install():
    """XJ1's install() (shell runs in place of FLD1's loaded series), then the extra-node wrapper on FZS1's rgrid_S."""
    dev = XL.install()
    if not _INST[0]:
        Z = X.rec(); F = Z["F"]; _rgS = F["rgrid"]
        def rgrid_B(hb, rmax):
            r = _rgS(hb, rmax); ex = [x for x in EXTRA if 0 < x < rmax]
            return np.unique(np.concatenate([r, ex])) if ex else r
        F["rgrid"] = rgrid_B; _INST[0] = True
    return dev

def _node(r, R):
    i = int(np.argmin(np.abs(r - R))); assert abs(r[i] / R - 1) < 1e-12, (r[i], R); return i

def rows_at(hb, foot, nodes):
    """FRZ1's layouts B and Rb on FZS1's grid with `nodes` inserted: r, M_B, M_R, Bar, C_B, C_R, info of B."""
    Z = X.rec(); layout, Bar, CUR = Z["layout"], Z["Bar"], Z["CUR"]
    CUR[0] = 0.0; EXTRA[:] = [float(x) for x in nodes]
    try:
        rB, MB, inf = layout(hb, foot, mode="B"); rR, MR, _ = layout(hb, foot, mode="Rb")
    finally:
        EXTRA[:] = []
    if inf["regime"] == "L": return rR, None, MR, None, None, None, inf
    assert np.array_equal(rB, rR)
    bar = Bar(hb, foot, rB)
    return rB, MB, MR, bar, MB - bar, MR - bar, inf

def h_row(hb, foot, Rk, Rzv, force_rta=False):
    """JNC1's hybrid junction H for one halo below v*, R_k and R_zv in comoving Mpc/h (already capped at r_ta).
    force_rta: R_h forced to r_ta (the MUTATE twin, XJ1's exact junction). Same algebra as jnc1_account.row_h."""
    rta = hb["rta"]
    def build(Rh):
        nodes = [Rk] + ([Rh] if Rh < rta * (1 - 1e-14) else [])
        r, MB, MR, bar, CB, CR, inf = rows_at(hb, foot, nodes)
        if inf["regime"] == "L": return r, None, MR, None, None, None, inf, None, None, None
        ik = _node(r, Rk)
        ih = _node(r, Rh) if Rh < rta * (1 - 1e-14) else len(r) - 1
        den = CR[ih] - CR[ik]
        th = (CR[ih] - CB[ik]) / den if den > 0 else float("nan")
        return r, MB, MR, bar, CB, CR, inf, ik, ih, th
    Rh = Rzv; distinct = True
    if force_rta or not (Rzv > Rk * (1 + 1e-12)): Rh = rta
    r, MB, MR, bar, CB, CR, inf, ik, ih, th = build(Rh)
    if inf["regime"] == "L": return r, MR, dict(inf, branch="L")
    if not (th >= 0) or ih == len(r) - 1:
        Rh = rta; distinct = False; r, MB, MR, bar, CB, CR, inf, ik, ih, th = build(Rh)
    idx = np.arange(len(r))
    if not (th >= 0): th = 0.0                               # only when R_k = r_ta (den 0): the law's layout everywhere
    C = np.where(idx <= ik, CB, np.where(idx <= ih, CB[ik] + th * (CR - CR[ik]), CR))
    info = dict(inf, branch="H", R_k=float(Rk), R_zv=float(Rzv), R_h=float(Rh), i_k=int(ik), i_h=int(ih), t_h=float(th),
                distinct=bool(distinct), C_tot=float(CR[-1]))
    return r, bar + C, info

def h_fn(foot, z, vst, k, force_rta=False):
    """reference layout for v_vir > vst; else H at the k-th caustic (k = 2, 3; XJ1's columns 6, 7), R_zv = column 3."""
    Z = X.rec(); F = Z["F"]; layout, CUR = Z["layout"], Z["CUR"]
    def fn(hb):
        CUR[0] = 0.0; EXTRA[:] = []
        if F["v_vir"](hb) > vst: return layout(hb, foot, mode="Rb")
        Rk = XL.rsurf_com(hb, foot, z, COL_K[int(k)], 1.0)
        if Rk <= 0: return layout(hb, foot, mode="Rb")
        Rzv = XL.rsurf_com(hb, foot, z, XL.COL_ZV, 1.0)
        return h_row(hb, foot, Rk, Rzv, force_rta)
    return fn

def tables(z, cases):
    """BJ1's tables() copied (XJ1's, FWN1R's), with the kinds 'H', 'HM' (this lane) and 'K' (XJ1's exact_fn) in place of 'B'.
    cases: {name: (kind, f, vst_mode)}; kinds R, C, J (FWN1R's split_fn) unchanged."""
    install()
    Z = X.rec(); F, L = Z["F"], Z["L"]; layout, CUR = Z["layout"], Z["CUR"]
    Z["set_z"](z); D = F["S"]["D"]
    KKs, PLs = L["KK"], L["PL"]
    L["KK"] = KT.copy(); L["PL"] = L["P_lin"](np.maximum(KT, 1e-5)) * D * D
    out = {}
    try:
        for ft in FOOTS:
            vs = X.vstar(ft, z)
            t = dict(vstar=vs, n_above=int(sum(1 for hb in L["HB"] if F["v_vir"](hb) > vs)), n=len(L["HB"]),
                     lM=np.log10(L["MM"]), M=L["MM"].copy(), W=L["W_M"].copy(), RHO=L["RHO_M"], PL=L["PL"].copy(), U={}, I={}, P={}, p1={}, info={})
            t["mask_above"] = np.array([F["v_vir"](hb) > vs for hb in L["HB"]])
            for name, (kind, f, vm) in cases.items():
                CUR[0] = 0.0
                vst = {"main": vs, "inf": math.inf, "zero": 0.0}[vm]
                if kind == "R": fn = lambda hb: layout(hb, ft, mode="Rb")
                elif kind == "C": fn = lambda hb: layout(hb, ft, mode="B")
                elif kind == "J": fn = X.split_fn(ft, z, f, vst)
                elif kind == "H": fn = h_fn(ft, z, vst, int(f))
                elif kind == "HM": fn = h_fn(ft, z, vst, int(f), force_rta=True)
                elif kind == "K": fn = XL.exact_fn(ft, z, vst, XL.COL_K[int(f)], 1.0)
                else: raise ValueError(kind)
                U, inf = L["U_set"](fn); CUR[0] = 0.0
                P, p1, I = L["spectra_ta"](U)
                t["U"][name] = U; t["P"][name] = P; t["p1"][name] = p1; t["I"][name] = I
                if kind in ("H", "HM"):
                    b = [i_ for i_ in inf if isinstance(i_, dict) and i_.get("branch") == "H"]
                    t["info"][name] = dict(n_rows=len(b), n_distinct=sum(1 for i_ in b if i_["distinct"]),
                                           t_h_min_max=[float(min(i_["t_h"] for i_ in b)), float(max(i_["t_h"] for i_ in b))] if b else None,
                                           Rh_over_Rk_min_max=[float(min(i_["R_h"] / i_["R_k"] for i_ in b)), float(max(i_["R_h"] / i_["R_k"] for i_ in b))] if b else None)
                elif kind == "K":
                    tt = [i_["t"] for i_ in inf if isinstance(i_, dict) and "t" in i_]
                    t["info"][name] = dict(n_settled=len(tt), t_min_max=[float(min(tt)), float(max(tt))] if tt else None)
            t["Mta"] = t["U"]["R"][:, 0].copy()
            out[ft] = t
    finally:
        L["KK"] = KKs; L["PL"] = PLs
    return out
# kappa = 1/2 FITTED; not theory closed. Adopts nothing.

# ====================================================================== EFD1 additions (FROZEN_CRITERIA.md section 3)
# Everything above is HYF1's hyf1_lib.py byte for byte. Below: the boosted linear spectrum for the forest halo model and the
# two-group realisation (A = 0 reference R; boosted fields RB, HB2, HB3 by superposition on the A = 0 catalogue).
import contextlib
def boost_B(k_hMpc, A, kb):
    """B(k) = 1 + A f(k / k_b), f(y) = y^4 / (1 + y^4); k_b in comoving 1/Mpc, k given in h/Mpc (k h -> 1/Mpc)."""
    hE = X.rec()["L"]["h"]; km = np.asarray(k_hMpc, float) * hE
    return 1.0 + A * (km / kb) ** 4 / (1.0 + (km / kb) ** 4)
@contextlib.contextmanager
def boosted(A, kb):
    """within: CFG556's P_lin and FRZ1's SIG0 / PL0 follow the boosted spectrum (sigma(M) by CFG556's own sigma_R
    integral on the boosted P), so FRZ1's set_z gives the boosted Tinker mass function and bias. A = 0: no change at all."""
    Z = X.rec(); F, L = Z["F"], Z["L"]
    if A == 0:
        yield; return
    P0, S0, PL0 = L["P_lin"], F["SIG0"], F["PL0"]
    KG, PK, W8 = L["_KG"], L["_PK"], L["_W8"]; PKb = PK * boost_B(KG, A, kb)
    x = np.outer(L["RM"], KG); w = W8(np.maximum(x, 1e-6)); del x
    SIGb = np.sqrt(np.trapz(PKb * w ** 2 * KG ** 2, KG, axis=1) / (2 * math.pi ** 2)); del w
    L["P_lin"] = lambda k: P0(k) * boost_B(np.maximum(k, 1e-5), A, kb)
    F["SIG0"] = SIGb; F["PL0"] = PL0 * boost_B(L["KK"], A, kb)
    try: yield
    finally: L["P_lin"], F["SIG0"], F["PL0"] = P0, S0, PL0
def sigma_ratio_check(A, kb):
    """reported: boosted / plain sigma(M) on CFG556's mass grid (what set_z uses)."""
    Z = X.rec(); F, L = Z["F"], Z["L"]; S0 = F["SIG0"].copy()
    with boosted(A, kb): Sb = F["SIG0"].copy()
    return L["LM"], Sb / S0

def realise2(box, TT0, TT1, iz, seed, names0, map1):
    """FWN1R's realise (copied; group 0 = the A = 0 tables TT0, bitwise FWN1R's / HYF1's) plus group 1 (the boosted tables
    TT1; map1 {field: table case}) by superposition on group 0's catalogue: per grid mass the kept count is
    binomial(n_0, min(1, W_1 / W_0)) and Poisson(max(0, W_1 - W_0) V) haloes are added at new uniform positions, all from
    the separate stream SeedSequence([6, 61, iz, seed, 1]); the boosted smooth component is a second lognormal from the
    same white noise with TT1's P_lin and its own fs, fs_exp. At A = 0 the group-1 fields equal FWN1R's fields."""
    import scipy.fft as sfft
    N, V = box.N, box.L ** 3
    rw, rh = X.streams(iz, seed); rx = np.random.default_rng(np.random.SeedSequence([6, 61, iz, seed, 1]))
    t0 = TT0[FOOTS[0]]; lM, W = t0["lM"], t0["W"]; W1 = TT1[FOOTS[0]]["W"]
    edges = 8.0 + 0.125 * np.arange(0, 66); bid = np.digitize(lM + 1e-9, edges) - 1
    allnm = list(names0) + list(map1)
    acc = {ft: {nm: np.zeros(box.k.shape, np.complex64) for nm in allnm} for ft in FOOTS}
    Mp = {ft: 0.0 for ft in FOOTS}; Mp1 = {ft: 0.0 for ft in FOOTS}; nh = 0; nh1 = 0; nthin = 0; nextra = 0
    for ib in range(bid.max() + 1):
        m = np.nonzero(bid == ib)[0]
        if len(m) == 0: continue
        cnt = rh.poisson(W[m] * V)
        n = int(cnt.sum())
        p = np.where(W[m] > 0, W1[m] / np.where(W[m] > 0, W[m], 1.0), 1.0)
        keep = rx.binomial(cnt, np.minimum(p, 1.0)); extra = rx.poisson(np.maximum(W1[m] - W[m], 0.0) * V)
        nk, nx = int(keep.sum()), int(extra.sum()); cnt1 = keep + extra; n1 = nk + nx; nthin += n - nk; nextra += nx
        if n == 0 and n1 == 0: continue
        dk = dk1 = None
        if n > 0:
            pos = rh.random((n, 3)) * box.L
            dk = box.rfft(X.tsc_deposit(box, pos)) / box.wtsc
        else: pos = np.zeros((0, 3))
        if n1 > 0:
            if nk == n and nx == 0: dk1 = dk
            else:
                p1 = pos[:nk]
                if nx: p1 = np.concatenate([p1, rx.random((nx, 3)) * box.L])
                dk1 = box.rfft(X.tsc_deposit(box, p1)) / box.wtsc
        for ft in FOOTS:
            T = TT0[ft]; T1 = TT1[ft]
            if n > 0:
                Mp[ft] += float(np.sum(cnt * T["Mta"][m]))
                for nm in names0:
                    Ub = (cnt[:, None] * T["U"][nm][m]).sum(0) / n
                    g = box.tab(Ub / (T["RHO"] * box.dx ** 3)); g = dk * g; acc[ft][nm] += g; del g
            if n1 > 0:
                Mp1[ft] += float(np.sum(cnt1 * T1["Mta"][m]))
                for nm, src in map1.items():
                    Ub = (cnt1[:, None] * T1["U"][src][m]).sum(0) / n1
                    g = box.tab(Ub / (T1["RHO"] * box.dx ** 3)); g = dk1 * g; acc[ft][nm] += g; del g
        nh += n; nh1 += n1; del dk, dk1
    wk = box.rfft(rw.standard_normal((N,) * 3).astype(np.float32))
    def smooth(T, Mpf):
        S = T["PL"] * T["I"]["R"] ** 2
        fs_exp = 1.0 - float(np.sum(T["W"] * T["Mta"])) / T["RHO"]; fs = 1.0 - Mpf / (T["RHO"] * V)
        PT = box.tab(S / fs_exp ** 2); PT.flat[0] = 0.0
        xi = sfft.irfftn(PT.astype(np.float64), s=(N,) * 3, workers=X.WORKERS) * N ** 3 / V; del PT
        xmin = float(xi.min()); xi = np.log1p(np.maximum(xi, -0.999))
        PG = sfft.rfftn(xi, workers=X.WORKERS).real * V / N ** 3; del xi
        nneg = int(np.sum(PG < 0)); PG = np.maximum(PG, 0.0); PG.flat[0] = 0.0
        G = box.irfft((wk * np.sqrt(PG / box.dx ** 3)).astype(np.complex64)); del PG
        s2 = float(np.var(G, dtype=np.float64)); e = np.exp(G.astype(np.float64) - 0.5 * s2); e /= e.mean(); del G
        dsk = box.rfft((e - 1.0).astype(np.float32)); del e
        dsk.flat[0] = 0.0
        return dsk, fs, dict(fs=fs, fs_exp=fs_exp, sigG2=s2, xiT_min=xmin, PG_neg=nneg)
    out = {}; info = dict(n_halo=nh, n_halo_boost=nh1, n_thinned=nthin, n_extra=nextra)
    for ft in FOOTS:
        T = TT0[ft]; T1 = TT1[ft]; out[ft] = {}
        dsk, fs, i0 = smooth(T, Mp[ft])
        for nm in names0:
            fac = box.tab(np.abs(T["I"][nm] / T["I"]["R"])) if nm != "R" else np.float32(1.0)
            fk = acc[ft][nm] + np.float32(fs) * dsk * fac; fk.flat[0] = 0.0; out[ft][nm] = fk; acc[ft][nm] = None
        del dsk
        dsk1, fs1, i1 = smooth(T1, Mp1[ft])
        for nm, src in map1.items():
            fac = box.tab(np.abs(T1["I"][src] / T1["I"]["R"])) if src != "R" else np.float32(1.0)
            fk = acc[ft][nm] + np.float32(fs1) * dsk1 * fac; fk.flat[0] = 0.0; out[ft][nm] = fk; acc[ft][nm] = None
        del dsk1
        info[ft] = dict(M_painted=Mp[ft], M_painted_boost=Mp1[ft], boost=i1, **i0)
    del wk
    return out, info
# EFD1: adopts nothing. kappa = 1/2 FITTED; not theory closed.
