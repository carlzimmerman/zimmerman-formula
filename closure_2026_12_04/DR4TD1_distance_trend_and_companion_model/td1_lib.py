#!/usr/bin/env python3
"""DR4TD1 library (criteria FROZEN_CRITERIA.md, committed alone first as 4efa3a75d1).

Main path: DR4TR1's companion populations pushed through DR4FA2's matched, distance-sliced statistic.
- fa2_lib (DR4FA2) imported read-only: samples, the 64 conditioned Newton reference skies per sample, wide-pool cells,
  cell_delta / combine, tp6_factor.
- tr1_core (DR4TR1) imported read-only: populations, companion draw, H4 detector model.  Its star_response is copied here
  with three switches (veto, resolve, dref); with defaults it must equal the original bit for bit (check K2).
- The lane's sky function = fa2_lib.sky2 (a = 1, b = 0, perspective as recorded, cut_win) plus DR4TR1's companion terms
  (tr1_rb.mock_c) and an optional template velocity factor at the true 3-D separation (DR4SX1 mock_x style).  With no
  companion and no template it must equal fa2_lib.sky2 bit for bit (check K1).
POST HOC, information only.  None of the statistics depends on the footing; a0 enters only a planted template.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(ROOT, "_external_data", "dr4td1_work")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_04", "DR4FA2_near_far_difference_replication"))
import fa2_lib as L  # noqa: E402  (read-only)
sys.path.pop(0)
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03", "DR4TR1_hidden_triples_forward_model"))
import tr1_core as T  # noqa: E402  (read-only)
sys.path.pop(0)
H4, PZ, CM, SX, wbp = T.H4, L.PZ, L.CM, L.SX, L.wbp
G, MSUN, KAU, VTCAP = L.G, L.MSUN, L.KAU, L.VTCAP
HDR = L.HDR
TAGS = L.TAGS
SEED_TD = {"U": 20261204100, "V": 20261204300}
FAM = {"C": 0, "HI": 1, "LO": 2, "F_lo": 3, "F_hi": 4, "P_lo": 5, "P_hi": 6, "Q_lo": 7, "Q_hi": 8, "E_lo": 9, "E_hi": 10,
       "NV": 11, "NR": 12, "DF": 13, "N": 14, "TP6c": 15, "TP6a": 16, "BLc": 17, "BLa": 18}
NSKY = {"C": 42, "HI": 16, "LO": 16, "N": 26, "TP6c": 26, "TP6a": 26, "BLc": 26, "BLa": 26}
for _f in ("F_lo", "F_hi", "P_lo", "P_hi", "Q_lo", "Q_hi", "E_lo", "E_hi", "NV", "NR", "DF"):
    NSKY[_f] = 8
CAL = {"C": list(range(32)), "N": list(range(16)), "TP6c": list(range(16)), "TP6a": list(range(16)), "BLc": list(range(16)),
       "BLa": list(range(16))}
TWIN = {"C": list(range(32, 42)), "N": list(range(16, 26)), "TP6c": list(range(16, 26)), "TP6a": list(range(16, 26)),
        "BLc": list(range(16, 26)), "BLa": list(range(16, 26))}
TEMPL = {"TP6c": ("TP6", "canonical"), "TP6a": ("TP6", "alt"), "BLc": ("BL", "canonical"), "BLa": ("BL", "alt")}
SWITCH = {"NV": dict(veto=False), "NR": dict(resolve=False), "DF": dict(dref=150.0)}
SLICES9 = L.SLICES9
DSTAR = 40.0
TREND_K = L.TREND_K
DREF = 150.0


def family_pop(fam):
    """population dict (None = no companions) for a family."""
    if fam == "N":
        return None
    if fam in ("NV", "NR", "DF") or fam in TEMPL:
        return T.pop_of("C")
    return T.pop_of(fam)


def sky_seed(t, fam, k):
    return SEED_TD[t] + 1000 * FAM[fam] + k


# ------------------------------------------------------------------ star response (tr1_core.star_response with switches)
def star_response_x(Mv, Gv, dv, s_au, rng, pop, veto=True, resolve=True, dref=None):
    mod = T.model()
    n = len(Mv)
    C = T.draw_companions(Mv, s_au, rng, pop)
    zr = rng.standard_normal(n)
    idx = np.flatnonzero(C["has"])
    var_u, pm4_u, pm3_u, proj = H4.relative_orbit_fit(C, idx, rng)
    if dref is None:
        dd, Gd = dv, Gv
    else:
        dd = np.full(n, float(dref)); Gd = Gv - 5 * np.log10(dv / dref)
    MGv = Gv - 5 * np.log10(dv / 10.0)
    Mc = C["Mc"][idx]
    MGc = H4.mg_of_mass_ext(Mc)
    lr = np.where(np.isfinite(MGc), 10 ** (-0.4 * (MGc - MGv[idx])), 0.0)
    beta = lr / (1 + lr)
    Bf = C["q"][idx] / (1 + C["q"][idx])
    G2 = np.where(np.isfinite(MGc), MGc + 5 * np.log10(dd[idx] / 10.0), np.inf)
    a_mas = C["a"][idx] * 1000.0 / dd[idx]
    rho = a_mas * proj / 1000.0
    resolved = rho >= H4.RHO_RES
    if not resolve:
        resolved = np.zeros_like(resolved)
    fac = np.where(resolved, -Bf, beta - Bf)
    dMG_c = np.where(resolved, 0.0, -2.5 * np.log10(1 + lr))
    ipd = (rho >= H4.RHO_IPD) & (rho < H4.RHO_RES) & (G2 - Gd[idx] < H4.DG_IPD)
    if not resolve:
        ipd = np.zeros_like(ipd)
    cut13 = resolved & (G2 < H4.G_TRIPLE)
    var = np.zeros(n); pm = np.zeros((n, 2)); dMG = np.zeros(n)
    var[idx] = var_u * (a_mas * fac) ** 2
    pm[idx] = pm4_u * (a_mas * fac)[:, None]
    if dref is not None:
        pm[idx] = pm[idx] * (dd[idx] / dv[idx])[:, None]
    dMG[idx] = dMG_c
    f8 = np.zeros(n, bool); f8[idx] = ipd
    f13 = np.zeros(n, bool); f13[idx] = cut13
    res = np.zeros(n, bool); res[idx] = resolved
    Gb = Gd + dMG
    exc = var / mod.sig_eff(Gb) ** 2
    ruwe = np.sqrt(mod.ruwe0(Gb, zr) ** 2 + exc)
    nss = exc > mod.D_N
    f7 = ruwe >= 1.4
    if not veto:
        f7 = np.zeros_like(f7)
    return dict(has=C["has"], pm=pm, Mc=np.where(C["has"], C["Mc"], 0.0), dMG=dMG, ruwe=ruwe, f7=f7, f8=f8, f13=f13, nss=nss,
                res=res)


def pair_state_x(M1, M2, G1, G2, d, s_au, rng, pop, sw):
    r1 = star_response_x(M1, G1, d, s_au, rng, pop, **sw)
    r2 = star_response_x(M2, G2, d, s_au, rng, pop, **sw)
    fail = r1["f7"] | r2["f7"] | r1["f8"] | r2["f8"] | r1["f13"] | r2["f13"]
    return dict(pm1=r1["pm"], pm2=r2["pm"], Mc=r1["Mc"] + r2["Mc"], dG1=r1["dMG"], dG2=r2["dMG"], fail=fail,
                ruwe_max=np.fmax(r1["ruwe"], r2["ruwe"]), has1=r1["has"], has2=r2["has"],
                f7=r1["f7"] | r2["f7"], f8=r1["f8"] | r2["f8"], f13=r1["f13"] | r2["f13"],
                res1=r1["res"] & r1["has"], res2=r2["res"] & r2["has"])


def full_state_x(c, G1, G2, idx, rng, pop, sw):
    return pair_state_x(c["M1_msun"][idx], c["M2_msun"][idx], G1[idx], G2[idx], c["d_pc"][idx], c["sep_kAU"][idx] * 1e3, rng,
                        pop, sw)


def put(st, idx, new):
    for k, v in new.items():
        st[k][idx] = v


def sub_state(st, idx):
    return None if st is None else {k: v[idx] for k, v in st.items()}


# ------------------------------------------------------------------ templates (velocity factor at the true 3-D separation)
def template_factor(tmpl, c, pool, oi):
    if tmpl is None:
        return None
    name, foot = tmpl
    if name == "TP6":
        a0 = L.A0[foot]
        r3 = CM.r3d_of(c, pool, oi)
        Mt = (c["M1_msun"] + c["M2_msun"]) * MSUN
        return wbp.gamma_of_y(G * Mt / r3 ** 2 / a0, L.TP6_GINF[foot], wbp.y_extN(a0))
    if name == "BL":
        return CM.boost_of("H2_" + foot, c, pool, oi)
    raise ValueError(tmpl)


# ------------------------------------------------------------------ the mock (fa2_lib.mock_pz2 at a = 1, b = 0, plus terms)
def mock_cx(c, star, L1, L2, oi, pool, z1, z2, persp, st, tmpl):
    s, d = c["sep_kAU"], c["d_pc"]
    Mt_true = c["M1_msun"] * 1 + c["M2_msun"] * 1
    if st is not None:
        Mt_true = Mt_true + st["Mc"]
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    bf = template_factor(tmpl, c, pool, oi)
    bst = 1.0 if bf is None else bf
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale * bst
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale * bst
    dmuE, dmuN = -vE / (4.74047 * d / 1000), -vN / (4.74047 * d / 1000)
    D = np.array([1.0, 1.0, 1.0])
    n1 = np.einsum("nij,nj->ni", L1, z1) * D
    n2 = np.einsum("nij,nj->ni", L2, z2) * D
    zpc = pool["zl"][oi] * (s / pool["u"][oi]) * 1e3 / 206264.806
    d1t, d2t = d - zpc / 2, d + zpc / 2
    p1, p2 = 1000.0 / d1t + n1[:, 0], 1000.0 / d2t + n2[:, 0]
    mE, mN, rv = persp
    thr = (s * 1e3 / 206264.806) / d
    dmuE = dmuE + mE * (d / d1t - d / d2t) + rv * thr * np.sin(th_pa) / (4.74047 * d / 1000)
    dmuN = dmuN + mN * (d / d1t - d / d2t) + rv * thr * np.cos(th_pa) / (4.74047 * d / 1000)
    dE = dmuE + n1[:, 1] - n2[:, 1]
    dN = dmuN + n1[:, 2] - n2[:, 2]
    th = s * 1e3 / d
    g1, g2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    if st is not None:
        dE = dE + st["pm1"][:, 0] - st["pm2"][:, 0]
        dN = dN + st["pm1"][:, 1] - st["pm2"][:, 1]
        g1, g2 = g1 + st["dG1"], g2 + st["dG2"]
    return PZ.observe(p1, p2, dE, dN, th, g1, g2)


def sky_cx(GLs, base, srng, lo, hi, pop=None, crng=None, sw=None, tmpl=None):
    """fa2_lib.sky2 (a = 1, b = 0, persp 'std', cut_win) with companions (tr1_rb.cond_sky conditioning) and a template."""
    sw = {} if sw is None else sw
    c, star, L1, L2, n = GLs["c"], GLs["star"], GLs["L1"], GLs["L2"], GLs["n"]
    pool = GLs["pool_thermal"]
    oi = base["oi_thermal"].copy()
    z1, z2, zv, cu, cx = (base[k].copy() for k in ("z1", "z2", "zv", "cu", "cx"))
    has_rv, vr_meas = GLs["has_rv"], GLs["vr_meas"]
    G1, G2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    st = None if pop is None else full_state_x(c, G1, G2, np.arange(n), crng, pop, sw)
    first = None if st is None else dict(f7=st["f7"].copy(), f8=st["f8"].copy(), f13=st["f13"].copy(),
                                         has=(st["has1"] | st["has2"]).copy())

    def persp_of(idx, zv_):
        vr_mod = CM.systemic_draw(c["l_gal"][idx], c["b_gal"][idx], c["d_pc"][idx], zv_)[2]
        return (star["pmra1"][idx], star["pmdec1"][idx], np.where(has_rv[idx], vr_meas[idx], vr_mod))

    todo = np.arange(n)
    for it in range(SX.SEL_ITERS):
        cs, ss = SX.sub(c, todo, n), SX.sub(star, todo, n)
        o = mock_cx(cs, ss, L1[todo], L2[todo], oi[todo], pool, z1[todo], z2[todo], persp_of(todo, zv[todo]),
                    sub_state(st, todo), tmpl)
        ok = PZ.cut_win(o, ss, lo, hi)
        if st is not None:
            ok &= ~st["fail"][todo]
        todo = todo[~ok]
        if len(todo) == 0:
            break
        oi[todo] = SX.draw_orbits_x(pool, c["sep_kAU"][todo], srng)
        z1[todo] = srng.standard_normal((len(todo), 3)); z2[todo] = srng.standard_normal((len(todo), 3))
        zv[todo] = srng.standard_normal((len(todo), 3)); cu[todo] = srng.random(len(todo)); cx[todo] = srng.standard_normal((len(todo), 2))
        if st is not None:
            put(st, todo, full_state_x(c, G1, G2, todo, crng, pop, sw))
    allx = np.arange(n)
    o = mock_cx(c, star, L1, L2, oi, pool, z1, z2, persp_of(allx, zv), st, tmpl)
    return o, st, first, int(len(todo))


def make_sky(GLs, t, fam, k):
    """one sky of a family (section 2's seeds)."""
    seed = sky_seed(t, fam, k)
    base = PZ.base_draws(GLs, seed)
    srng = np.random.default_rng([seed, 77, 0])
    crng = np.random.default_rng([seed, 500 + FAM[fam]])
    return sky_cx(GLs, base, srng, *PZ.WIN[t], pop=family_pop(fam), crng=crng, sw=SWITCH.get(fam, {}), tmpl=TEMPL.get(fam))


# ------------------------------------------------------------------ cached cell statistics (equal to fa2_lib.cell_delta)
class Groups:
    """for every pool (wide, close) and group (slice j = 0..8, 'allU', 'allV'): per cell the pair indices, the pooled
    reference median and sigma_mock of the 64 Newton skies, exactly as fa2_lib.cell_delta (excl None) forms them."""

    def __init__(self, S, ccells):
        self.R0 = S["R0"]
        self.cells = {"wide": S["cells"], "close": ccells}
        self.g = {}
        for pool in ("wide", "close"):
            for j, (t, msk) in S["slc9"].items():
                self.g[(pool, j)] = self._build(t, np.where(msk, self.cells[pool][t], -1))
            for t in TAGS:
                self.g[(pool, "all" + t)] = self._build(t, self.cells[pool][t])

    def _build(self, t, cell):
        VT = self.R0[t]["VT"]
        out = dict(t=t, cell=cell, idx=[], ref=np.full(30, np.nan), smock=np.full(30, np.nan), npair=np.zeros(30, int))
        for c in range(30):
            idx = np.flatnonzero(cell == c)
            out["idx"].append(idx)
            out["npair"][c] = len(idx)
            Y = VT[:, idx]
            Ym = np.where(Y < VTCAP, Y, np.nan)
            pooled = Ym[np.isfinite(Ym)]
            if len(pooled) < 2:
                continue
            ref = np.median(pooled)
            with np.errstate(all="ignore"):
                import warnings
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    per = np.nanmedian(Ym, axis=1)
            out["ref"][c] = ref
            out["smock"][c] = np.nanstd(per / ref, ddof=1) / math.sqrt(np.sum(np.isfinite(per)))
        return out

    def stats(self, key, vt, boot=True, bkey=("x",)):
        """cell_delta of one sky / the data on group key (D, S, N), identical arithmetic to fa2_lib.cell_delta."""
        g = self.g[key]
        D = np.full(30, np.nan); S = np.full(30, np.nan); N = np.zeros(30, int)
        for c in range(30):
            idx = g["idx"][c]
            x = vt[idx]
            x = x[x < VTCAP]
            N[c] = len(x)
            if len(x) < 2 or not np.isfinite(g["ref"][c]):
                continue
            ref = g["ref"][c]
            D[c] = np.median(x) / ref - 1
            if boot:
                rng = np.random.default_rng([L.SEED_BOOT] + [L.crc(k) for k in bkey] + [c])
                bi = rng.integers(0, len(x), (L.NBOOT, len(x)))
                sb = np.median(x[bi], axis=1).std(ddof=1) / ref
            else:
                sb = 0.0
            S[c] = math.sqrt(sb ** 2 + g["smock"][c] ** 2)
        return dict(D=D, S=S, N=N)

    def dvec(self, key, vt):
        """cell Deltas only (no bootstrap), for model skies."""
        g = self.g[key]
        D = np.full(30, np.nan)
        for c in range(30):
            x = vt[g["idx"][c]]
            x = x[x < VTCAP]
            if len(x) >= 2 and np.isfinite(g["ref"][c]):
                D[c] = np.median(x) / g["ref"][c] - 1
        return D


def level_w(st):
    """DR4FA2's slice level: weights over cells with finite D and n >= 20; returns (value, sigma, normalised weights)."""
    ok = np.isfinite(st["D"]) & (st["N"] >= L.MINN) & np.isfinite(st["S"])
    w = np.zeros(30)
    if not ok.any():
        return np.nan, np.nan, w
    w[ok] = 1 / st["S"][ok] ** 2
    W = w.sum()
    return float(np.sum(w[ok] * st["D"][ok]) / W), float(1 / math.sqrt(W)), w / W


def apply_w(wn, D):
    """a fixed weight vector applied to model cell Deltas (cells with nan in the model are dropped, weights renormalised)."""
    m = (wn > 0) & np.isfinite(D)
    if not m.any():
        return np.nan
    return float(np.sum(wn[m] * D[m]) / np.sum(wn[m]))


def evaluate(GR, vt, tagk, boot=True, bkeys=None):
    """a sky (or the data) analysed as data: nine slice levels for wide and close, rise, D_UV; with weights to reuse.
    vt: dict by sample. bkeys: optional function (pool, group) -> bootstrap key."""
    out = {"lev": {}, "sig": {}, "w": {}, "st": {}}
    for pool in ("wide", "close"):
        lv, sg, ws, sts = [], [], [], []
        for j in range(9):
            t = GR.g[(pool, j)]["t"]
            bk = bkeys(pool, j) if bkeys else (t, "TD1", tagk, pool, j)
            st = GR.stats((pool, j), vt[t], boot, bk)
            a, s, w = level_w(st)
            lv.append(a); sg.append(s); ws.append(w); sts.append(st)
        out["lev"][pool], out["sig"][pool], out["w"][pool], out["st"][pool] = np.array(lv), np.array(sg), ws, sts
    out["lev"]["rise"] = out["lev"]["wide"] - out["lev"]["close"]
    out["sig"]["rise"] = np.hypot(out["sig"]["wide"], out["sig"]["close"])
    A = GR.stats(("wide", "allU"), vt["U"], boot, bkeys("wide", "allU") if bkeys else ("U", "TD1", tagk, "allU"))
    B = GR.stats(("wide", "allV"), vt["V"], boot, bkeys("wide", "allV") if bkeys else ("V", "TD1", tagk, "allV"))
    r = L.combine(A, B)
    out["DUV"] = (r["val"], r["sig"], r["ncell"])
    out["cUV"] = (r["cA"], r["cB"])
    return out


def model_values(GR, ev, vts):
    """model values with the analysed sky's (or data's) weights: per model sky, nine levels (wide, close), rise, D_UV.
    vts: list of dicts by sample. Returns arrays (R, 9) and (R,)."""
    R = len(vts)
    lev = {p: np.full((R, 9), np.nan) for p in ("wide", "close")}
    duv = np.full(R, np.nan)
    cA, cB = ev["cUV"]
    for i, vt in enumerate(vts):
        for pool in ("wide", "close"):
            for j in range(9):
                t = GR.g[(pool, j)]["t"]
                lev[pool][i, j] = apply_w(ev["w"][pool][j], GR.dvec((pool, j), vt[t]))
        DU = GR.dvec(("wide", "allU"), vt["U"]); DV = GR.dvec(("wide", "allV"), vt["V"])
        m = (cA != 0) & np.isfinite(DU) & np.isfinite(DV)
        duv[i] = float(np.sum(cA[m] * DU[m] + cB[m] * DV[m]) / np.sum(cB[m]))
    lev["rise"] = lev["wide"] - lev["close"]
    return lev, duv


# ------------------------------------------------------------------ Q3 fits
def wls(x, y, s):
    ok = np.isfinite(y) & np.isfinite(s) & (s > 0)
    X = np.stack([np.ones(ok.sum()), x[ok]], 1)
    W = 1 / s[ok] ** 2
    A = X.T @ (X * W[:, None])
    cov = np.linalg.inv(A)
    beta = cov @ (X.T @ (W * y[ok]))
    return beta, cov


def limits(x, y, s):
    """L1 (A at d = 0), L2 (A' + B' ln(40 / 100)), slope B (per 100 pc), D (0-100 pc), D2 (0-150 pc weighted)."""
    b1, c1 = wls(np.asarray(x, float), y, s)
    lx = np.log(np.asarray(x, float) / 100.0)
    b2, c2 = wls(lx, y, s)
    v = np.array([1.0, math.log(DSTAR / 100.0)])
    L2 = float(v @ b2); sL2 = float(math.sqrt(v @ c2 @ v))
    w0, w1 = 1 / s[0] ** 2, 1 / s[1] ** 2
    return dict(L1=(float(b1[0]), float(math.sqrt(c1[0, 0]))), L2=(L2, sL2), B=(float(b1[1] * 100), float(math.sqrt(c1[1, 1]) * 100)),
                D=(float(y[0]), float(s[0])), D2=(float((w0 * y[0] + w1 * y[1]) / (w0 + w1)), float(1 / math.sqrt(w0 + w1))))


STATS = ("wide", "close", "rise")
FORMS = ("L1", "L2", "D", "D2")


def all_limits(ev, X):
    """limits for wide, close and rise; X: slice distances by pool (rise uses the wide pool's)."""
    out = {}
    for p in STATS:
        x = X["wide"] if p == "rise" else X[p]
        out[p] = limits(x, ev["lev"][p], ev["sig"][p])
    return out


# ------------------------------------------------------------------ words
def q1_word(Dd, sd, Dm, sem):
    sc = math.hypot(sd, sem)
    f = Dm / Dd if Dd != 0 else np.nan
    sf = abs(f) * math.hypot(sd / Dd, sem / Dm) if (Dd != 0 and Dm != 0) else np.nan
    if not (Dd / sd >= 2):
        return "NO CLIMB TO PREDICT", f, sf
    if abs(Dd - Dm) < 2 * sc:
        return "THE COMPANION MODEL PREDICTS THE CLIMB", f, sf
    if Dm - Dd >= 2 * sc:
        return "THE COMPANION MODEL PREDICTS MORE THAN THE CLIMB", f, sf
    if Dd - Dm >= 2 * sc and Dm >= 2 * sem and f >= 0.15:
        return f"THE COMPANION MODEL PREDICTS PART OF IT (f = {f * 100:.0f} +- {sf * 100:.0f} %)", f, sf
    return "THE COMPANION MODEL DOES NOT PREDICT IT", f, sf


def q3_word(l, sig_eff, muC, semC, muT, semT):
    sep = (muT - muC) / sig_eff
    sg = 1.0 if sep >= 0 else -1.0
    zT = (l - muT) / math.hypot(sig_eff, semT)
    zC = (l - muC) * sg / math.hypot(sig_eff, semC)
    if abs(sep) < 3:
        w = "NOT SEPARABLE (no power)"
    elif zT * sg >= 2:
        w = "ABOVE IT"
    elif zT * sg <= -2:
        w = "BELOW IT"
    elif zC >= 2:
        w = "AT THE ZERO-DISTANCE LIMIT"
    else:
        w = "NOT SEPARATED (between)"
    return w, dict(sep=sep, zT=zT, zC=zC)


def jdump(o):
    return L.jdump(o)


def close_cells(S):
    """close pool 0.3-2 kAU at shift 0: 6 log g_N x 5 M_abs equal-count edges from the pooled U + V close pools."""
    R0, smp = S["R0"], S["smp"]
    close = {t: (smp[t]["c"]["sep_kAU"] >= 0.3) & (smp[t]["c"]["sep_kAU"] < 2.0) for t in TAGS}
    eg = L.q_edges(np.concatenate([R0[t]["q"]["lg"][close[t]] for t in TAGS]), 6)
    ea = L.q_edges(np.concatenate([R0[t]["q"]["Mabs"][close[t]] for t in TAGS]), 5)
    return {t: L.cells2(R0[t]["q"]["lg"], eg, R0[t]["q"]["Mabs"], ea, close[t]) for t in TAGS}, close


def slice_x(S, close):
    """median data distance of each slice's pairs, per pool (non-velocity)."""
    X = {"wide": [], "close": []}
    for j, (t, msk) in S["slc9"].items():
        d = S["R0"][t]["q"]["d"]
        X["wide"].append(float(np.median(d[msk & S["wide"][t]])))
        X["close"].append(float(np.median(d[msk & close[t]])))
    return {k: np.array(v) for k, v in X.items()}


def load_family(fam):
    """saved vtilde arrays of a family: list over k of dicts by sample."""
    out = []
    Z = {t: np.load(os.path.join(WORK, f"sky_{t}_{fam}.npz")) for t in TAGS}
    for k in range(NSKY[fam]):
        out.append({t: Z[t]["VT"][k] for t in TAGS})
    return out
