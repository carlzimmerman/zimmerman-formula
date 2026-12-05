#!/usr/bin/env python3
"""DR4TS1 library (criteria FROZEN_CRITERIA.md, committed alone first as 2fed88a0a8).

Forward model: DR4TD1's td1_lib (imported read-only) through sky_y, a copy of td1_lib.sky_cx that also returns each star's H4
astrometric-detection flag (nss) and the DR3-window motion (pm3), takes the declared-shape template with any g_inf, and takes
truth masses (LEAK).  With defaults it must equal td1_lib.sky_cx bit for bit (check K2).
Analysis: the record's r_b (DR4SX1 rb_fast, EDGES_W to 30 kAU) against the 64 REF skies, split masks (rule M), pooled excess,
split difference DD, the T4 core / tail statistic.
POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import glob, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_04", "DR4TD1_distance_trend_and_companion_model"))
import td1_lib as D  # noqa: E402  (read-only; imports fa2_lib, pz1_scan, tr1_core, cs1_h4 with their socket guards)
sys.path.pop(0)
L, T, PZ, SX, CM, H4, wbp = D.L, D.T, D.PZ, D.SX, D.CM, D.H4, D.wbp
G, MSUN, KAU, VTCAP = D.G, D.MSUN, D.KAU, D.VTCAP
HDR = ("POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings. "
       "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
EDGES = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]
NB = len(EDGES) - 1
POOLS = {"close": (0.3, 2.0), "wide": (2.0, 30.0), "far5": (5.0, 30.0)}
POOLB = {k: np.array([(EDGES[j] >= lo - 1e-9) and (EDGES[j + 1] <= hi + 1e-9) for j in range(NB)]) for k, (lo, hi) in POOLS.items()}
MINN = 20
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
TEMPL = {"Tc1": ("canonical", 1.0725), "Ta1": ("alt", 1.0900), "Tc2": ("canonical", 1.1375), "Ta2": ("alt", 1.1575)}
FAMS = {"REF": 0, "N": 1, "C": 2, "HI": 3, "LO": 4, "Tc1": 5, "Ta1": 6, "Tc2": 7, "Ta2": 8, "LEAK": 9}
NSKY = {"U": {"REF": 64, "N": 32, "C": 32, "HI": 16, "LO": 16, "Tc1": 16, "Ta1": 16, "Tc2": 16, "Ta2": 16, "LEAK": 16},
        "V": {"REF": 64, "N": 16, "C": 16, "HI": 8, "LO": 8, "Tc1": 8, "Ta1": 8, "Tc2": 8, "Ta2": 8, "LEAK": 8}}
SIDX = {"U": 0, "V": 1}
COMP = ("C", "HI", "LO")
QT = (0.85, 0.90, 0.95)
RIDGE_UP, RIDGE_NARROW = -0.35, 0.20
PMA1 = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/pma1/pma1_stars.npz")
NSS_DIR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract/nss_ids")


# ------------------------------------------------------------------ star response: td1_lib.star_response_x + nss, pm3
def star_response_y(Mv, Gv, dv, s_au, rng, pop, veto=True, resolve=True, dref=None):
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
    var = np.zeros(n); pm = np.zeros((n, 2)); pm3 = np.zeros((n, 2)); dMG = np.zeros(n)
    var[idx] = var_u * (a_mas * fac) ** 2
    pm[idx] = pm4_u * (a_mas * fac)[:, None]
    pm3[idx] = pm3_u * (a_mas * fac)[:, None]
    if dref is not None:
        pm[idx] = pm[idx] * (dd[idx] / dv[idx])[:, None]
        pm3[idx] = pm3[idx] * (dd[idx] / dv[idx])[:, None]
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
    return dict(has=C["has"], pm=pm, pm3=pm3, Mc=np.where(C["has"], C["Mc"], 0.0), dMG=dMG, ruwe=ruwe, f7=f7, f8=f8, f13=f13,
                nss=nss, res=res)


def pair_state_y(M1, M2, G1, G2, d, s_au, rng, pop, sw):
    r1 = star_response_y(M1, G1, d, s_au, rng, pop, **sw)
    r2 = star_response_y(M2, G2, d, s_au, rng, pop, **sw)
    fail = r1["f7"] | r2["f7"] | r1["f8"] | r2["f8"] | r1["f13"] | r2["f13"]
    return dict(pm1=r1["pm"], pm2=r2["pm"], Mc=r1["Mc"] + r2["Mc"], dG1=r1["dMG"], dG2=r2["dMG"], fail=fail,
                ruwe_max=np.fmax(r1["ruwe"], r2["ruwe"]), has1=r1["has"], has2=r2["has"],
                f7=r1["f7"] | r2["f7"], f8=r1["f8"] | r2["f8"], f13=r1["f13"] | r2["f13"],
                res1=r1["res"] & r1["has"], res2=r2["res"] & r2["has"],
                nss1=r1["nss"], nss2=r2["nss"], pm3_1=r1["pm3"], pm3_2=r2["pm3"])


def full_state_y(c, G1, G2, idx, rng, pop, sw):
    return pair_state_y(c["M1_msun"][idx], c["M2_msun"][idx], G1[idx], G2[idx], c["d_pc"][idx], c["sep_kAU"][idx] * 1e3, rng,
                        pop, sw)


# ------------------------------------------------------------------ template: the declared shape with g_inf as a parameter
def template_factor_y(tmpl, c, pool, oi):
    if tmpl is None:
        return None
    foot, ginf = tmpl
    a0 = A0[foot]
    r3 = CM.r3d_of(c, pool, oi)
    Mt = (c["M1_msun"] + c["M2_msun"]) * MSUN
    return wbp.gamma_of_y(G * Mt / r3 ** 2 / a0, ginf, wbp.y_extN(a0))


# ------------------------------------------------------------------ the mock (td1_lib.mock_cx + truth-mass override)
def mock_y(c, star, L1, L2, oi, pool, z1, z2, persp, st, tmpl, mt_true=None):
    s, d = c["sep_kAU"], c["d_pc"]
    Mt_true = c["M1_msun"] * 1 + c["M2_msun"] * 1 if mt_true is None else mt_true
    if st is not None:
        Mt_true = Mt_true + st["Mc"]
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    bf = template_factor_y(tmpl, c, pool, oi)
    bst = 1.0 if bf is None else bf
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale * bst
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale * bst
    dmuE, dmuN = -vE / (4.74047 * d / 1000), -vN / (4.74047 * d / 1000)
    D3 = np.array([1.0, 1.0, 1.0])
    n1 = np.einsum("nij,nj->ni", L1, z1) * D3
    n2 = np.einsum("nij,nj->ni", L2, z2) * D3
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


def _sub(x, idx):
    return None if x is None else x[idx]


def sky_y(GLs, base, srng, lo, hi, pop=None, crng=None, sw=None, tmpl=None, mt_true=None):
    """td1_lib.sky_cx line for line with sky_y's state, any-g_inf template and truth masses."""
    sw = {} if sw is None else sw
    c, star, L1, L2, n = GLs["c"], GLs["star"], GLs["L1"], GLs["L2"], GLs["n"]
    pool = GLs["pool_thermal"]
    oi = base["oi_thermal"].copy()
    z1, z2, zv, cu, cx = (base[k].copy() for k in ("z1", "z2", "zv", "cu", "cx"))
    has_rv, vr_meas = GLs["has_rv"], GLs["vr_meas"]
    G1, G2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    st = None if pop is None else full_state_y(c, G1, G2, np.arange(n), crng, pop, sw)

    def persp_of(idx, zv_):
        vr_mod = CM.systemic_draw(c["l_gal"][idx], c["b_gal"][idx], c["d_pc"][idx], zv_)[2]
        return (star["pmra1"][idx], star["pmdec1"][idx], np.where(has_rv[idx], vr_meas[idx], vr_mod))

    todo = np.arange(n)
    for it in range(SX.SEL_ITERS):
        cs, ss = SX.sub(c, todo, n), SX.sub(star, todo, n)
        o = mock_y(cs, ss, L1[todo], L2[todo], oi[todo], pool, z1[todo], z2[todo], persp_of(todo, zv[todo]),
                   D.sub_state(st, todo), tmpl, _sub(mt_true, todo))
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
            D.put(st, todo, full_state_y(c, G1, G2, todo, crng, pop, sw))
    allx = np.arange(n)
    o = mock_y(c, star, L1, L2, oi, pool, z1, z2, persp_of(allx, zv), st, tmpl, mt_true)
    return o, st, int(len(todo))


def sky_seed(t, fam, k):
    if fam == "REF":
        return PZ.SEED_SKY[t] + k
    return 20261205000 + 100000 * SIDX[t] + 1000 * FAMS[fam] + k


def make_sky(GLs, t, fam, k, mt_leak=None):
    seed = sky_seed(t, fam, k)
    base = PZ.base_draws(GLs, seed)
    srng = np.random.default_rng([seed, 77, 0])
    crng = np.random.default_rng([seed, 500 + FAMS[fam]])
    pop = T.pop_of(fam) if fam in COMP else None
    tmpl = TEMPL.get(fam)
    mt = mt_leak if fam == "LEAK" else None
    return sky_y(GLs, base, srng, *PZ.WIN[t], pop=pop, crng=crng, tmpl=tmpl, mt_true=mt)


# ------------------------------------------------------------------ sample-level inputs (velocity-free)
def leak_masses(sm):
    """truth total mass from extinction-corrected G (fa2_lib.dereddened, E6), builder distance."""
    s2 = L.dereddened(sm)
    o, _ = L.transformed2(s2)
    return o["M1"] + o["M2"]


def nss_union_ids():
    from astropy.io import fits
    ids = []
    for f in sorted(glob.glob(os.path.join(NSS_DIR, "*_ids.fits"))):
        d = fits.open(f)[1].data
        ids.append(np.asarray(d["source_id"], np.int64))
        if "source_id_secondary" in d.columns.names:
            ids.append(np.asarray(d["source_id_secondary"], np.int64))
    return np.unique(np.concatenate(ids))


def pair_inputs(sm, tag):
    """velocity-free per-pair inputs for the splits (data side), plus the T5 per-star noise inputs for the skies."""
    ext = PZ.EXT_U if tag == "U" else PZ.EXT_V
    S = np.load(os.path.join(ext, "stage_A.npz"))
    sid = S["source_id"]; o = np.argsort(sid)
    out = {"bp1": sm["bp_rp1"], "bp2": sm["bp_rp2"], "b_gal": sm["c"]["b_gal"], "dcat": sm["c"]["d_pc"].copy(),
           "AG": 0.83 * 0.5 * (np.nan_to_num(sm["av1"]) + np.nan_to_num(sm["av2"])) *
           (1 - np.exp(-sm["c"]["d_pc"] * np.abs(np.sin(np.radians(sm["c"]["b_gal"]))) / 125.0))}
    for k, x in (("1", sm["sid1"]), ("2", sm["sid2"])):
        j = o[np.searchsorted(sid[o], x)]
        assert np.all(sid[j] == x)
        out["ipd" + k] = np.asarray(S["ipd_frac_multi_peak"][j], float)
    del S, sid, o
    if tag == "U":
        uni = nss_union_ids()
        out["nssids"] = np.isin(sm["sid1"], uni) | np.isin(sm["sid2"], uni)
        z = np.load(PMA1)
        ps = z["source_id"]; po = np.argsort(ps)
        for k, x in (("1", sm["sid1"]), ("2", sm["sid2"])):
            j = po[np.clip(np.searchsorted(ps[po], x), 0, len(ps) - 1)]
            hit = ps[j] == x
            out["hasS" + k] = hit
            out["S" + k] = np.where(hit, np.asarray(z["S"][j], float), np.nan)
            out["nss3_" + k] = np.where(hit, np.asarray(z["nss3"][j], float), 0.0)
            out["kscale" + k] = np.where(hit, np.asarray(z["kscale"][j], float), np.nan)
            cv = np.asarray(z["cov3"][:, j], float)
            out["cov3_" + k] = np.where(hit[None, :], cv, np.nan)
        out["dr3nss"] = (out["nss3_1"] > 0) | (out["nss3_2"] > 0)
        out["ipdflag"] = (out["ipd1"] >= 1) | (out["ipd2"] >= 1)
        out["flag_data"] = out["nssids"] | out["dr3nss"] | out["ipdflag"]
        out["hasS"] = out["hasS1"] & out["hasS2"]
    q = np.quantile(out["dcat"][(sm["c"]["sep_kAU"] >= 0.3) & (sm["c"]["sep_kAU"] < 30)], [0.2, 0.4, 0.6, 0.8])
    out["dq"] = np.searchsorted(q, out["dcat"], "right")
    return out


def mock_S(pin, dpm1, dpm2, rng):
    """T5 sky S per star: |z + L3^-1 dmu / sqrt(k)| (z ~ N(0, I_2)); NaN where the star has no pma1 entry."""
    out = []
    for k, dpm in (("1", dpm1), ("2", dpm2)):
        sa, sd, rr = pin["cov3_" + k]
        rr = np.nan_to_num(rr)
        ks = pin["kscale" + k]
        z = rng.standard_normal((len(ks), 2))
        if dpm is None:
            w = z
        else:
            # whitening with the DR3 covariance: L = [[sa, 0], [rr sd, sd sqrt(1 - rr^2)]]
            a = dpm[:, 0] / sa
            b = (dpm[:, 1] - rr * sd * a) / (sd * np.sqrt(1 - rr ** 2))
            w = z + np.stack([a, b], 1) / np.sqrt(ks)[:, None]
        out.append(np.where(np.isfinite(ks), np.hypot(w[:, 0], w[:, 1]), np.nan))
    return out[0], out[1]


# ------------------------------------------------------------------ analysis
class Model:
    """model medians and tail quantiles per bin (DR4SX1's extended DP8 model population)."""

    def __init__(self):
        skX, vtX, _ = SX.SM.extended_model("thermal")
        self.med = np.empty(NB); self.q = np.empty((NB, len(QT)))
        for j in range(NB):
            m = (skX >= EDGES[j]) & (skX < EDGES[j + 1]) & (vtX < VTCAP)
            self.med[j] = np.median(vtX[m])
            self.q[j] = np.quantile(vtX[m], QT)


def bin_index(sk):
    b = np.searchsorted(EDGES, sk, "right") - 1
    return np.where((sk >= EDGES[0]) & (sk < EDGES[-1]), b, -1)


def rb_of(vt, bi, mask, med):
    out = np.full(NB, np.nan); n = np.zeros(NB, int)
    ok = mask & (vt < VTCAP) & (bi >= 0)
    v, b = vt[ok], bi[ok]
    o = np.argsort(b, kind="stable"); v, b = v[o], b[o]
    st = np.searchsorted(b, np.arange(NB + 1))
    for j in range(NB):
        x = v[st[j]:st[j + 1]]
        n[j] = len(x)
        if len(x):
            out[j] = np.median(x) / med[j] - 1
    return out, n


def tail_of(vt, bi, mask, mq):
    out = np.full(NB, np.nan)
    ok = mask & (vt < VTCAP) & (bi >= 0)
    for j in range(NB):
        x = vt[ok & (bi == j)]
        if len(x) >= 5:
            out[j] = float(np.mean(np.quantile(x, QT) / mq[j] - 1))
    return out


class Ref:
    """the 64 REF skies of a sample: per-sky bin index and vtilde; r_b statistics for any mask."""

    def __init__(self, VT, SK, model):
        self.VT, self.BI, self.model = VT, np.stack([bin_index(s) for s in SK]), model

    def rb(self, mask):
        R = np.stack([rb_of(v, b, mask, self.model.med)[0] for v, b in zip(self.VT, self.BI)])
        return np.nanmean(R, 0), np.nanstd(R, 0, ddof=1), R

    def core_tail(self, mask):
        C = np.stack([rb_of(v, b, mask, self.model.med)[0] for v, b in zip(self.VT, self.BI)])
        Tt = np.stack([tail_of(v, b, mask, self.model.q) for v, b in zip(self.VT, self.BI)])
        return C, Tt


def pooled(delta, w, pool, n):
    m = POOLB[pool] & np.isfinite(delta) & np.isfinite(w) & (n >= MINN) & (w > 0)
    if not m.any():
        return np.nan
    return float(np.sum(w[m] * delta[m]) / np.sum(w[m]))


def pooled_mc(sd, w, pool, n, R=64):
    m = POOLB[pool] & np.isfinite(sd) & np.isfinite(w) & (n >= MINN) & (w > 0)
    if not m.any():
        return np.nan
    return float(math.sqrt(np.sum(w[m] ** 2 * (sd[m] / math.sqrt(R)) ** 2)) / np.sum(w[m]))


def group_stats(vt, bi, mask, ref, cache=None):
    """Delta per bin, REF SD per bin (weights), counts, for one group mask."""
    key = None
    if cache is not None:
        key = mask.tobytes()
        if key in cache:
            mu, sd = cache[key]
        else:
            mu, sd, _ = ref.rb(mask); cache[key] = (mu, sd)
    else:
        mu, sd, _ = ref.rb(mask)
    r, n = rb_of(vt, bi, mask, ref.model.med)
    return dict(delta=r - mu, mu=mu, sd=sd, n=n, w=1.0 / sd ** 2, rb=r)


def dd_of(gA, gB, pool):
    pA = pooled(gA["delta"], gA["w"], pool, gA["n"]); pB = pooled(gB["delta"], gB["w"], pool, gB["n"])
    mc = math.hypot(pooled_mc(gA["sd"], gA["w"], pool, gA["n"]), pooled_mc(gB["sd"], gB["w"], pool, gB["n"]))
    return pA - pB, pA, pB, mc


# ------------------------------------------------------------------ split masks (rule M)
def ridge_offsets(MG, col, sel):
    ok = sel & np.isfinite(MG) & np.isfinite(col)
    e = np.arange(-0.5, 5.0001, 0.1)
    cen, med = [], []
    for lo, hi in zip(e[:-1], e[1:]):
        m = ok & (col >= lo) & (col < hi)
        if m.sum() >= 20:
            cen.append(0.5 * (lo + hi)); med.append(np.median(MG[m]))
    cen, med = np.array(cen), np.array(med)
    inside = np.isfinite(MG) & np.isfinite(col) & (col >= cen[0]) & (col <= cen[-1])
    r = np.full(len(MG), np.nan)
    r[inside] = MG[inside] - np.interp(col[inside], cen, med)
    return r


def masks(obs, pin, tag, sky=None, t8seed=7):
    """split masks from one sky's (or the data's) observables. obs: sk, dist, g1, g2 (as observed). sky: dict with nss1/nss2
    (companion skies) and S1/S2 (sky S; U only)."""
    sk = obs["sk"]
    win = (sk >= 0.3) & (sk < 30.0)
    out = {"win": win}
    # T1
    MG1 = obs["g1"] - 5 * np.log10(obs["dist"] / 10); MG2 = obs["g2"] - 5 * np.log10(obs["dist"] / 10)
    n = len(sk)
    r = ridge_offsets(np.concatenate([MG1, MG2]), np.concatenate([pin["bp1"], pin["bp2"]]), np.concatenate([win, win]))
    d1, d2 = r[:n], r[n:]
    el = win & np.isfinite(d1) & np.isfinite(d2)
    A = el & ((d1 <= RIDGE_UP) | (d2 <= RIDGE_UP)); B = el & (np.abs(d1) <= RIDGE_NARROW) & (np.abs(d2) <= RIDGE_NARROW)
    out["T1"] = (A, B, el)
    # T7
    dc = np.abs(pin["bp1"] - pin["bp2"]); dg = np.abs(obs["g1"] - obs["g2"])
    ct = win & np.isfinite(dc) & (dc <= 0.05)
    out["T7"] = (ct & (dg >= 0.25), ct & (dg < 0.10), ct & ((dg >= 0.25) | (dg < 0.10)))
    # T8 (matched)
    ab = np.abs(pin["b_gal"])
    out["T8"] = match_groups(win & (ab < 20), win & (ab >= 40), sk, pin["dq"], t8seed)
    if tag == "U":
        flag = pin["flag_data"].copy()
        if sky is not None and "nss1" in sky:
            flag |= sky["nss1"] | sky["nss2"]
        out["T2"] = (win & flag, win & ~flag, win)
        if sky is not None and "S1" in sky:
            S1, S2 = sky["S1"], sky["S2"]
        else:
            S1, S2 = pin["S1"], pin["S2"]
        hs = np.isfinite(S1) & np.isfinite(S2)
        Smax = np.fmax(S1, S2)
        out["T5"] = (win & hs & (Smax > 3), win & hs & (Smax <= 3), win & hs)
        # information sub-variants of T2 (data columns only)
        for nm, f in (("T2nss", pin["nssids"]), ("T2dr3", pin["dr3nss"]), ("T2ipd", pin["ipdflag"])):
            out[nm] = (win & f, win & ~pin["flag_data"], win & (f | ~pin["flag_data"]))
    out["T8AG"] = None
    return out


def match_groups(A0, B0, sk, dq, seed):
    """cells = r_b bin x distance quintile; the larger group subsampled to the smaller one's count in each cell."""
    rng = np.random.default_rng(seed)
    bi = bin_index(sk)
    cell = np.where(bi >= 0, bi * 5 + dq, -1)
    A = np.zeros(len(sk), bool); B = np.zeros(len(sk), bool)
    for c in range(NB * 5):
        ia = np.flatnonzero(A0 & (cell == c)); ib = np.flatnonzero(B0 & (cell == c))
        m = min(len(ia), len(ib))
        if m == 0:
            continue
        A[rng.choice(ia, m, replace=False) if len(ia) > m else ia] = True
        B[rng.choice(ib, m, replace=False) if len(ib) > m else ib] = True
    return (A, B, A0 | B0)


def ag_masks(sk, pin, win, seed=7):
    q1, q2 = np.quantile(pin["AG"][win], [1 / 3, 2 / 3])
    return match_groups(win & (pin["AG"] > q2), win & (pin["AG"] <= q1), sk, pin["dq"], seed)


SPLIT_TESTS = {"U": [("T1", "wide"), ("T1", "close"), ("T2", "close"), ("T2", "far5"), ("T5", "wide"), ("T5", "close"),
                     ("T7", "wide"), ("T7", "close"), ("T8", "wide"), ("T8", "close")],
               "V": [("T8", "wide"), ("T8", "close")]}
HEADLINE = {"U": [("T1", "wide"), ("T2", "close"), ("T2", "far5"), ("T4", "wide"), ("T5", "wide"), ("T7", "wide"), ("T8", "wide")],
            "V": [("T8", "wide")]}


def analyse(vt, sk, obs, pin, tag, ref, sky=None, cache=None):
    """every statistic of one sky (or the data). Returns dict key 'Tn:pool' -> dict(Y, PA, PB, mc, nA, nB, perbin)."""
    bi = bin_index(sk)
    M = masks(obs, pin, tag, sky)
    out = {}
    for test, pool in SPLIT_TESTS[tag]:
        A, B, _ = M[test]
        gA = group_stats(vt, bi, A, ref, cache); gB = group_stats(vt, bi, B, ref, cache)
        Y, PA, PB, mc = dd_of(gA, gB, pool)
        out[f"{test}:{pool}"] = dict(Y=Y, PA=PA, PB=PB, mc=mc, nA=int((A & POOLmask(sk, pool)).sum()),
                                     nB=int((B & POOLmask(sk, pool)).sum()),
                                     perbin=(gA["delta"] - gB["delta"]).tolist())
    # T8 by A_G terciles (information)
    win = M["win"]
    A, B, _ = ag_masks(sk, pin, win)
    gA = group_stats(vt, bi, A, ref, cache); gB = group_stats(vt, bi, B, ref, cache)
    for pool in ("wide", "close"):
        Y, PA, PB, mc = dd_of(gA, gB, pool)
        out[f"T8AG:{pool}"] = dict(Y=Y, PA=PA, PB=PB, mc=mc)
    # T4 (all pairs in the window)
    out.update(t4_stats(vt, bi, win, ref))
    return out, M


def POOLmask(sk, pool):
    lo, hi = POOLS[pool]
    return (sk >= lo) & (sk < hi)


_T4REF = {}


def t4_ref(ref, win):
    key = (id(ref), win.tobytes())
    if key not in _T4REF:
        C, Tt = ref.core_tail(win)
        _T4REF[key] = dict(muC=np.nanmean(C, 0), muT=np.nanmean(Tt, 0), sdS=np.nanstd(Tt - C, 0, ddof=1),
                           sdC=np.nanstd(C, 0, ddof=1), sdT=np.nanstd(Tt, 0, ddof=1))
    return _T4REF[key]


def t4_stats(vt, bi, win, ref):
    R = t4_ref(ref, win)
    core, n = rb_of(vt, bi, win, ref.model.med)
    tail = tail_of(vt, bi, win, ref.model.q)
    dC, dT = core - R["muC"], tail - R["muT"]
    S = dT - dC
    w = 1 / R["sdS"] ** 2
    out = {}
    for pool in ("wide", "close"):
        out[f"T4:{pool}"] = dict(Y=pooled(S, w, pool, n), core=pooled(dC, 1 / R["sdC"] ** 2, pool, n),
                                 tail=pooled(dT, 1 / R["sdT"] ** 2, pool, n), perbin=S.tolist(),
                                 mc=pooled_mc(R["sdS"], w, pool, n))
    return out
