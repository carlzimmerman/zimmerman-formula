#!/usr/bin/env python3
"""DR4EC1 run (criteria FROZEN_CRITERIA.md, committed alone first as 0d11724608).

The eccentricity law f(e) ~ e^alpha from the folded angle between the sky separation and the relative proper motion of DR4SX1's
sample U (d < 250 pc only, asserted), the Newtonian r_b at the measured alpha, the excess and the rise; frame gate, twins TA-TE,
checks.  POST HOC, information only, no weight for any registered label.  Machinery imported unchanged from DR4SX1 (mock_x,
cut_ok, draw_orbits_x, orbit_pool_x, conditioned_sky, sky_rb, boost_add), DR4NZ1 (orbit_pool, chol), DR4CS1 (systemic_draw,
boost_of), the builder (delta_mu_and_sigma).  kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B ec1_run.py
"""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os, time, warnings
import numpy as np
warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SXD = os.path.join(ROOT, "closure_2026_12_03/DR4SX1_rb_outside_2_30_kau")
sys.path.insert(0, SXD)
import sx1_run as SX  # noqa: E402  (read-only; imports DR4CS1's harness, DR4NZ1, DP8, the builder)
sys.path.pop(0)
CM, nz, wbp, B, SM, dp8 = SX.CM, SX.nz, SX.wbp, SX.B, SX.SM, SX.dp8
from scipy.interpolate import CubicSpline  # noqa: E402
from scipy.stats import chi2 as CHI2  # noqa: E402

EXT = SX.EXT
CATU = SX.CATU
CK = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/ec1")
EDGES = SX.EDGES_W
NB = len(EDGES) - 1
CLOSE, WIDE, FAR = list(range(0, 5)), list(range(5, 12)), list(range(12, 15))
NG = 18
AGRID = np.round(np.arange(-0.8, 3.0001, 0.05), 4)
RB_ALPHAS = [-0.5, -0.25, 0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5]
R = 64
SNR_T = (5.0, 10.0)
CHUNK = 400_000
SEED_E, SEED_RB, SEED_TW = 20261207000, 20261207100, 20261207500
SUBS = ("all", "clean", "top", "th4")
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing. No line here says data confirm, support or rule out a theory."
D = {}


# ------------------------------------------------------------------ helpers
def fold(pa_deg, dE, dN):
    sE, sN = np.sin(np.radians(pa_deg)), np.cos(np.radians(pa_deg))
    c = np.abs(sE * dE + sN * dN) / np.hypot(dE, dN)
    return np.degrees(np.arccos(np.clip(c, 0.0, 1.0)))


def gbin(g):
    return np.minimum((g / 5.0).astype(int), NG - 1)


def snr_of(dE, dN, st):
    dmu, sd = B.delta_mu_and_sigma(dE, dN, 0.0, 0.0, st["pmra_error1"], st["pmdec_error1"], st["pmra_error2"], st["pmdec_error2"])
    return dmu / sd


def wfun(a, e):
    return np.ones_like(e) if a is None else (1.0 + a) * e ** a


def orbit_pool_alpha(n, rng, alpha):
    """SX.orbit_pool_x with f(e) = (1+alpha) e^alpha and e kept (sorted with the pool); alpha = 1 uses sqrt as DR4NZ1."""
    u0 = rng.uniform(0, 1, n)
    e = np.sqrt(u0) if alpha == 1.0 else (u0 if alpha == 0.0 else u0 ** (1.0 / (1.0 + alpha)))
    Ma = rng.uniform(0, 2 * np.pi, n); E = Ma.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    b_ = np.sqrt(1 - e ** 2)
    xo, yo = np.cos(E) - e, b_ * np.sin(E)
    Ed = 1 / (1 - e * np.cos(E))
    vxo, vyo = -np.sin(E) * Ed, b_ * np.cos(E) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n)
    ci = rng.uniform(-1, 1, n); si = np.sqrt(1 - ci ** 2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    P = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Q = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * P + yo * Q
    v3 = vxo * P + vyo * Q
    u = np.hypot(r3[0], r3[1])
    o = np.argsort(u)
    u = u[o]
    vx, vy = v3[0][o] * np.sqrt(u), v3[1][o] * np.sqrt(u)
    phi = np.arctan2(r3[1], r3[0])[o]
    zl = r3[2][o]
    W = np.concatenate([[0.0], np.cumsum(u ** 0.6)])
    return dict(u=u, vx=vx, vy=vy, phi=phi, zl=zl, W=W, e=e[o])


def make_pool(alpha):
    return orbit_pool_alpha(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), alpha)


def take(dct, idx):
    return {k: v[idx] for k, v in dct.items()}


# ------------------------------------------------------------------ likelihood engine
def engine(bi, pool, alphas, fpm=1.0, tag=0, var_idx=()):
    """per-pair conditional histograms of the folded angle for every pair of word/info bin bi (passing cut_ok and S/N >= t)."""
    lo, hi = EDGES[bi], EDGES[bi + 1]
    idx = np.flatnonzero((D["s"] >= lo) & (D["s"] < hi))
    npair = len(idx)
    K = max(300, int(math.ceil(1.2e6 / npair)))
    nA = len(alphas)
    H = {t: np.zeros((nA, npair * NG)) for t in SNR_T}
    Hev = np.zeros((nA, npair * NG))
    V = {ia: [np.zeros(npair), np.zeros(npair), np.zeros(npair * NG)] for ia in var_idx}
    rng = np.random.default_rng([SEED_E, bi, tag])
    loc_all = np.repeat(np.arange(npair), K)
    kk_all = np.tile(np.arange(K), npair)
    n_ok = 0
    for c0 in range(0, len(loc_all), CHUNK):
        loc, kk = loc_all[c0:c0 + CHUNK], kk_all[c0:c0 + CHUNK]
        gi = idx[loc]
        m = len(gi)
        cs, ss = take(D["c"], gi), take(D["star"], gi)
        oi = SX.draw_orbits_x(pool, cs["sep_kAU"], rng)
        z1, z2, zv = rng.standard_normal((m, 3)), rng.standard_normal((m, 3)), rng.standard_normal((m, 3))
        vr = np.where(D["has_rv"][gi], D["vr"][gi], CM.systemic_draw(cs["l_gal"], cs["b_gal"], cs["d_pc"], zv)[2])
        o = SX.mock_x(cs, ss, D["L1"][gi], D["L2"][gi], oi, pool, z1, z2, fpm=fpm, persp=(ss["pmra1"], ss["pmdec1"], vr))
        ok = SX.cut_ok(o, ss)
        sn = snr_of(o["dE"], o["dN"], ss)
        g = gbin(fold(cs["pa_deg"], o["dE"], o["dN"]))
        e = pool["e"][oi]
        key = loc * NG + g
        n_ok += int(ok.sum())
        p = {t: ok & (sn >= t) for t in SNR_T}
        pev = p[5.0] & (kk % 2 == 0)
        for ia, a in enumerate(alphas):
            w = wfun(a, e)
            for t in SNR_T:
                H[t][ia] += np.bincount(key[p[t]], weights=w[p[t]], minlength=npair * NG)
            Hev[ia] += np.bincount(key[pev], weights=w[pev], minlength=npair * NG)
            if ia in V:
                q = p[5.0]
                V[ia][0] += np.bincount(loc[q], weights=w[q], minlength=npair)
                V[ia][1] += np.bincount(loc[q], weights=w[q] ** 2, minlength=npair)
                V[ia][2] += np.bincount(key[q], weights=w[q] ** 2, minlength=npair * NG)
    f4 = lambda x: x.reshape(nA, npair, NG).astype(np.float32)
    out = dict(idx=idx, K=K, frac_ok=n_ok / len(loc_all), H5=f4(H[5.0]), H10=f4(H[10.0]), Hev=f4(Hev))
    out["V"] = {ia: (v[0], v[1], v[2].reshape(npair, NG)) for ia, v in V.items()}
    return out


def mix_of(Hs, sel):
    """stacked model (nA, NG) for the selected pairs; pairs with no passing draw are dropped (returned mask)."""
    tot = Hs.sum(2)
    val = sel & np.all(tot > 0, axis=0)
    hn = Hs[:, val, :] / tot[:, val][:, :, None]
    return hn.mean(1), val


def lnl(mix, cnt):
    return np.log(np.maximum(mix, 1e-300)) @ cnt


def fit(lnL, grid=AGRID):
    cs = CubicSpline(grid, lnL)
    fine = np.linspace(grid[0], grid[-1], 7601)
    lf = cs(fine)
    j = int(np.argmax(lf))
    inn = fine[lf >= lf[j] - 0.5]
    return dict(alpha=float(fine[j]), sigma=float((inn.max() - inn.min()) / 2), lo=float(inn.min()), hi=float(inn.max()),
                edge=bool(inn.min() <= grid[0] + 1e-9 or inn.max() >= grid[-1] - 1e-9), lmax=float(lf[j]))


def gof(mix_a, cnt):
    n = cnt.sum()
    ex = n * mix_a
    c2 = float(np.sum((cnt - ex) ** 2 / np.maximum(ex, 1e-12)))
    return c2, float(CHI2.sf(c2, NG - 2))


def fit_set(EN, gb_all, pass_all, mask=None, key="H5", bins=range(NB)):
    """per-bin lnL arrays and fits for one 'data' realisation (per-pair angle bins and S/N pass)."""
    res = {}
    for bi in bins:
        E = EN[bi]
        idx = E["idx"]
        sel = pass_all[idx] if mask is None else (pass_all[idx] & mask[idx])
        mix, val = mix_of(E[key], sel)
        cnt = np.bincount(gb_all[idx][val], minlength=NG).astype(float)
        L = lnl(mix, cnt)
        f = fit(L)
        ia = int(np.argmin(np.abs(AGRID - f["alpha"])))
        f["chi2"], f["p_gof"] = gof(mix[ia], cnt)
        f["n"] = int(cnt.sum()); f["lnL"] = L
        res[bi] = f
    return res


def pool_fit(res, bins):
    L = sum(res[b]["lnL"] for b in bins)
    return fit(L)


# ------------------------------------------------------------------ conditioned mock sky returning the full observables
def cond_sky_full(h, pool, seed):
    """SX.conditioned_sky (rejection on cut_ok, <= SEL_ITERS rounds) with the pool as given, returning dE, dN as well."""
    c, star, L1, L2, n = D["c"], D["star"], D["L1"], D["L2"], D["n"]
    rng = np.random.default_rng(seed)
    oi = SX.draw_orbits_x(pool, c["sep_kAU"], rng)
    z1, z2, zv = rng.standard_normal((n, 3)), rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
    cu, cx = rng.random(n), rng.standard_normal((n, 2))
    srng = np.random.default_rng([seed, 77])

    def persp_of(idx, zv_):
        vr_mod = CM.systemic_draw(c["l_gal"][idx], c["b_gal"][idx], c["d_pc"][idx], zv_)[2]
        return (star["pmra1"][idx], star["pmdec1"][idx], np.where(D["has_rv"][idx], D["vr"][idx], vr_mod))
    todo = np.arange(n)
    for it in range(SX.SEL_ITERS):
        cs, ss = SX.sub(c, todo, n), SX.sub(star, todo, n)
        bo, ad = SX.boost_add(h, cs, pool, oi[todo], cu[todo], cx[todo])
        o = SX.mock_x(cs, ss, L1[todo], L2[todo], oi[todo], pool, z1[todo], z2[todo], boost=bo, add=ad, persp=persp_of(todo, zv[todo]))
        todo = todo[~SX.cut_ok(o, ss)]
        if len(todo) == 0:
            break
        oi[todo] = SX.draw_orbits_x(pool, c["sep_kAU"][todo], srng)
        z1[todo] = srng.standard_normal((len(todo), 3)); z2[todo] = srng.standard_normal((len(todo), 3))
        zv[todo] = srng.standard_normal((len(todo), 3)); cu[todo] = srng.random(len(todo)); cx[todo] = srng.standard_normal((len(todo), 2))
    allx = np.arange(n)
    bo, ad = SX.boost_add(h, c, pool, oi, cu, cx)
    o = SX.mock_x(c, star, L1, L2, oi, pool, z1, z2, boost=bo, add=ad, persp=persp_of(allx, zv))
    o["snr"] = snr_of(o["dE"], o["dN"], star)
    o["unresolved"] = int(len(todo))
    return o


def tw_data(o, rotate=False):
    dE, dN = (-o["dN"], o["dE"]) if rotate else (o["dE"], o["dN"])
    return gbin(fold(D["c"]["pa_deg"], dE, dN)), o["snr"] >= 5.0, o["snr"] >= 10.0


# ------------------------------------------------------------------ main
def main():
    t0 = time.time()
    os.makedirs(CK, exist_ok=True)
    lines, RES = [], {"criteria_commit": "0d11724608"}
    P = lambda s_="": (print(s_, flush=True), lines.append(s_))
    P("DR4EC1: eccentricity law from separation-velocity angles (POST HOC, information only). " + HDR)
    rows = list(csv.DictReader(open(CATU)))
    n = len(rows)
    fcol = lambda k: np.array([float(r[k]) for r in rows])
    c = {k: fcol(k) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance")}
    assert np.all(c["d_pc"] < 250.0), "a pair at d >= 250 pc in sample U"
    assert SX.H.sha256(CATU).startswith("d33195d271bf28f6")
    sid1 = np.array([int(r["source_id1"]) for r in rows]); sid2 = np.array([int(r["source_id2"]) for r in rows])
    th_cat, ruwe_max = fcol("theta_arcsec"), fcol("ruwe_max")
    S = np.load(os.path.join(EXT, "stage_A.npz"))
    sid = S["source_id"]; o_ = np.argsort(sid)
    cz = np.load(os.path.join(EXT, "stage_G_corr_primary.npz")); cs_ = cz["source_id"]; co = np.argsort(cs_)
    star = {}
    for t, x in (("1", sid1), ("2", sid2)):
        k = o_[np.searchsorted(sid[o_], x)]
        assert np.all(sid[k] == x)
        for f in ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "pmra", "pmdec",
                  "radial_velocity", "ra", "dec"):
            star[f + t] = np.asarray(S[f][k], float)
        j = co[np.clip(np.searchsorted(cs_[co], x), 0, len(cs_) - 1)]
        have = cs_[j] == x
        star["r_pa" + t] = np.where(have, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(have, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
    del S
    r1, r2 = star["radial_velocity1"], star["radial_velocity2"]
    has_rv = np.isfinite(r1) | np.isfinite(r2)
    vr = np.where(np.isfinite(r1) & np.isfinite(r2), 0.5 * (r1 + r2), np.where(np.isfinite(r1), r1, np.where(np.isfinite(r2), r2, 0.0)))
    L1, L2 = nz.chol(star, "1"), nz.chol(star, "2")
    D.update(c=c, star=star, n=n, has_rv=has_rv, vr=vr, L1=L1, L2=L2, s=c["sep_kAU"])
    SX.GL.update(c=c, star=star, n=n, has_rv=has_rv, vr_meas=vr, L1=L1, L2=L2)
    subsets = {"all": np.ones(n, bool), "clean": ruwe_max <= SX.RUWE_EDGES[0], "top": ruwe_max > SX.RUWE_EDGES[1], "th4": th_cat >= 4.0}
    SX.GL["subsets"] = subsets
    skX, vtX, _ = SM.extended_model("thermal")
    SX.GL["modmed_W"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(EDGES[:-1], EDGES[1:])])
    SX.GL["modmed_I"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(SX.EDGES_I[:-1], SX.EDGES_I[1:])])
    # ------------------------------------------------------------ measured r_b (DR4SX1) and K1
    sxr = json.load(open(os.path.join(SXD, "sx1_results.json")))
    meas = {sn: {k: np.array(sxr["measured"][sn][k], float) for k in ("rb", "sig", "n")} for sn in SUBS}
    _, vt_d, _ = wbp.ingest_csv(CATU)
    rr = dp8.sepbins_data(c["sep_kAU"], vt_d, skX, vtX, edges=EDGES)
    k1 = bool(np.allclose([x["ratio"] for x in rr], meas["all"]["rb"], atol=1e-12, rtol=0))
    P(f"  sample U {n:,d} pairs (d < 250 pc asserted). K1 measured r_b recomputed = DR4SX1's: {'PASS' if k1 else 'FAIL'}")
    # ------------------------------------------------------------ data angles
    dE_d, dN_d = star["pmra1"] - star["pmra2"], star["pmdec1"] - star["pmdec2"]
    snr_d = snr_of(dE_d, dN_d, star)
    g_d = gbin(fold(c["pa_deg"], dE_d, dN_d))
    g_rot = gbin(fold(c["pa_deg"], -dN_d, dE_d))
    pass_d = {5.0: snr_d >= 5.0, 10.0: snr_d >= 10.0}
    # ------------------------------------------------------------ frame gate F1, F2; pool check
    ra1, de1, ra2, de2 = (np.radians(star[k]) for k in ("ra1", "dec1", "ra2", "dec2"))
    pa_re = np.degrees(np.arctan2(np.sin(ra2 - ra1) * np.cos(de2), np.cos(de1) * np.sin(de2) - np.sin(de1) * np.cos(de2) * np.cos(ra2 - ra1))) % 360
    dpa = np.abs((pa_re - c["pa_deg"] + 180) % 360 - 180)
    F1 = bool(dpa.max() < 1e-6)
    pool1 = make_pool(1.0)
    pref = nz.orbit_pool(200_000, np.random.default_rng(4711)); pmy = orbit_pool_alpha(200_000, np.random.default_rng(4711), 1.0)
    kpool1 = all(np.array_equal(pref[k], pmy[k]) for k in pref)
    pflat = SX.orbit_pool_x(200_000, np.random.default_rng(4711), "flat"); pmy0 = orbit_pool_alpha(200_000, np.random.default_rng(4711), 0.0)
    kpool0 = all(np.array_equal(pflat[k], pmy0[k]) for k in pflat)
    del pref, pmy, pflat, pmy0
    rngF = np.random.default_rng(5)
    oiF = SX.draw_orbits_x(pool1, c["sep_kAU"], rngF)
    zz = np.zeros((n, 3))
    oF = SX.mock_x(c, star, L1, L2, oiF, pool1, zz, zz)
    gm = fold(c["pa_deg"], oF["dE"], oF["dN"])
    ph = pool1["phi"][oiF]
    gorb = np.degrees(np.arccos(np.clip(np.abs(np.cos(ph) * pool1["vx"][oiF] + np.sin(ph) * pool1["vy"][oiF]) /
                                        np.hypot(pool1["vx"][oiF], pool1["vy"][oiF]), 0, 1)))
    F2 = bool(np.max(np.abs(gm - gorb)) < 1e-6)
    P(f"  frame gate: F1 PA recomputed from ra/dec = pa_deg (max |diff| {dpa.max():.1e} deg): {'PASS' if F1 else 'FAIL'}; "
      f"F2 mock sky-frame angle = orbit-frame angle (max |diff| {np.max(np.abs(gm - gorb)):.1e} deg): {'PASS' if F2 else 'FAIL'}; "
      f"pools with e kept equal DR4NZ1 thermal {kpool1} / DR4SX1 flat {kpool0}")
    RES["checks"] = dict(K1=k1, F1=F1, F2=F2, pool_thermal=kpool1, pool_flat=kpool0, F1_maxdiff=float(dpa.max()))
    if not (F1 and F2 and kpool1 and kpool0 and k1):
        json.dump(RES, open(os.path.join(HERE, "ec1_results.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, "ec1_results.out"), "w").write("\n".join(lines) + "\n")
        raise SystemExit("frame gate or a check failed: stopping before any alpha")
    # ------------------------------------------------------------ K3: cond_sky_full = SX.conditioned_sky (H0, thermal)
    SX.GL["pool_thermal"] = pool1
    o3 = cond_sky_full("H0", pool1, 123)
    rng3 = np.random.default_rng(123)
    base = dict(oi_thermal=SX.draw_orbits_x(pool1, c["sep_kAU"], rng3), z1=rng3.standard_normal((n, 3)), z2=rng3.standard_normal((n, 3)),
                zv=rng3.standard_normal((n, 3)), cu=rng3.random(n), cx=rng3.standard_normal((n, 2)))
    sk3, vt3, _ = SX.conditioned_sky("H0", base, np.random.default_rng([123, 77]))
    k3 = bool(np.array_equal(sk3, o3["sk"]) and np.array_equal(vt3, o3["vt"]))
    P(f"  K3 conditioned sky with dE, dN equals DR4SX1's conditioned_sky (H0): {'PASS' if k3 else 'FAIL'}")
    RES["checks"]["K3"] = k3
    # ------------------------------------------------------------ engines (flat pool, reweighted), checkpointed
    ia1, ia2 = int(np.argmin(np.abs(AGRID - 1.0))), int(np.argmin(np.abs(AGRID - 2.0)))
    poolF = make_pool(0.0)
    EN, EN13 = {}, {}
    for bi in range(NB):
        f_ = os.path.join(CK, f"engine_b{bi}.npz")
        if os.path.exists(f_):
            z = np.load(f_, allow_pickle=True); EN[bi] = z["E"].item()
        else:
            EN[bi] = engine(bi, poolF, list(AGRID), tag=0, var_idx=(ia1, ia2))
            np.savez(f_, E=np.array(EN[bi], dtype=object))
        f_ = os.path.join(CK, f"engine13_b{bi}.npz")
        if os.path.exists(f_):
            z = np.load(f_, allow_pickle=True); EN13[bi] = z["E"].item()
        else:
            EN13[bi] = engine(bi, poolF, list(AGRID), fpm=1.3, tag=13)
            del EN13[bi]["H10"], EN13[bi]["Hev"]
            np.savez(f_, E=np.array(EN13[bi], dtype=object))
        P(f"    engine bin {bi} ({EDGES[bi]}-{EDGES[bi + 1]} kAU): {len(EN[bi]['idx'])} pairs, K {EN[bi]['K']}, mock cut_ok pass "
          f"{EN[bi]['frac_ok']:.3f} ({time.time() - t0:.0f} s)")
    # ------------------------------------------------------------ data fits
    fits = fit_set(EN, g_d, pass_d[5.0])
    fits10 = fit_set(EN, g_d, pass_d[10.0], key="H10")
    fits13 = fit_set(EN13, g_d, pass_d[5.0])
    fitsR = fit_set(EN, g_rot, pass_d[5.0])
    fev = fit_set({b: dict(idx=EN[b]["idx"], H5=EN[b]["Hev"]) for b in EN}, g_d, pass_d[5.0])
    fod = fit_set({b: dict(idx=EN[b]["idx"], H5=EN[b]["H5"] - EN[b]["Hev"]) for b in EN}, g_d, pass_d[5.0])
    pools = {nm: {lab: pool_fit(ff, bins) for lab, bins in (("close", CLOSE), ("wide", WIDE), ("far", FAR))}
             for nm, ff in (("main", fits), ("snr10", fits10), ("err1.3", fits13), ("rot90", fitsR), ("even", fev), ("odd", fod))}
    sub_fits = {}
    for sn in ("clean", "top", "th4"):
        ff = fit_set(EN, g_d, pass_d[5.0], mask=subsets[sn])
        sub_fits[sn] = dict(bins=ff, close=pool_fit(ff, CLOSE), wide=pool_fit(ff, WIDE))
    # ------------------------------------------------------------ K7: reweighting vs direct pools at alpha = 1, 2
    k7 = {}
    for aval, iav in ((1.0, ia1), (2.0, ia2)):
        pA = pool1 if aval == 1.0 else make_pool(2.0)
        pv = []
        for bi in range(NB):
            f_ = os.path.join(CK, f"direct_a{aval}_b{bi}.npz")
            if os.path.exists(f_):
                z = np.load(f_, allow_pickle=True); Ed = z["E"].item()
            else:
                Ed = engine(bi, pA, [None], tag=int(100 + 10 * aval), var_idx=(0,))
                np.savez(f_, E=np.array(Ed, dtype=object))
            out_ = []
            for Ex, ia in ((EN[bi], iav), (Ed, 0)):
                Hs = Ex["H5"][ia]
                S1, S2, S2g = Ex["V"][ia]
                val = S1 > 0
                h = Hs[val] / S1[val][:, None]
                var_i = (S2g[val] * (1 - 2 * h) + h ** 2 * S2[val][:, None]) / S1[val][:, None] ** 2
                out_.append((h.mean(0), var_i.sum(0) / val.sum() ** 2))
            c2 = float(np.sum((out_[0][0] - out_[1][0]) ** 2 / (out_[0][1] + out_[1][1])))
            pv.append(float(CHI2.sf(c2, NG - 1)))
        k7[str(aval)] = pv
        if aval == 2.0:
            del pA
    k7ok = all(p > 1e-3 for v in k7.values() for p in v)
    RES["checks"]["K7"] = dict(p=k7, pass_=k7ok)
    P(f"  K7 reweighted = direct (alpha 1, 2), min Pearson p per bin: {min(k7['1.0']):.3g} / {min(k7['2.0']):.3g}: {'PASS' if k7ok else 'FAIL'}")
    # ------------------------------------------------------------ Newton r_b(alpha) grid (R = 64 conditioned skies) and twins
    for f in ("canonical", "alt"):
        CM.a5()["solver_m1"](f)
    rbg_f = os.path.join(CK, "rb_grid.json")
    rbg = json.load(open(rbg_f)) if os.path.exists(rbg_f) else {}
    tw = {}
    tw_f = os.path.join(CK, "twins.npz")
    if os.path.exists(tw_f):
        tw = np.load(tw_f, allow_pickle=True)["T"].item()
    need_pools = sorted(set(RB_ALPHAS) | {0.3, 1.7})
    for aval in need_pools:
        key = f"{aval:+.2f}"
        need_rb = aval in RB_ALPHAS and key not in rbg
        twins_here = []
        if aval == 1.0:
            twins_here = [("TA1.0", "H0", SEED_TW + 1), ("TB_T_canonical", "T_canonical", SEED_TW + 1), ("TB_T_alt", "T_alt", SEED_TW + 1),
                          ("TB_H2_canonical", "H2_canonical", SEED_TW + 1), ("TB_H2_alt", "H2_alt", SEED_TW + 1),
                          ("TC_COMP", "COMP", SEED_TW + 1), ("TC_TW2", "TW2", SEED_TW + 1)]
        elif aval == 0.3:
            twins_here = [("TA0.3", "H0", SEED_TW + 2)]
        elif aval == 1.7:
            twins_here = [("TA1.7", "H0", SEED_TW + 3)]
        elif aval == 2.5:
            twins_here = [("TE2.5", "H0", SEED_TW + 4)]
        twins_here = [x for x in twins_here if x[0] not in tw]
        if not need_rb and not twins_here:
            continue
        pool = pool1 if aval == 1.0 else make_pool(aval)
        if need_rb:
            SX.GL["pool_thermal"] = pool
            acc = {sn: [] for sn in SUBS}
            wid, rbc = [], []
            for k in range(R):
                rng = np.random.default_rng(SEED_RB + k)
                base = dict(oi_thermal=SX.draw_orbits_x(pool, c["sep_kAU"], rng), z1=rng.standard_normal((n, 3)),
                            z2=rng.standard_normal((n, 3)), zv=rng.standard_normal((n, 3)), cu=rng.random(n), cx=rng.standard_normal((n, 2)))
                sk, vt, _ = SX.conditioned_sky("H0", base, np.random.default_rng([SEED_RB + k, 77]))
                rbk = SX.sky_rb(sk, vt)
                for sn in SUBS:
                    acc[sn].append(rbk[sn])
                m = (sk >= 0.3) & (sk < 2.0) & (vt < wbp.VTCAP)
                q25, q50, q75 = np.percentile(vt[m], [25, 50, 75])
                wid.append(q75 / q25)
            rbg[key] = {sn: dict(mean=np.nanmean(acc[sn], 0).tolist(), sd=np.nanstd(acc[sn], 0, ddof=1).tolist()) for sn in SUBS}
            rbg[key]["width"] = [float(np.mean(wid)), float(np.std(wid, ddof=1))]
            json.dump(rbg, open(rbg_f, "w"))
        for name, h, seed in twins_here:
            o = cond_sky_full(h, pool, seed)
            g_, p5, p10 = tw_data(o)
            gr, _, _ = tw_data(o, rotate=True)
            tw[name] = dict(g=g_, p5=p5, g_rot=gr, unres=o["unresolved"])
            np.savez(tw_f, T=np.array(tw, dtype=object))
        P(f"    pool alpha {aval:+.2f}: r_b grid {'done' if need_rb else 'cached'}, twins {[x[0] for x in twins_here]} ({time.time() - t0:.0f} s)")
        if aval != 1.0:
            del pool
    # ------------------------------------------------------------ K2: Newton at alpha = 1 vs DR4SX1
    sxp = sxr["predictions"]["all"]["H0"]
    m1, s1 = np.array(rbg["+1.00"]["all"]["mean"]), np.array(rbg["+1.00"]["all"]["sd"])
    zK2 = (m1 - np.array(sxp["mean"])) / np.sqrt(s1 ** 2 / R + np.array(sxp["sd"]) ** 2 / sxp["R"])
    k2 = bool(np.all(np.abs(zK2) < 3))
    RES["checks"]["K2"] = dict(z=zK2.tolist(), pass_=k2)
    P(f"  K2 Newton at alpha = 1 vs DR4SX1's 64 skies, max |z| {np.max(np.abs(zK2)):.2f}: {'PASS' if k2 else 'FAIL'}")
    # ------------------------------------------------------------ Newton(alpha) interpolation and excess
    ag = np.array(RB_ALPHAS)

    def newton(sn, a):
        Mg = np.array([rbg[f"{x:+.2f}"][sn]["mean"] for x in RB_ALPHAS]); Sg = np.array([rbg[f"{x:+.2f}"][sn]["sd"] for x in RB_ALPHAS])
        a = float(np.clip(a, ag[0], ag[-1]))
        return np.array([np.interp(a, ag, Mg[:, j]) for j in range(NB)]), np.array([np.interp(a, ag, Sg[:, j]) for j in range(NB)])

    def wavg(d, s, bins):
        d, s = np.asarray(d)[bins], np.asarray(s)[bins]
        ok = np.isfinite(d) & np.isfinite(s) & (s > 0)
        w = 1 / s[ok] ** 2
        return float(np.sum(d[ok] * w) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))

    def excess_pool(sn, a, sa, bins):
        def E(aa):
            mN, sN = newton(sn, aa)
            Dl = meas[sn]["rb"] - mN
            sg = np.sqrt(meas[sn]["sig"] ** 2 + sN ** 2 / R)
            return wavg(Dl, sg, bins)
        e0, s0 = E(a)
        ep, _ = E(a + sa); em, _ = E(a - sa)
        sal = 0.5 * abs(ep - em)
        return dict(E=e0, stat=s0, alpha_err=sal, sigma=math.hypot(s0, sal), E_at_alpha1=E(1.0)[0])

    def excess_perbin(sn, bf, bins):
        Dl, sg = np.full(NB, np.nan), np.full(NB, np.nan)
        for b in bins:
            a, sa = bf[b]["alpha"], bf[b]["sigma"]
            mN, sN = newton(sn, a)
            mp, _ = newton(sn, a + sa); mm, _ = newton(sn, a - sa)
            Dl[b] = meas[sn]["rb"][b] - mN[b]
            sg[b] = math.sqrt(meas[sn]["sig"][b] ** 2 + sN[b] ** 2 / R + (0.5 * (mp[b] - mm[b])) ** 2)
        return Dl, sg

    PM = pools["main"]
    exc = {lab: excess_pool("all", PM[lab]["alpha"], PM[lab]["sigma"], bins) for lab, bins in (("close", CLOSE), ("wide", WIDE), ("far", FAR))}
    rise = exc["wide"]["E"] - exc["close"]["E"]; srise = math.hypot(exc["wide"]["sigma"], exc["close"]["sigma"])
    Dpb, spb = excess_perbin("all", fits, range(NB))
    pbc, pbw = wavg(Dpb, spb, CLOSE), wavg(Dpb, spb, WIDE)
    # ------------------------------------------------------------ twins evaluation
    def tfit(name, rotate=False, mutate=None):
        T = tw[name]
        g_ = T["g_rot"] if rotate else T["g"]
        p5 = T["p5"]
        if mutate is not None:
            g_, p5 = g_.copy(), p5.copy()
            src = tw[mutate[0]]
            idx = EN[mutate[1]]["idx"]
            g_[idx], p5[idx] = src["g"][idx], src["p5"][idx]
        ff = fit_set(EN, g_, p5, bins=range(12))
        return dict(bins=ff, close=pool_fit(ff, CLOSE), wide=pool_fit(ff, WIDE))
    TWR = {nm: tfit(nm) for nm in tw}
    ta_ok = {}
    for nm, ap in (("TA0.3", 0.3), ("TA1.0", 1.0), ("TA1.7", 1.7)):
        T = TWR[nm]
        nb_ok = sum(abs(T["bins"][b]["alpha"] - ap) < 2 * T["bins"][b]["sigma"] for b in range(12))
        pl_ok = all(abs(T[pl]["alpha"] - ap) < 2 * T[pl]["sigma"] for pl in ("close", "wide"))
        ta_ok[nm] = dict(bins_ok=int(nb_ok), pools_ok=bool(pl_ok), pass_=bool(nb_ok >= 10 and pl_ok))
    tb_ok = {}
    for nm in ("TB_T_canonical", "TB_T_alt", "TB_H2_canonical", "TB_H2_alt"):
        dd = {pl: TWR[nm][pl]["alpha"] - TWR["TA1.0"][pl]["alpha"] for pl in ("close", "wide")}
        tb_ok[nm] = dict(shift=dd, pass_=bool(all(abs(dd[pl]) < TWR["TA1.0"][pl]["sigma"] for pl in dd)))
    tc = {nm: {pl: TWR[nm][pl]["alpha"] - TWR["TA1.0"][pl]["alpha"] for pl in ("close", "wide")} for nm in ("TC_COMP", "TC_TW2")}
    tc_bins = {nm: [TWR[nm]["bins"][b]["alpha"] - TWR["TA1.0"]["bins"][b]["alpha"] for b in range(12)] for nm in ("TC_COMP", "TC_TW2")}
    TD = tfit("TA0.3", rotate=True)
    td_ok = bool(all(abs(TD[pl]["alpha"] - 0.3) >= 3 * TD[pl]["sigma"] for pl in ("close", "wide")))
    TE = tfit("TA1.0", mutate=("TE2.5", 2))

    def outlier(ff, b, pool_bins):
        rest = [x for x in pool_bins if x != b]
        w = np.array([1 / ff[x]["sigma"] ** 2 for x in rest]); a = np.array([ff[x]["alpha"] for x in rest])
        m, sm = float(np.sum(w * a) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))
        return (ff[b]["alpha"] - m) / math.hypot(ff[b]["sigma"], sm)
    zte = {b: outlier(TE["bins"], b, CLOSE if b in CLOSE else WIDE) for b in range(12)}
    te_ok = bool(abs(zte[2]) >= 3 and all(abs(zte[b]) < 3 for b in range(12) if b != 2))
    sp = json.load(open(os.path.join(HERE, "ec1_second_path.json")))
    sp_cmp = {}
    for b, key in ((1, "0.5-0.75"), (7, "5.0-7.0")):
        sp_cmp[key] = dict(alpha1=fits[b]["alpha"], sigma1=fits[b]["sigma"], alpha2=sp[key]["alpha"], sigma2=sp[key]["sigma"],
                           pass_=bool(abs(sp[key]["alpha"] - fits[b]["alpha"]) < 1.5 * fits[b]["sigma"]))
    sp_ok = all(v["pass_"] for v in sp_cmp.values())
    gate = dict(frame=F1 and F2, K2=k2, K3=k3, K7=k7ok, TA=all(v["pass_"] for v in ta_ok.values()), TB=all(v["pass_"] for v in tb_ok.values()),
                TD=td_ok, TE=te_ok, second_path=sp_ok)
    allok = all(gate.values())
    # ------------------------------------------------------------ DEPARTURES D1 (information only, after the result): extra TA seeds
    nxs = int(os.environ.get("EC1_TA_SEEDS", "0"))
    if nxs:
        xs = {}
        for ap in (0.3, 1.0):
            pl_ = pool1 if ap == 1.0 else make_pool(ap)
            rows_ = []
            for k in range(nxs):
                o = cond_sky_full("H0", pl_, SEED_TW + 1000 + 100 * int(10 * ap) + k)
                g_, p5, _ = tw_data(o)
                ff = fit_set(EN, g_, p5, bins=range(12))
                cl, wd_ = pool_fit(ff, CLOSE), pool_fit(ff, WIDE)
                rows_.append((cl["alpha"], cl["sigma"], wd_["alpha"], wd_["sigma"],
                              sum(abs(ff[b]["alpha"] - ap) < 2 * ff[b]["sigma"] for b in range(12))))
            A_ = np.array(rows_, float)
            xs[str(ap)] = dict(rows=A_.tolist(), close_mean=float(A_[:, 0].mean()), close_sd=float(A_[:, 0].std(ddof=1)),
                               wide_mean=float(A_[:, 2].mean()), wide_sd=float(A_[:, 2].std(ddof=1)),
                               close_pull=((A_[:, 0] - ap) / A_[:, 1]).tolist(), wide_pull=((A_[:, 2] - ap) / A_[:, 3]).tolist())
            P(f"  D1 extra TA seeds alpha {ap}: close mean {xs[str(ap)]['close_mean']:+.3f} (sd {xs[str(ap)]['close_sd']:.3f}, quoted "
              f"{A_[:, 1].mean():.3f}), wide mean {xs[str(ap)]['wide_mean']:+.3f} (sd {xs[str(ap)]['wide_sd']:.3f}, quoted {A_[:, 3].mean():.3f}); "
              f"bins within 2 sigma per sky {A_[:, 4].astype(int).tolist()}")
        RES["D1_extra_TA_seeds"] = xs
    # ------------------------------------------------------------ words
    zc =exc["close"]["E"] / exc["close"]["sigma"]
    w_close = ("OFFSET EXPLAINED BY THE MEASURED ECCENTRICITY LAW" if abs(zc) < 2 else "OFFSET REMAINS" if zc >= 3 else
               f"UNDECIDED ({'negative' if zc < 0 else 'positive'} side)")
    zr = rise / srise
    w_rise = "RISE PRESENT" if zr >= 3 else "NO RISE" if abs(zr) < 2 else f"UNDECIDED ({'negative' if zr < 0 else 'positive'} side)"
    fin = lambda w: w if allok else f"NO WORD (twin or gate failed: {[k for k, v in gate.items() if not v]}); the rule alone gives {w}"
    RES.update(fits={str(b): {k: v for k, v in f.items() if k != "lnL"} for b, f in fits.items()},
               pools={nm: v for nm, v in pools.items()}, excess=exc, rise=dict(value=rise, sigma=srise, z=zr),
               perbin_excess=dict(D=Dpb.tolist(), sigma=spb.tolist(), close=pbc, wide=pbw),
               words=dict(close=fin(w_close), rise=fin(w_rise), close_z=zc, gate=gate),
               twins=dict(TA={nm: dict(ok=ta_ok[nm], bins=[(TWR[nm]["bins"][b]["alpha"], TWR[nm]["bins"][b]["sigma"]) for b in range(12)],
                                       close=TWR[nm]["close"], wide=TWR[nm]["wide"]) for nm in ta_ok},
                          TB=tb_ok, TC=dict(pools=tc, bins=tc_bins), TD=dict(close=TD["close"], wide=TD["wide"], pass_=td_ok),
                          TE=dict(z=zte, pass_=te_ok), unresolved={nm: int(tw[nm]["unres"]) for nm in tw}),
               second_path=sp_cmp,
               sub_fits={sn: dict(close=v["close"], wide=v["wide"]) for sn, v in sub_fits.items()},
               fits_snr10={str(b): {k: v for k, v in f.items() if k != "lnL"} for b, f in fits10.items()},
               fits_err13={str(b): {k: v for k, v in f.items() if k != "lnL"} for b, f in fits13.items()},
               rb_grid=rbg)
    # sub-sample excess at the sub-sample's own alpha
    sub_exc = {}
    for sn in ("clean", "top", "th4"):
        sub_exc[sn] = {pl: excess_pool(sn, sub_fits[sn][pl]["alpha"], sub_fits[sn][pl]["sigma"], bins) for pl, bins in (("close", CLOSE), ("wide", WIDE))}
    RES["sub_excess"] = sub_exc
    # consistency row: median and width at the measured close alpha
    wg = np.array([rbg[f"{x:+.2f}"]["width"][0] for x in RB_ALPHAS]); wsd = np.array([rbg[f"{x:+.2f}"]["width"][1] for x in RB_ALPHAS])
    ac = PM["close"]["alpha"]
    wmod = float(np.interp(ac, ag, wg)); wmod_sd = float(np.interp(ac, ag, wsd))
    md = (c["sep_kAU"] >= 0.3) & (c["sep_kAU"] < 2.0) & (vt_d < wbp.VTCAP)
    qd = lambda v: np.percentile(v, 75) / np.percentile(v, 25)
    rng6 = np.random.default_rng(6)
    vv = vt_d[md]
    wd = float(qd(vv)); wd_s = float(np.std([qd(vv[rng6.integers(0, len(vv), len(vv))]) for _ in range(200)], ddof=1))
    wslope = (np.interp(ac + PM["close"]["sigma"], ag, wg) - np.interp(ac - PM["close"]["sigma"], ag, wg)) / 2
    w_sig = math.sqrt(wd_s ** 2 + wmod_sd ** 2 / R + wslope ** 2)
    a_med0 = None
    Ec = np.array([excess_pool("all", a, 0.0, CLOSE)["E"] for a in ag])
    if np.any(Ec <= 0) and np.any(Ec >= 0):
        o_ = np.argsort(Ec); a_med0 = float(np.interp(0.0, Ec[o_], ag[o_]))
    ow = np.argsort(wg)
    a_wid = float(np.interp(wd, wg[ow], ag[ow])) if (wg.min() - wd) * (wg.max() - wd) < 0 else None
    RES["consistency"] = dict(alpha_close=ac, width_data=(wd, wd_s), width_model=(wmod, wmod_sd), width_z=(wd - wmod) / w_sig,
                              median_excess=(exc["close"]["E"], exc["close"]["sigma"]), alpha_for_zero_median_excess=a_med0,
                              alpha_for_width=a_wid, width_grid=wg.tolist())
    RES["wall_s"] = time.time() - t0
    # ------------------------------------------------------------ print
    P("")
    P(f"CLOSE-POOL WORD: {RES['words']['close']}")
    P(f"RISE WORD:       {RES['words']['rise']}")
    P(f"  gate/twins: {gate}")
    P("")
    P("Per bin: alpha from the folded angle (S/N >= 5), GOF, and the excess over Newton at the pool alpha / at the bin's own alpha")
    P("  bin kAU      | n used | alpha +- sig  [lo, hi]        | GOF chi2/16 p | S/N>=10 alpha | err x1.3 alpha | rot90 alpha | r_b meas | Newton(a_pool) | Newton(1) | Delta per-bin alpha")
    for b in range(NB):
        f_ = fits[b]
        pl = "close" if b in CLOSE else "wide" if b in WIDE else "far"
        mN, _ = newton("all", PM[pl]["alpha"])
        P(f"  {EDGES[b]:6.2f}-{EDGES[b + 1]:6.2f} | {f_['n']:6d} | {f_['alpha']:+.3f} +- {f_['sigma']:.3f} [{f_['lo']:+.2f}, {f_['hi']:+.2f}]{'E' if f_['edge'] else ' '} | "
          f"{f_['chi2']:5.1f} {f_['p_gof']:.3f} | {fits10[b]['alpha']:+.3f} +- {fits10[b]['sigma']:.3f} | {fits13[b]['alpha']:+.3f} | "
          f"{fitsR[b]['alpha']:+.3f} | {meas['all']['rb'][b]:+.4f} +- {meas['all']['sig'][b]:.4f} | {mN[b]:+.4f} | {newton('all', 1.0)[0][b]:+.4f} | "
          f"{Dpb[b]:+.4f} +- {spb[b]:.4f}")
    for nm in ("main", "snr10", "err1.3", "rot90", "even", "odd"):
        P(f"  pooled alpha [{nm:6s}]: close {pools[nm]['close']['alpha']:+.3f} +- {pools[nm]['close']['sigma']:.3f}; wide {pools[nm]['wide']['alpha']:+.3f} +- "
          f"{pools[nm]['wide']['sigma']:.3f}; far (info) {pools[nm]['far']['alpha']:+.3f} +- {pools[nm]['far']['sigma']:.3f}")
    P("")
    for lab in ("close", "wide", "far"):
        x = exc[lab]
        P(f"  excess {lab:5s} at alpha_pool: {x['E']:+.4f} +- {x['sigma']:.4f} (stat {x['stat']:.4f}, alpha {x['alpha_err']:.4f}); at alpha = 1: {x['E_at_alpha1']:+.4f}")
    P(f"  rise (wide - close): {rise:+.4f} +- {srise:.4f} ({zr:+.2f} sigma); close z {zc:+.2f}")
    P(f"  per-bin-alpha version: close {pbc[0]:+.4f} +- {pbc[1]:.4f}; wide {pbw[0]:+.4f} +- {pbw[1]:.4f}; rise {pbw[0] - pbc[0]:+.4f} +- {math.hypot(pbw[1], pbc[1]):.4f}")
    P("")
    P("Twins:")
    for nm in ("TA0.3", "TA1.0", "TA1.7"):
        T = TWR[nm]
        P(f"  {nm}: bins within 2 sigma {ta_ok[nm]['bins_ok']}/12; close {T['close']['alpha']:+.3f} +- {T['close']['sigma']:.3f}; wide "
          f"{T['wide']['alpha']:+.3f} +- {T['wide']['sigma']:.3f}; pass {ta_ok[nm]['pass_']}")
        P("      per bin: " + " ".join(f"{T['bins'][b]['alpha']:+.2f}" for b in range(12)))
    for nm, v in tb_ok.items():
        P(f"  {nm}: alpha shift close {v['shift']['close']:+.4f}, wide {v['shift']['wide']:+.4f} (1-sigma {TWR['TA1.0']['close']['sigma']:.3f} / "
          f"{TWR['TA1.0']['wide']['sigma']:.3f}); pass {v['pass_']}")
    for nm in tc:
        P(f"  {nm} (degeneracy): alpha shift close {tc[nm]['close']:+.3f}, wide {tc[nm]['wide']:+.3f}; per bin " +
          " ".join(f"{x:+.2f}" for x in tc_bins[nm]))
    P(f"  TD rotation of the alpha = 0.3 sky: close {TD['close']['alpha']:+.3f} +- {TD['close']['sigma']:.3f}, wide {TD['wide']['alpha']:+.3f} +- "
      f"{TD['wide']['sigma']:.3f}; pass {td_ok}")
    P(f"  TE mutated bin 0.75-1 (alpha 2.5 into an alpha 1 sky): z of that bin {zte[2]:+.2f}; max |z| elsewhere "
      f"{max(abs(zte[b]) for b in range(12) if b != 2):.2f}; pass {te_ok}")
    for k_, v in sp_cmp.items():
        P(f"  second path {k_} kAU: alpha2 {v['alpha2']:+.3f} +- {v['sigma2']:.3f} vs {v['alpha1']:+.3f} +- {v['sigma1']:.3f}; pass {v['pass_']}")
    P("")
    P("Information:")
    for sn in ("clean", "top", "th4"):
        x, e_ = sub_fits[sn], sub_exc[sn]
        P(f"  {sn:5s}: alpha close {x['close']['alpha']:+.3f} +- {x['close']['sigma']:.3f}, wide {x['wide']['alpha']:+.3f} +- {x['wide']['sigma']:.3f}; "
          f"excess close {e_['close']['E']:+.4f} +- {e_['close']['sigma']:.4f}, wide {e_['wide']['E']:+.4f} +- {e_['wide']['sigma']:.4f}")
    cr = RES["consistency"]
    P(f"  consistency (close pool, alpha {ac:+.3f}): width q75/q25 data {wd:.3f} +- {wd_s:.3f}, mock {wmod:.3f} ({cr['width_z']:+.2f} sigma); "
      f"median excess {exc['close']['E']:+.4f} +- {exc['close']['sigma']:.4f}; alpha giving zero median excess {a_med0}; alpha matching the width {a_wid}")
    P("  width q75/q25 of the conditioned Newton mocks per alpha grid: " + " ".join(f"{a:+.2f}:{w:.3f}" for a, w in zip(RB_ALPHAS, wg)))
    P(f"checks: K1 {k1}, F1 {F1}, F2 {F2}, K2 {k2}, K3 {k3}, K7 {k7ok}; wall {time.time() - t0:.0f} s. " + HDR)

    def js(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        return float(o)
    json.dump(RES, open(os.path.join(HERE, "ec1_results.json"), "w"), indent=1, default=js)
    open(os.path.join(HERE, "ec1_results.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
