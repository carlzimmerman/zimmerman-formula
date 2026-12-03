#!/usr/bin/env python3
"""DR4SX1 measurement, mocks, checks, twins and words (criteria FROZEN_CRITERIA.md, committed alone first as 62eb8cddd6).

POST HOC, information only, no weight for any registered label.  Sample U from sx1_build.py (every pair d < 250 pc, asserted).
  (1) measured r_b per bin, DP8's sepbins_data (imported, never edited) against DP8's model population extended to 0.3-100 kAU
      (sx1_model.extended_model);
  (2) per-pair mock skies, R = 64, seeds 20261205000 + k, conditioned on the applied cuts that act on noise or velocity
      (3, 4, 5, 6 at 0.3-100 kAU, 9, and stage C's two pair-search conditions): H0 (Newton + noise + perspective), T_f (declared
      shape at T_f), H2_f (bare law, ARA5's B_M1 via DR4CS1's cs1_mocks.a5), COMP (DR4HC1's best H8: 0.10 km/s per axis added on a
      random half); information H0_f1.3, H0_flat, H0_noP;
  (3) checks K1-K6, twins TW1-TW3 (+TW2b), the close word and the far word per footing, information rows.
Machinery imported unchanged: DR4NZ1 (orbit_pool, draw_orbits, chol, mock_observables for identity), DR4CS1 (boost_of, r3d_of, a5,
systemic_draw; its harness's hash checks of the pipeline and DP8), DP8, the frozen pipeline, the frozen builder.
kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
  nice -n 15 python3 -B sx1_run.py [--R 64]
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, json, math, os, time, warnings
import numpy as np
warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4CS1_shell_250_500pc"))
import cs1_mocks as CM  # noqa: E402  (read-only; its harness installs the socket guard and hash-checks the pipeline and DP8)
sys.path.pop(0)
sys.path.insert(0, HERE)
import sx1_model as SM  # noqa: E402
sys.path.pop(0)
H, nz, wbp = CM.H, CM.nz, CM.wbp
dp8 = H.dp8
sys.path.insert(0, os.path.join(ROOT, "prep_2026/gaia_dr4_prep/catalog_builder"))
import build_catalog as B  # noqa: E402  (read-only: delta_mu_and_sigma)
from scipy.stats import chi2 as CHI2  # noqa: E402

G, MSUN, KAU = wbp.G, wbp.MSUN, wbp.KAU
EXT = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract")
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1")
CATU = os.path.join(SCR, "sx1_sample_U.csv")
EDGES_W = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 100.0]
EDGES_I = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 70.0, 100.0]
CLOSE, MID, FAR = list(range(0, 5)), list(range(5, 12)), list(range(12, 15))
SEED0X, TWSEED, R_DEF = 20261205000, 20261205900, 64
AMIN, AMAX = 0.15, 200.0
SEL_ITERS = 25
COMP_SIG, COMP_FRAC, TW2_SIG, TW1_G = 0.10, 0.5, 0.30, 1.137
RUWE_EDGES = (1.0127, 1.0386)
RPC1 = dict(thermal=(0.070, 0.013), mix=(0.058, 0.019))   # velocity scale - 1 against the thermal model; RPC1 flat 0.955 is against the flat model
HYPS = ["H0", "H0_f1.3", "H0_flat", "H0_noP", "T_canonical", "T_alt", "H2_canonical", "H2_alt", "COMP"]
FOOTS = ("canonical", "alt")
HDR = "kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."


# ---------------------------------------------------------------- orbit pool and conditional sampler (DR4NZ1's maths)
def orbit_pool_x(n, rng, ecc="thermal"):
    """nz1_run.orbit_pool line for line, with the eccentricity law as a parameter (K3: thermal equals it bit for bit)."""
    e = np.sqrt(rng.uniform(0, 1, n)) if ecc == "thermal" else rng.uniform(0, 1, n)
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
    return dict(u=u, vx=vx, vy=vy, phi=phi, zl=zl, W=W)


def draw_orbits_x(pool, s_kAU, rng, amin=AMIN, amax=AMAX):
    """nz1_run.draw_orbits with the semi-major-axis range as a parameter (K2: [1, 60] kAU equals it bit for bit)."""
    u, W = pool["u"], pool["W"]
    i0 = np.searchsorted(u, s_kAU / amax, "left")
    i1 = np.searchsorted(u, s_kAU / amin, "right")
    x = W[i0] + rng.random(len(s_kAU)) * (W[i1] - W[i0])
    j = np.searchsorted(W, x, "right") - 1
    return np.clip(j, i0, i1 - 1)


# ---------------------------------------------------------------- one mock sky (DR4NZ1 mock_observables maths + HC1's added velocity)
def mock_x(c, star, L1, L2, oi, pool, z1, z2, fpm=1.0, boost=None, add=None, persp=None):
    s, d = c["sep_kAU"], c["d_pc"]
    Mt_true = c["M1_msun"] * 1 + c["M2_msun"] * 1
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    bst = 1.0 if boost is None else boost
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale * bst
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale * bst
    if add is not None:
        vE = vE + add[0]; vN = vN + add[1]
    dmuE, dmuN = -vE / (4.74047 * d / 1000), -vN / (4.74047 * d / 1000)
    D = np.array([1.0, fpm, fpm])
    n1 = np.einsum("nij,nj->ni", L1, z1) * D
    n2 = np.einsum("nij,nj->ni", L2, z2) * D
    p = 1000.0 / d
    p1, p2 = p + n1[:, 0], p + n2[:, 0]
    if persp is not None:
        zpc = pool["zl"][oi] * (s / pool["u"][oi]) * 1e3 / 206264.806
        d1t, d2t = d - zpc / 2, d + zpc / 2
        p1, p2 = 1000.0 / d1t + n1[:, 0], 1000.0 / d2t + n2[:, 0]
        mE, mN, rv = persp
        thr = (s * 1e3 / 206264.806) / d
        dmuE = dmuE + mE * (d / d1t - d / d2t) + rv * thr * np.sin(th_pa) / (4.74047 * d / 1000)
        dmuN = dmuN + mN * (d / d1t - d / d2t) + rv * thr * np.cos(th_pa) / (4.74047 * d / 1000)
    dE = dmuE + n1[:, 1] - n2[:, 1]
    dN = dmuN + n1[:, 2] - n2[:, 2]
    dist = 0.5 * (1000 / p1 + 1000 / p2)
    th = s * 1e3 / d
    sep_au = 1000 / p1 * th
    M1 = wbp.mass_of_MG(star["phot_g_mean_mag1"] - 5 * np.log10(dist / 10))
    M2 = wbp.mass_of_MG(star["phot_g_mean_mag2"] - 5 * np.log10(dist / 10))
    vperp = 4.74047 * np.hypot(dE, dN) * dist / 1000
    sk = sep_au / 1e3
    Mt = M1 + M2
    vt = vperp * 1e3 / np.sqrt(G * Mt * MSUN / (sk * KAU))
    gN = G * Mt * MSUN / (sk * KAU) ** 2
    return dict(sk=sk, vt=vt, gN=gN, p1=p1, p2=p2, dE=dE, dN=dN, dist=dist, sep_au=sep_au, Mt=Mt, th=th)


def cut_ok(o, star):
    """the applied cuts that act on noise or velocity, in the builder's formulas: 3, 4, 5, 6 (0.3-100 kAU), 9, and stage C's
    parallax consistency (6 sigma below 4 arcsec, 3 above) and dmu < dmu_orb(5 Msun) + 2 sigma_dmu (brighter star = star 1)."""
    p1, p2 = o["p1"], o["p2"]
    e1, e2 = star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
        ok = (p1 > 0) & (p2 > 0) & (o["dist"] < 250.0) & (p1 / e1 >= 40) & (p2 / e2 >= 40)
        ok &= np.abs(1000 / p1 - 1000 / p2) < np.minimum(4 * sd, 8)
        ok &= (o["sep_au"] > 300) & (o["sep_au"] < 100000) & (o["Mt"] > 0.464) & (o["Mt"] < 4.31)
        th = o["th"]
        ok &= np.abs(p1 - p2) / np.hypot(e1, e2) < np.where(th < 4, 6.0, 3.0)
        dmu, sdmu = B.delta_mu_and_sigma(o["dE"], o["dN"], 0.0, 0.0, star["pmra_error1"], star["pmdec_error1"],
                                         star["pmra_error2"], star["pmdec_error2"])
        ok &= dmu < 0.44428 * p1 ** 1.5 * th ** -0.5 + 2 * sdmu
    return ok


# ---------------------------------------------------------------- hypotheses
def spec(h):
    if h.startswith("TW"):
        return dict(pool="thermal", fpm=1.0, persp=True)
    return dict(pool="flat" if h == "H0_flat" else "thermal", fpm=1.3 if h == "H0_f1.3" else 1.0, persp=(h != "H0_noP"))


def boost_add(h, c, pool, oi, cu, cx):
    """velocity factor (or None) and added relative velocity (or None) of a hypothesis for the given pairs."""
    if h.startswith("T_") or h.startswith("H2_"):
        return CM.boost_of(h, c, pool, oi), None
    if h == "TW1":
        a0 = H.FOOT["canonical"]
        r3 = CM.r3d_of(c, pool, oi)
        Mt = (c["M1_msun"] + c["M2_msun"]) * MSUN
        return wbp.gamma_of_y(G * Mt / r3 ** 2 / a0, TW1_G, wbp.y_extN(a0)), None
    if h in ("COMP", "TW2b"):
        m = (cu < COMP_FRAC).astype(float)
        return None, (COMP_SIG * m * cx[:, 0], COMP_SIG * m * cx[:, 1])
    if h == "TW2":
        return None, (TW2_SIG * cx[:, 0], TW2_SIG * cx[:, 1])
    return None, None


def sub(dct, idx, n):
    return {k: (v[idx] if isinstance(v, np.ndarray) and v.ndim >= 1 and len(v) == n else v) for k, v in dct.items()}


GL = {}


def conditioned_sky(h, base, srng):
    """rejection on cut_ok: orbit, noise, v_r draw and template draws of failing pairs are redrawn (<= SEL_ITERS rounds)."""
    c, star, L1, L2, n = GL["c"], GL["star"], GL["L1"], GL["L2"], GL["n"]
    sp = spec(h)
    pool = GL["pool_" + sp["pool"]]
    oi = base["oi_" + sp["pool"]].copy()
    z1, z2, zv, cu, cx = (base[k].copy() for k in ("z1", "z2", "zv", "cu", "cx"))
    has_rv, vr_meas = GL["has_rv"], GL["vr_meas"]

    def persp_of(idx, zv_):
        if not sp["persp"]:
            return None
        vr_mod = CM.systemic_draw(c["l_gal"][idx], c["b_gal"][idx], c["d_pc"][idx], zv_)[2]
        return (star["pmra1"][idx], star["pmdec1"][idx], np.where(has_rv[idx], vr_meas[idx], vr_mod))

    todo = np.arange(n)
    n_redrawn, it = 0, 0
    for it in range(SEL_ITERS):
        cs, ss = sub(c, todo, n), sub(star, todo, n)
        bo, ad = boost_add(h, cs, pool, oi[todo], cu[todo], cx[todo])
        o = mock_x(cs, ss, L1[todo], L2[todo], oi[todo], pool, z1[todo], z2[todo], fpm=sp["fpm"], boost=bo, add=ad,
                   persp=persp_of(todo, zv[todo]))
        ok = cut_ok(o, ss)
        todo = todo[~ok]
        if len(todo) == 0:
            break
        n_redrawn += len(todo)
        oi[todo] = draw_orbits_x(pool, c["sep_kAU"][todo], srng)
        z1[todo] = srng.standard_normal((len(todo), 3)); z2[todo] = srng.standard_normal((len(todo), 3))
        zv[todo] = srng.standard_normal((len(todo), 3)); cu[todo] = srng.random(len(todo)); cx[todo] = srng.standard_normal((len(todo), 2))
    allx = np.arange(n)
    bo, ad = boost_add(h, c, pool, oi, cu, cx)
    o = mock_x(c, star, L1, L2, oi, pool, z1, z2, fpm=sp["fpm"], boost=bo, add=ad, persp=persp_of(allx, zv))
    return o["sk"], o["vt"], dict(n_redrawn=int(n_redrawn), n_unresolved=int(len(todo)), iters=it + 1)


def base_draws(seed):
    n = GL["n"]
    rng = np.random.default_rng(seed)
    s = GL["c"]["sep_kAU"]
    return dict(oi_thermal=draw_orbits_x(GL["pool_thermal"], s, rng), oi_flat=draw_orbits_x(GL["pool_flat"], s, rng),
                z1=rng.standard_normal((n, 3)), z2=rng.standard_normal((n, 3)), zv=rng.standard_normal((n, 3)),
                cu=rng.random(n), cx=rng.standard_normal((n, 2)))


def rb_fast(sk, vt, mask, modmed, edges):
    """DP8's ratio (median(vt < 6 in the bin) / model median - 1) from precomputed model medians; NaN for an empty bin (K5)."""
    out = np.full(len(edges) - 1, np.nan)
    for j, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        m = mask & (sk >= lo) & (sk < hi) & (vt < wbp.VTCAP)
        if m.any():
            out[j] = np.median(vt[m]) / modmed[j] - 1
    return out


def sky_rb(sk, vt):
    """r_b per bin for every subset (word edges) and for 'all' on the information edges."""
    out = {sn: rb_fast(sk, vt, m, GL["modmed_W"], EDGES_W) for sn, m in GL["subsets"].items()}
    out["all_I"] = rb_fast(sk, vt, np.ones(len(sk), bool), GL["modmed_I"], EDGES_I)
    return out


# ---------------------------------------------------------------- measurement
def sepbins_subset(s, vt, edges):
    """DP8's sepbins_data on a sub-sample; if a bin would hold < 2 pairs, each bin is run on its own (NaN for < 2 pairs)."""
    skX, vtX = GL["skX"], GL["vtX"]
    cnt = [int(np.sum((s >= lo) & (s < hi) & (vt < wbp.VTCAP))) for lo, hi in zip(edges[:-1], edges[1:])]
    if min(cnt) >= 2:
        rows = dp8.sepbins_data(s, vt, skX, vtX, edges=edges)
        return np.array([r["ratio"] for r in rows]), np.array([r["sig_med"] for r in rows]), np.array(cnt)
    r, e = np.full(len(cnt), np.nan), np.full(len(cnt), np.nan)
    for j, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        if cnt[j] >= 2:
            m = (s >= lo) & (s < hi)
            x = dp8.sepbins_data(s[m], vt[m], skX, vtX, edges=[lo, hi])[0]
            r[j], e[j] = x["ratio"], x["sig_med"]
    return r, e, np.array(cnt)


def wpool(d, s, idx):
    d, s = np.asarray(d, float)[idx], np.asarray(s, float)[idx]
    ok = np.isfinite(d) & np.isfinite(s) & (s > 0)
    if not ok.any():
        return float("nan"), float("nan")
    w = 1 / s[ok] ** 2
    return float(np.sum(d[ok] * w) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))


def words(r_meas, s_meas, pred, foot_list=FOOTS):
    """the frozen words (criteria section 4) for one measured set of bins against the 64-sky predictions ('all' subset)."""
    mH0, sdH0 = pred["H0"]["mean"], pred["H0"]["sd"]
    D = r_meas - mH0
    sig = np.sqrt(s_meas ** 2 + sdH0 ** 2 / pred["H0"]["R"])
    dc, sc = wpool(D, sig, CLOSE); dm, sm = wpool(D, sig, MID); dfa, sfa = wpool(D, sig, FAR)
    sd_ = math.sqrt(sc ** 2 + sm ** 2)
    if dc >= 3 * sc:
        q = ""
        if abs(dm - dc) < 2 * sd_:
            q = " AT THE 2-30 kAU LEVEL"
        elif dm - dc >= 3 * sd_:
            q = " BELOW THE 2-30 kAU LEVEL"
        elif dc - dm >= 3 * sd_:
            q = " ABOVE THE 2-30 kAU LEVEL"
        cw = "EXCESS ALREADY PRESENT BELOW 2 kAU" + q
    elif abs(dc) < 2 * sc and dm - dc >= 3 * sd_:
        cw = "NO EXCESS BELOW 2 kAU"
    else:
        cw = "UNDECIDED"
    out = dict(Delta=D.tolist(), sigma=sig.tolist(), close=(dc, sc), mid=(dm, sm), farpool=(dfa, sfa), sigma_diff=sd_,
               close_z=dc / sc, mid_minus_close_z=(dm - dc) / sd_, close_word=cw, far={})
    w = 1 / sig ** 2

    def scaled(name):
        S_ = pred[name]["mean"] - mH0
        Sm = S_[MID]
        A = float(np.sum(w[MID] * D[MID] * Sm) / np.sum(w[MID] * Sm ** 2))
        sA = float(1 / math.sqrt(np.sum(w[MID] * Sm ** 2)))
        Sf = S_[FAR]
        c2 = float(np.sum((D[FAR] - A * Sf) ** 2 / (sig[FAR] ** 2 + sA ** 2 * Sf ** 2)))
        c2u = float(np.sum((D[FAR] - Sf) ** 2 / sig[FAR] ** 2))
        return dict(A=A, sA=sA, chi2=c2, p=float(CHI2.sf(c2, len(FAR))), chi2_unscaled=c2u, p_unscaled=float(CHI2.sf(c2u, len(FAR))),
                    pred_far_scaled=(A * Sf).tolist(), pred_far_unscaled=Sf.tolist())
    comp = scaled("COMP")
    c2zero = float(np.sum(D[FAR] ** 2 / sig[FAR] ** 2)); c2flat = float(np.sum((D[FAR] - dm) ** 2 / (sig[FAR] ** 2 + sm ** 2)))
    for f in foot_list:
        acc, bare = scaled(f"T_{f}"), scaled(f"H2_{f}")
        if acc["p"] >= 0.05 and comp["chi2"] - acc["chi2"] >= 9:
            fw = "GROWTH FOLLOWS THE ACCELERATION LAW"
        elif comp["p"] >= 0.05 and acc["chi2"] - comp["chi2"] >= 9:
            fw = "GROWTH FOLLOWS THE FIXED ADDED VELOCITY"
        elif acc["p"] < 0.003 and comp["p"] < 0.003:
            fw = "NEITHER TEMPLATE"
        else:
            fw = "UNDECIDED"
        out["far"][f] = dict(word=fw, ACC=acc, FIXV=comp, BARE=bare, chi2_zero=c2zero, p_zero=float(CHI2.sf(c2zero, len(FAR))),
                             chi2_flat_at_mid=c2flat, p_flat=float(CHI2.sf(c2flat, len(FAR))))
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--R", type=int, default=R_DEF); a = ap.parse_args()
    R = a.R
    t0 = time.time()
    lines, RES = [], {"criteria_commit": "62eb8cddd6", "R": R}
    P = lambda s_="": (print(s_, flush=True), lines.append(s_))
    P("DR4SX1: r_b outside 2-30 kAU (POST HOC, information only, no weight for any registered label). " + HDR)
    # ------------------------------------------------------------ sample U
    rows = list(csv.DictReader(open(CATU)))
    n = len(rows)
    fcol = lambda k: np.array([float(r[k]) for r in rows])
    c = {k: fcol(k) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance")}
    assert np.all(c["d_pc"] < 250.0), "a pair at d >= 250 pc in sample U"
    sid1 = np.array([int(r["source_id1"]) for r in rows]); sid2 = np.array([int(r["source_id2"]) for r in rows])
    th_cat, ruwe_max = fcol("theta_arcsec"), fcol("ruwe_max")
    in_reg, g5c, f12 = fcol("in_registered") > 0.5, fcol("g5_covered") > 0.5, fcol("cut12_flag") > 0.5
    gN_d, vt_d, _ = wbp.ingest_csv(CATU)
    s_d = c["sep_kAU"]
    P(f"  sample U: {n:,d} pairs, d < 250 pc asserted; sha256 {H.sha256(CATU)[:16]}")
    RES["sample_U"] = dict(n=n, sha256=H.sha256(CATU))
    # ------------------------------------------------------------ model population (extended) and model medians
    skX, vtX, _ = SM.extended_model("thermal")
    GL.update(skX=skX, vtX=vtX)
    GL["modmed_W"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(EDGES_W[:-1], EDGES_W[1:])])
    GL["modmed_I"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(EDGES_I[:-1], EDGES_I[1:])])
    # ------------------------------------------------------------ K6: registered pairs inside U reproduce sx1_model's K0 (extended column)
    k0 = json.load(open(os.path.join(HERE, "sx1_model.json")))["K0"]
    r6 = dp8.sepbins_data(s_d[in_reg], vt_d[in_reg], skX, vtX)
    k6 = all(abs(x["ratio"] - y["ext_pop"]) < 1e-12 for x, y in zip(r6, k0))
    P(f"  K6 registered pairs inside U, seven bins vs sx1_model K0 (extended population): {'PASS' if k6 else 'FAIL'} "
      f"(max diff {max(abs(x['ratio'] - y['ext_pop']) for x, y in zip(r6, k0)):.1e})")
    # ------------------------------------------------------------ measured r_b (DP8, boot 100 seed 5)
    subsets = {"all": np.ones(n, bool), "clean": ruwe_max <= RUWE_EDGES[0], "top": ruwe_max > RUWE_EDGES[1], "th4": th_cat >= 4.0,
               "c12cov": g5c, "c12": g5c & ~f12}
    GL["subsets"] = subsets
    meas = {}
    for sn, m in subsets.items():
        r, e, cnt = sepbins_subset(s_d[m], vt_d[m], EDGES_W)
        meas[sn] = dict(rb=r, sig=e, n=cnt)
    rI, eI, cI = sepbins_subset(s_d, vt_d, EDGES_I)
    meas["all_I"] = dict(rb=rI, sig=eI, n=cI)
    RES["measured"] = {k: {kk: vv.tolist() for kk, vv in v.items()} for k, v in meas.items()}
    # ------------------------------------------------------------ stars (error columns, systemic motion) for the mocks
    S = np.load(os.path.join(EXT, "stage_A.npz"))
    sid = S["source_id"]; o_ = np.argsort(sid)
    cz = np.load(os.path.join(EXT, "stage_G_corr_primary.npz")); cs_ = cz["source_id"]; co = np.argsort(cs_)
    star = {}
    for t, x in (("1", sid1), ("2", sid2)):
        k = o_[np.searchsorted(sid[o_], x)]
        assert np.all(sid[k] == x)
        for f in ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "pmra", "pmdec",
                  "radial_velocity"):
            star[f + t] = np.asarray(S[f][k], float)
        j = co[np.clip(np.searchsorted(cs_[co], x), 0, len(cs_) - 1)]
        have = cs_[j] == x
        star["r_pa" + t] = np.where(have, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(have, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
        RES[f"n_corr_missing{t}"] = int((~have).sum())
    del S
    r1, r2 = star["radial_velocity1"], star["radial_velocity2"]
    has_rv = np.isfinite(r1) | np.isfinite(r2)
    vr_meas = np.where(np.isfinite(r1) & np.isfinite(r2), 0.5 * (r1 + r2), np.where(np.isfinite(r1), r1, np.where(np.isfinite(r2), r2, 0.0)))
    P(f"  stars without a parallax-pm correlation row (set to 0): {RES['n_corr_missing1']} / {RES['n_corr_missing2']}; pairs with an RV: "
      f"{has_rv.sum():,d} of {n:,d} (the rest get v_r from DR4CS1's velocity model each sky)")
    GL.update(c=c, star=star, n=n, has_rv=has_rv, vr_meas=vr_meas, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"))
    # ------------------------------------------------------------ pools; K2, K3
    t1 = time.time()
    GL["pool_thermal"] = nz.orbit_pool(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
    GL["pool_flat"] = orbit_pool_x(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), ecc="flat")
    pa_ = nz.orbit_pool(200_000, np.random.default_rng(4711)); pb_ = orbit_pool_x(200_000, np.random.default_rng(4711), "thermal")
    k3 = all(np.array_equal(pa_[k], pb_[k]) for k in pa_)
    k2 = np.array_equal(nz.draw_orbits(GL["pool_thermal"], s_d, np.random.default_rng(99)),
                        draw_orbits_x(GL["pool_thermal"], s_d, np.random.default_rng(99), 1.0, 60.0))
    P(f"  pools built ({time.time() - t1:.0f} s). K2 extended sampler at [1, 60] kAU equals nz1_run.draw_orbits: {'PASS' if k2 else 'FAIL'}; "
      f"K3 pool function (thermal) equals nz1_run.orbit_pool: {'PASS' if k3 else 'FAIL'}")
    # ------------------------------------------------------------ K1: identity with DR4NZ1's mock_observables
    cR, stR = nz.load_inputs()
    nR = len(cR["sep_kAU"])
    L1R, L2R = nz.chol(stR, "1"), nz.chol(stR, "2")
    rng = np.random.default_rng(nz.SEED0 + 0)
    oiR = nz.draw_orbits(GL["pool_thermal"], cR["sep_kAU"], rng); z1R, z2R = rng.standard_normal((nR, 3)), rng.standard_normal((nR, 3))
    zmR = rng.standard_normal((2, nR))
    ra, rb_ = stR["radial_velocity1"], stR["radial_velocity2"]
    nz.GL["vr"] = np.where(np.isfinite(ra) & np.isfinite(rb_), 0.5 * (ra + rb_), np.where(np.isfinite(ra), ra, np.where(np.isfinite(rb_), rb_, 0.0)))
    a1 = nz.mock_observables(cR, stR, L1R, L2R, oiR, GL["pool_thermal"], z1R, z2R, zmR, nz.VARIANTS["f1.0"])
    b1 = mock_x(cR, stR, L1R, L2R, oiR, GL["pool_thermal"], z1R, z2R)
    a2 = nz.mock_observables(cR, stR, L1R, L2R, oiR, GL["pool_thermal"], z1R, z2R, zmR, nz.VARIANTS["PERSP"])
    b2 = mock_x(cR, stR, L1R, L2R, oiR, GL["pool_thermal"], z1R, z2R, persp=(stR["pmra1"], stR["pmdec1"], nz.GL["vr"]))
    k1a = all(np.array_equal(x, b1[k]) for x, k in zip(a1, ("sk", "vt", "gN")))
    k1b = all(np.array_equal(x, b2[k]) for x, k in zip(a2, ("sk", "vt", "gN")))
    P(f"  K1 mock function equals DR4NZ1's mock_observables bit for bit: f1.0 {k1a}, PERSP {k1b}")
    del cR, stR, L1R, L2R, a1, a2, b1, b2
    # ------------------------------------------------------------ K5: fast ratio equals sepbins_data's ratio
    rr5 = dp8.sepbins_data(s_d, vt_d, skX, vtX, edges=EDGES_W)
    k5 = np.array_equal(np.array([x["ratio"] for x in rr5]), rb_fast(s_d, vt_d, np.ones(n, bool), GL["modmed_W"], EDGES_W))
    P(f"  K5 fast r_b (precomputed model medians) equals sepbins_data's ratio exactly: {'PASS' if k5 else 'FAIL'}")
    RES["checks"] = dict(K0="PASS before freezing (sx1_model.out)", K1_f1=bool(k1a), K1_persp=bool(k1b), K2=bool(k2), K3=bool(k3),
                         K5=bool(k5), K6=bool(k6))
    if not (k1a and k1b and k2 and k3 and k5 and k6):
        json.dump(RES, open(os.path.join(HERE, "sx1_results.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, "sx1_results.out"), "w").write("\n".join(lines) + "\n")
        raise SystemExit("a check failed: stopping before any mock or word")
    # ------------------------------------------------------------ the 64 skies
    for f in FOOTS:
        CM.a5()["solver_m1"](f)
    t1 = time.time()
    raw = {h: [] for h in HYPS}
    sel = {h: [] for h in HYPS}
    for k in range(R):
        base = base_draws(SEED0X + k)
        for vi, h in enumerate(HYPS):
            sk, vt, info = conditioned_sky(h, base, np.random.default_rng([SEED0X + k, 77, vi]))
            raw[h].append(sky_rb(sk, vt)); sel[h].append(info)
        if (k + 1) % 8 == 0:
            P(f"    sky {k + 1}/{R} ({time.time() - t1:.0f} s)")
    pred = {}
    for sn in list(subsets) + ["all_I"]:
        pred[sn] = {}
        for h in HYPS:
            A_ = np.array([x[sn] for x in raw[h]])
            with np.errstate(invalid="ignore"):
                pred[sn][h] = dict(mean=np.nanmean(A_, 0), sd=np.nanstd(A_, 0, ddof=1), R=R)
    RES["selection"] = {h: dict(mean_redrawn=float(np.mean([x["n_redrawn"] for x in sel[h]])), max_unresolved=int(max(x["n_unresolved"] for x in sel[h])),
                                mean_iters=float(np.mean([x["iters"] for x in sel[h]]))) for h in HYPS}
    RES["predictions"] = {sn: {h: {kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv) for kk, vv in d_.items()} for h, d_ in v.items()}
                          for sn, v in pred.items()}
    P(f"  64-sky predictions done ({time.time() - t1:.0f} s); mean pairs redrawn per sky: " +
      ", ".join(f"{h} {RES['selection'][h]['mean_redrawn']:.0f}" for h in HYPS) +
      f"; max unresolved {max(RES['selection'][h]['max_unresolved'] for h in HYPS)}")
    # ------------------------------------------------------------ words on the data
    W_ = words(meas["all"]["rb"], meas["all"]["sig"], pred["all"])
    RES["words_data"] = W_
    # ------------------------------------------------------------ twins
    tw = {}
    for j, h in ((1, "TW1"), (2, "TW2"), (3, "TW3"), (4, "TW2b")):
        base = base_draws(TWSEED + j)
        hh = h
        if h == "TW3":
            rng3 = np.random.default_rng(TWSEED + 30)
            oi = base["oi_thermal"].copy()
            for lo, hi in zip(EDGES_W[:-1], EDGES_W[1:]):
                ib = np.flatnonzero((s_d >= lo) & (s_d < hi))
                oi[ib] = oi[rng3.permutation(ib)]
            base["oi_thermal"] = oi
            hh = "H0"
        sk, vt, info = conditioned_sky(hh, base, np.random.default_rng([TWSEED + j, 77, 0]))
        rows_t = dp8.sepbins_data(sk, vt, skX, vtX, edges=EDGES_W)
        rt, et = np.array([x["ratio"] for x in rows_t]), np.array([x["sig_med"] for x in rows_t])
        tw[h] = dict(rb=rt.tolist(), sig=et.tolist(), words=words(rt, et, pred["all"]), sel=info)
    # pass conditions (criteria section 5)
    sT = (pred["all"]["T_canonical"]["mean"] - pred["all"]["H0"]["mean"]) * (TW1_G - 1) / (H.T_F["canonical"] - 1)
    w1 = tw["TW1"]["words"]
    sig1 = np.array(w1["sigma"])
    dm_pred1, _ = wpool(sT, sig1, MID)
    tw1_close = abs(w1["close"][0]) < 2 * w1["close"][1] and not w1["close_word"].startswith("EXCESS")
    tw1_mid = w1["mid"][0] >= 2 * w1["mid"][1] and abs(w1["mid"][0] - dm_pred1) < 2 * w1["mid"][1]
    tw1_far = w1["far"]["canonical"]["word"] != "GROWTH FOLLOWS THE FIXED ADDED VELOCITY"
    w2 = tw["TW2"]["words"]
    tw2_close = w2["close_word"].startswith("EXCESS ALREADY PRESENT")
    tw2_far = {f: w2["far"][f]["word"] != "GROWTH FOLLOWS THE ACCELERATION LAW" for f in FOOTS}
    w3 = tw["TW3"]["words"]
    tw3 = all(abs(w3[p][0]) < 2 * w3[p][1] for p in ("close", "mid", "farpool"))
    RES["twins"] = dict(TW1=dict(close=tw1_close, mid=tw1_mid, far_canonical=tw1_far, mid_pred=dm_pred1, **tw["TW1"]),
                        TW2=dict(close=tw2_close, far=tw2_far, **tw["TW2"]), TW3=dict(all_pools=tw3, **tw["TW3"]), TW2b=tw["TW2b"])
    close_ok = tw1_close and tw2_close and tw3 and tw1_mid
    far_ok = {f: tw2_far[f] and tw3 and (tw1_far if f == "canonical" else True) for f in FOOTS}
    final_close = W_["close_word"] if close_ok else f"NO WORD (twin failed); the rule alone gives {W_['close_word']}"
    final_far = {f: (W_["far"][f]["word"] if far_ok[f] else f"NO WORD (twin failed); the rule alone gives {W_['far'][f]['word']}") for f in FOOTS}
    RES["final_words"] = dict(close=final_close, far=final_far)
    # ------------------------------------------------------------ information: subsets, eccentricity, shape, RPC1
    info = {}
    for sn in subsets:
        D = meas[sn]["rb"] - pred[sn]["H0"]["mean"]
        sg = np.sqrt(meas[sn]["sig"] ** 2 + pred[sn]["H0"]["sd"] ** 2 / R)
        info[sn] = dict(Delta=D.tolist(), sigma=sg.tolist(), close=wpool(D, sg, CLOSE), mid=wpool(D, sg, MID), far=wpool(D, sg, FAR),
                        n=meas[sn]["n"].tolist())
    RES["info_subsets"] = info
    Dfl = meas["all"]["rb"] - pred["all"]["H0_flat"]["mean"]
    sfl = np.sqrt(meas["all"]["sig"] ** 2 + pred["all"]["H0_flat"]["sd"] ** 2 / R)
    RES["info_flat_e"] = dict(Delta=Dfl.tolist(), close=wpool(Dfl, sfl, CLOSE), mid=wpool(Dfl, sfl, MID), far=wpool(Dfl, sfl, FAR))
    rbc, sbc = wpool(meas["all"]["rb"], meas["all"]["sig"], CLOSE)
    RES["info_rpc1"] = dict(pooled_close_rb=(rbc, sbc), **{k: dict(value=v[0], sigma=v[1], z=(rbc - v[0]) / math.hypot(sbc, v[1]))
                                                            for k, v in RPC1.items()})
    # shape ratio q75/q25 (close bins and pooled close), data vs thermal / flat models (noise included)
    skF, vtF, _ = SM.extended_model("flat")
    shp = []
    rng6 = np.random.default_rng(6)
    for j in CLOSE + [None]:
        lo, hi = (EDGES_W[j], EDGES_W[j + 1]) if j is not None else (0.3, 2.0)
        md = (s_d >= lo) & (s_d < hi) & (vt_d < wbp.VTCAP)
        v = vt_d[md]
        q = lambda x: np.percentile(x, 75) / np.percentile(x, 25)
        Rd = q(v); bs = [q(v[rng6.integers(0, len(v), len(v))]) for _ in range(100)]
        mt_ = (skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP); mf_ = (skF >= lo) & (skF < hi) & (vtF < wbp.VTCAP)
        Rt, Rf = q(vtX[mt_]), q(vtF[mf_])
        shp.append(dict(lo=lo, hi=hi, R_data=Rd, R_sig=float(np.std(bs, ddof=1)), R_thermal=Rt, R_flat=Rf,
                        thermal_share=float(np.clip((Rd - Rf) / (Rt - Rf), 0, 1))))
    RES["info_shape"] = shp
    del skF, vtF
    RES["wall_s"] = time.time() - t0
    # ------------------------------------------------------------ print
    pr = pred["all"]
    P("")
    P(f"CLOSE WORD (0.3-2 kAU, footing-free): {final_close}")
    for f in FOOTS:
        P(f"FAR WORD ({f}, 30-100 kAU growth): {final_far[f]}")
    P("")
    P("Per bin (sample U; r_b = DP8's statistic vs the extended model population; Newton = H0 conditioned mocks, mean of 64 skies; "
      "Delta = measured - Newton; templates as r_b)")
    P("  bin kAU      |    n | r_b meas +- err   | Newton  | Delta (sigma)      | T can  | T alt  | bare can | bare alt | COMP   | H0 flat-e")
    for j, (lo, hi) in enumerate(zip(EDGES_W[:-1], EDGES_W[1:])):
        P(f"  {lo:6.2f}-{hi:6.2f} | {meas['all']['n'][j]:5d} | {meas['all']['rb'][j]:+.4f} +- {meas['all']['sig'][j]:.4f} | "
          f"{pr['H0']['mean'][j]:+.4f} | {W_['Delta'][j]:+.4f} ({W_['Delta'][j] / W_['sigma'][j]:+5.2f}) | {pr['T_canonical']['mean'][j]:+.4f} | "
          f"{pr['T_alt']['mean'][j]:+.4f} | {pr['H2_canonical']['mean'][j]:+.4f}  | {pr['H2_alt']['mean'][j]:+.4f}  | {pr['COMP']['mean'][j]:+.4f} | "
          f"{pr['H0_flat']['mean'][j]:+.4f}")
    P("  information split of the last bin:")
    for j in (14, 15):
        P(f"  {EDGES_I[j]:6.2f}-{EDGES_I[j + 1]:6.2f} | {meas['all_I']['n'][j]:5d} | {meas['all_I']['rb'][j]:+.4f} +- {meas['all_I']['sig'][j]:.4f} | "
          f"{pred['all_I']['H0']['mean'][j]:+.4f} | Delta {meas['all_I']['rb'][j] - pred['all_I']['H0']['mean'][j]:+.4f} | T can "
          f"{pred['all_I']['T_canonical']['mean'][j]:+.4f} | bare can {pred['all_I']['H2_canonical']['mean'][j]:+.4f} | COMP "
          f"{pred['all_I']['COMP']['mean'][j]:+.4f}")
    P("  registered reference (DP8 12-02, 7,416 pairs): +0.0310 +0.0291 +0.0810 +0.0627 +0.0726 +0.0494 +0.1035 (2-3 ... 20-30 kAU)")
    P(f"  pools (Delta = measured - Newton): close {W_['close'][0]:+.4f} +- {W_['close'][1]:.4f} ({W_['close_z']:+.2f} sigma); "
      f"mid (2-30, sample U) {W_['mid'][0]:+.4f} +- {W_['mid'][1]:.4f}; far {W_['farpool'][0]:+.4f} +- {W_['farpool'][1]:.4f}; "
      f"mid - close {W_['mid'][0] - W_['close'][0]:+.4f} ({W_['mid_minus_close_z']:+.2f} sigma_diff)")
    for f in FOOTS:
        F_ = W_["far"][f]
        P(f"  far chi2 ({f}, 3 dof, amplitude fitted on the seven 2-30 kAU bins): ACC (T_{f}) A {F_['ACC']['A']:.2f} +- {F_['ACC']['sA']:.2f}, "
          f"chi2 {F_['ACC']['chi2']:.2f} (p {F_['ACC']['p']:.3f}); FIXV (COMP) A {F_['FIXV']['A']:.2f} +- {F_['FIXV']['sA']:.2f}, chi2 "
          f"{F_['FIXV']['chi2']:.2f} (p {F_['FIXV']['p']:.3f}); bare law A {F_['BARE']['A']:.2f}, chi2 {F_['BARE']['chi2']:.2f} (p {F_['BARE']['p']:.3f})")
        P(f"     unscaled chi2: ACC {F_['ACC']['chi2_unscaled']:.2f}, FIXV {F_['FIXV']['chi2_unscaled']:.2f}, bare {F_['BARE']['chi2_unscaled']:.2f}; "
          f"zero excess {F_['chi2_zero']:.2f} (p {F_['p_zero']:.3f}); flat at the mid level {F_['chi2_flat_at_mid']:.2f} (p {F_['p_flat']:.3f})")
    P("")
    P("Twins (one sky each, outside the 64):")
    for h in ("TW1", "TW2", "TW3", "TW2b"):
        w = tw[h]["words"]
        P(f"  {h}: close {w['close'][0]:+.4f} +- {w['close'][1]:.4f}, mid {w['mid'][0]:+.4f} +- {w['mid'][1]:.4f}, far {w['farpool'][0]:+.4f} +- "
          f"{w['farpool'][1]:.4f}; close word {w['close_word']}; far words {w['far']['canonical']['word']} / {w['far']['alt']['word']}")
    P(f"  TW1 (planted 1.137): close absent {tw1_close}; mid recovered {tw1_mid} (predicted mid {dm_pred1:+.4f}); canonical far word not FIXV {tw1_far}")
    P(f"  TW2 (planted 0.30 km/s): close word EXCESS PRESENT {tw2_close}; far words not ACC {tw2_far}")
    P(f"  TW3 (shuffled, null): every pool within 2 sigma {tw3}")
    P("")
    P("Information (no words):")
    for sn, lab in (("clean", "RUWE cleanest third (<= 1.0127)"), ("top", "RUWE top third (> 1.0386)"), ("th4", "theta >= 4 arcsec"),
                    ("c12cov", "G5-covered pairs, cut 12 not applied"), ("c12", "G5-covered pairs, cut 12 applied (A17)")):
        x = info[sn]
        P(f"  {lab:40s} close {x['close'][0]:+.4f} +- {x['close'][1]:.4f} | mid {x['mid'][0]:+.4f} +- {x['mid'][1]:.4f} | far "
          f"{x['far'][0]:+.4f} +- {x['far'][1]:.4f} | n per bin {x['n']}")
    for sn in ("clean", "top", "th4", "c12cov", "c12"):
        P(f"    {sn:6s} r_b per bin: " + " ".join("   nan" if not np.isfinite(v) else f"{v:+.3f}" for v in meas[sn]["rb"]))
        P(f"    {sn:6s} Newton:      " + " ".join("   nan" if not np.isfinite(v) else f"{v:+.3f}" for v in pred[sn]["H0"]["mean"]))
    xf = RES["info_flat_e"]
    P(f"  against Newton with FLAT eccentricities (H0_flat): close {xf['close'][0]:+.4f} +- {xf['close'][1]:.4f}, mid {xf['mid'][0]:+.4f} +- "
      f"{xf['mid'][1]:.4f}, far {xf['far'][0]:+.4f} +- {xf['far'][1]:.4f}")
    P(f"  noise x 1.3 (H0_f1.3) Newton per bin: " + " ".join(f"{v:+.3f}" for v in pr["H0_f1.3"]["mean"]))
    P(f"  no perspective (H0_noP) Newton per bin: " + " ".join(f"{v:+.3f}" for v in pr["H0_noP"]["mean"]))
    rp = RES["info_rpc1"]
    P(f"  RPC1: pooled close measured r_b {rbc:+.4f} +- {sbc:.4f}; RPC1 thermal scale - 1 = +0.070 +- 0.013 (z {rp['thermal']['z']:+.2f}); "
      f"mix +0.058 +- 0.019 (z {rp['mix']['z']:+.2f}); RPC1 flat scale 0.955 +- 0.012 is against the flat model (not compared)")
    P("  shape ratio q75/q25 of vtilde, data vs thermal / flat models (implied thermal share, information):")
    for x in shp:
        P(f"    {x['lo']:4.2f}-{x['hi']:4.2f}: data {x['R_data']:.3f} +- {x['R_sig']:.3f}; thermal {x['R_thermal']:.3f}; flat {x['R_flat']:.3f}; "
          f"share {x['thermal_share']:.2f}")
    P(f"checks: {RES['checks']}; wall {time.time() - t0:.0f} s. " + HDR)
    json.dump(RES, open(os.path.join(HERE, "sx1_results.json"), "w"), indent=1, default=lambda o: o.tolist() if isinstance(o, np.ndarray) else
              (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, "sx1_results.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
