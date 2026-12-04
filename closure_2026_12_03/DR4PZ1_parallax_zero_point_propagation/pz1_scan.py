#!/usr/bin/env python3
"""DR4PZ1 Q2, Q3, twins and second path (criteria FROZEN_CRITERIA.md, eda2ff84b7).

POST HOC, information only.  Every DR4 parallax p -> a p + b; per pair d, s, masses, v_perp and vtilde recomputed with the builder's
formulas; the Newton reference recomputed with DR4SX1's conditioned-sky machinery (imported; the H0 sky and the cut function are
copied here so that the cuts can act on the raw parallaxes the selection used, variant A, and K1 proves the copy equals the
original bit for bit at a = 1, b = 0).  DR4UX1's statistic: Delta per bin against 64 skies, close / mid / level pools, rise,
near-far difference D = mid_V - mid_U.  r_b carries no a0: the word is the same on both footings; footings never pooled.
kappa = 1/2 and 5.41 FITTED; adopts nothing.  No line here says data confirm, support or rule out a theory.
  caffeinate -i nice -n 17 python3 -I -B pz1_scan.py [--noB]
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, json, math, os, time, warnings
import numpy as np
warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4SX1_rb_outside_2_30_kau"))
import sx1_run as SX  # noqa: E402  (read-only; imports DR4CS1's cs1_mocks: socket guard, hash checks of the pipeline and DP8)
sys.path.pop(0)
CM, H, nz, wbp, B = SX.CM, SX.H, SX.nz, SX.wbp, SX.B
G, MSUN, KAU = wbp.G, wbp.MSUN, wbp.KAU

EXT_U = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract")
EXT_V = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")
CAT_U = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv")
CAT_V = os.path.join(ROOT, "_external_data/dr4pz1_inputs/asx1_sample_V_copy.csv")
SKY_IN = {t: os.path.join(ROOT, f"_external_data/dr4pz1_inputs/asx1_skies_{t}.npz") for t in ("U", "V")}
EDGES = SX.EDGES_W
CLOSE, MID, LEVEL = list(range(0, 5)), list(range(5, 12)), list(range(0, 12))
R, NBOOT, NTW = 64, 100, 10
SEED_SKY = {"U": 20261231000, "V": 20261232000}
SEED_BOOT, SEED_TW = 20261243000, 20261244000
WIN = {"U": (0.0, 250.0), "V": (250.0, 500.0)}
SIDX = {"U": 0, "V": 1}
GRID = np.round(np.arange(-0.200, 0.5001, 0.025), 3)
B3, B_TP = 0.040, 0.150
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


# ---------------------------------------------------------------- observables (builder's formulas; mock_x's tail line for line)
def observe(p1, p2, dE, dN, th, g1, g2):
    dist = 0.5 * (1000 / p1 + 1000 / p2)
    sep_au = 1000 / p1 * th
    M1 = wbp.mass_of_MG(g1 - 5 * np.log10(dist / 10))
    M2 = wbp.mass_of_MG(g2 - 5 * np.log10(dist / 10))
    vperp = 4.74047 * np.hypot(dE, dN) * dist / 1000
    sk = sep_au / 1e3
    Mt = M1 + M2
    vt = vperp * 1e3 / np.sqrt(G * Mt * MSUN / (sk * KAU))
    return dict(sk=sk, vt=vt, p1=p1, p2=p2, dE=dE, dN=dN, dist=dist, sep_au=sep_au, Mt=Mt, M1=M1, M2=M2, th=th, vperp=vperp)


def mock_pz(c, star, L1, L2, oi, pool, z1, z2, persp, a, b):
    """SX.mock_x for H0 (fpm 1, no boost) line for line; returns the corrected observables and, for the cuts, the raw ones."""
    s, d = c["sep_kAU"], c["d_pc"]
    Mt_true = c["M1_msun"] * 1 + c["M2_msun"] * 1
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    bst = 1.0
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
    oc = observe(p1, p2, dE, dN, th, g1, g2)
    if a == 1.0 and b == 0.0:
        return oc, oc
    return oc, observe((p1 - b) / a, (p2 - b) / a, dE, dN, th, g1, g2)


def cut_win(o, star, lo, hi):
    """SX.cut_ok line for line with the distance window as a parameter (lo = 0 is SX.cut_ok; 250-500 is ASX1's cut_ok_shell)."""
    p1, p2 = o["p1"], o["p2"]
    e1, e2 = star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
        ok = (p1 > 0) & (p2 > 0) & (o["dist"] < hi) & (p1 / e1 >= 40) & (p2 / e2 >= 40)
        if lo > 0:
            ok &= o["dist"] >= lo
        ok &= np.abs(1000 / p1 - 1000 / p2) < np.minimum(4 * sd, 8)
        ok &= (o["sep_au"] > 300) & (o["sep_au"] < 100000) & (o["Mt"] > 0.464) & (o["Mt"] < 4.31)
        th = o["th"]
        ok &= np.abs(p1 - p2) / np.hypot(e1, e2) < np.where(th < 4, 6.0, 3.0)
        dmu, sdmu = B.delta_mu_and_sigma(o["dE"], o["dN"], 0.0, 0.0, star["pmra_error1"], star["pmdec_error1"],
                                         star["pmra_error2"], star["pmdec_error2"])
        ok &= dmu < 0.44428 * p1 ** 1.5 * th ** -0.5 + 2 * sdmu
    return ok


def base_draws(GLs, seed):
    """SX.base_draws line for line on a given pair set."""
    n = GLs["n"]
    rng = np.random.default_rng(seed)
    s = GLs["c"]["sep_kAU"]
    return dict(oi_thermal=SX.draw_orbits_x(GLs["pool_thermal"], s, rng), oi_flat=SX.draw_orbits_x(GLs["pool_flat"], s, rng),
                z1=rng.standard_normal((n, 3)), z2=rng.standard_normal((n, 3)), zv=rng.standard_normal((n, 3)),
                cu=rng.random(n), cx=rng.standard_normal((n, 2)))


def sky_pz(GLs, base, srng, a, b, lo, hi, full=False):
    """SX.conditioned_sky("H0", ...) line for line, the cuts on the raw parallaxes (a p_raw + b = p_corr)."""
    c, star, L1, L2, n = GLs["c"], GLs["star"], GLs["L1"], GLs["L2"], GLs["n"]
    pool = GLs["pool_thermal"]
    oi = base["oi_thermal"].copy()
    z1, z2, zv, cu, cx = (base[k].copy() for k in ("z1", "z2", "zv", "cu", "cx"))
    has_rv, vr_meas = GLs["has_rv"], GLs["vr_meas"]

    def persp_of(idx, zv_):
        vr_mod = CM.systemic_draw(c["l_gal"][idx], c["b_gal"][idx], c["d_pc"][idx], zv_)[2]
        return (star["pmra1"][idx], star["pmdec1"][idx], np.where(has_rv[idx], vr_meas[idx], vr_mod))

    todo = np.arange(n)
    for it in range(SX.SEL_ITERS):
        cs, ss = SX.sub(c, todo, n), SX.sub(star, todo, n)
        _, orw = mock_pz(cs, ss, L1[todo], L2[todo], oi[todo], pool, z1[todo], z2[todo], persp_of(todo, zv[todo]), a, b)
        ok = cut_win(orw, ss, lo, hi)
        todo = todo[~ok]
        if len(todo) == 0:
            break
        oi[todo] = SX.draw_orbits_x(pool, c["sep_kAU"][todo], srng)
        z1[todo] = srng.standard_normal((len(todo), 3)); z2[todo] = srng.standard_normal((len(todo), 3))
        zv[todo] = srng.standard_normal((len(todo), 3)); cu[todo] = srng.random(len(todo)); cx[todo] = srng.standard_normal((len(todo), 2))
    allx = np.arange(n)
    oc, orw = mock_pz(c, star, L1, L2, oi, pool, z1, z2, persp_of(allx, zv), a, b)
    if full:
        return oc, orw, int(len(todo))
    return oc["sk"], oc["vt"], int(len(todo))


# ---------------------------------------------------------------- samples
def load_sample(tag, cat, ext):
    """ASX1's load_sample (the star columns, correlations, RV), plus the raw parallaxes, pm differences and theta of the data."""
    rows = list(csv.DictReader(open(cat)))
    n = len(rows)
    fcol = lambda k: np.array([float(r[k]) for r in rows])
    c = {k: fcol(k) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance")}
    th = fcol("theta_arcsec"); vp = fcol("v_perp_kms")
    sid1 = np.array([int(r["source_id1"]) for r in rows]); sid2 = np.array([int(r["source_id2"]) for r in rows])
    S = np.load(os.path.join(ext, "stage_A.npz"))
    sid = S["source_id"]; o_ = np.argsort(sid)
    cz = np.load(os.path.join(ext, "stage_G_corr_primary.npz")); cs_ = cz["source_id"]; co = np.argsort(cs_)
    kk = {t: o_[np.searchsorted(sid[o_], x)] for t, x in (("1", sid1), ("2", sid2))}
    for t, x in (("1", sid1), ("2", sid2)):
        assert np.all(sid[kk[t]] == x)
    star = {}
    for f in ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "pmra", "pmdec", "radial_velocity"):
        col = S[f]
        for t in ("1", "2"):
            star[f + t] = np.asarray(col[kk[t]], float)
        del col
    for t, x in (("1", sid1), ("2", sid2)):
        j = co[np.clip(np.searchsorted(cs_[co], x), 0, len(cs_) - 1)]
        have = cs_[j] == x
        star["r_pa" + t] = np.where(have, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(have, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
    del S, sid, o_
    r1, r2 = star["radial_velocity1"], star["radial_velocity2"]
    has_rv = np.isfinite(r1) | np.isfinite(r2)
    vr_meas = np.where(np.isfinite(r1) & np.isfinite(r2), 0.5 * (r1 + r2), np.where(np.isfinite(r1), r1, np.where(np.isfinite(r2), r2, 0.0)))
    raw = dict(p1=star["parallax1"], p2=star["parallax2"], dE=star["pmra1"] - star["pmra2"], dN=star["pmdec1"] - star["pmdec2"], th=th,
               g1=star["phot_g_mean_mag1"], g2=star["phot_g_mean_mag2"])
    return dict(tag=tag, n=n, c=c, star=star, has_rv=has_rv, vr_meas=vr_meas, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"),
                raw=raw, vp_cat=vp, sha=sha256(cat), sid1=sid1, sid2=sid2)


def transformed(smp, a, b, idx=None):
    """The pair set with every DR4 parallax mapped p -> a p + b: data observables and the c dict the skies condition on."""
    rw = smp["raw"] if idx is None else {k: v[idx] for k, v in smp["raw"].items()}
    o = observe(a * rw["p1"] + b, a * rw["p2"] + b, rw["dE"], rw["dN"], rw["th"], rw["g1"], rw["g2"])
    keys = ("c", "star", "has_rv", "vr_meas", "L1", "L2")
    G_ = {k: (smp[k] if idx is None else (SX.sub(smp[k], idx, smp["n"]) if isinstance(smp[k], dict) else smp[k][idx])) for k in keys}
    c = dict(G_["c"])
    c.update(sep_kAU=o["sk"], M1_msun=o["M1"], M2_msun=o["M2"], d_pc=o["dist"])
    G_["c"] = c
    G_["n"] = len(o["sk"])
    G_["pool_thermal"], G_["pool_flat"] = POOLS["thermal"], POOLS["flat"]
    return o, G_


POOLS = {}
MODMED = None


def rb(sk, vt):
    return SX.rb_fast(sk, vt, np.ones(len(sk), bool), MODMED, EDGES)


def boot_sd(sk, vt, seed):
    rng = np.random.default_rng(seed)
    n = len(sk)
    Bm = np.empty((NBOOT, len(EDGES) - 1))
    for k in range(NBOOT):
        j = rng.integers(0, n, n)
        Bm[k] = rb(sk[j], vt[j])
    return np.nanstd(Bm, 0, ddof=1)


def reference(GLs, tag, a, b, lo, hi):
    A_ = np.empty((R, len(EDGES) - 1)); unres = 0
    for k in range(R):
        seed = SEED_SKY[tag] + k
        base = base_draws(GLs, seed)
        sk, vt, u = sky_pz(GLs, base, np.random.default_rng([seed, 77, 0]), a, b, lo, hi)
        A_[k] = rb(sk, vt); unres += u
    return np.nanmean(A_, 0), np.nanstd(A_, 0, ddof=1), unres


def wpool(d, s, idx):
    d, s = np.asarray(d, float)[idx], np.asarray(s, float)[idx]
    ok = np.isfinite(d) & np.isfinite(s) & (s > 0)
    w = 1 / s[ok] ** 2
    return float(np.sum(d[ok] * w) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))


def pools(D, sig):
    c, m, l = wpool(D, sig, CLOSE), wpool(D, sig, MID), wpool(D, sig, LEVEL)
    f = wpool(D, sig, list(range(12, 15)))
    return dict(close=c, mid=m, level=l, far=f, rise=(m[0] - c[0], math.hypot(m[1], c[1])))


def measure(sk, vt, ref, seed):
    r = rb(sk, vt); sb = boot_sd(sk, vt, seed)
    D = r - ref[0]; sig = np.sqrt(sb ** 2 + ref[1] ** 2 / R)
    return D, sig, pools(D, sig)


def nearfar(pu, pv):
    D = pv["mid"][0] - pu["mid"][0]; s = math.hypot(pv["mid"][1], pu["mid"][1])
    w = np.array([1 / pu["rise"][1] ** 2, 1 / pv["rise"][1] ** 2])
    rc = float((w[0] * pu["rise"][0] + w[1] * pv["rise"][0]) / w.sum())
    return dict(D=D, sD=s, z=D / s, Dlev=pv["level"][0] - pu["level"][0], zlev=(pv["level"][0] - pu["level"][0]) / math.hypot(pv["level"][1], pu["level"][1]),
                rise_comb=(rc, float(1 / math.sqrt(w.sum()))))


def q3(bs, D, sD):
    """zero of D(b) by linear interpolation (the sign change nearest b = 0); sigma = sigma_D / |slope| (fit within +-0.1 mas)."""
    bs, D, sD = map(np.asarray, (bs, D, sD))
    cand = []
    for i in range(len(bs) - 1):
        if D[i] == 0:
            cand.append(bs[i])
        elif D[i] * D[i + 1] < 0:
            cand.append(bs[i] + (bs[i + 1] - bs[i]) * D[i] / (D[i] - D[i + 1]))
    if not cand:
        return dict(delta0=None, sigma=None, note="beyond the grid")
    d0 = float(min(cand, key=abs))
    m = np.abs(bs - d0) <= 0.1 + 1e-9
    slope = np.polyfit(bs[m], D[m], 1)[0]
    s_at = float(np.interp(d0, bs, sD))
    return dict(delta0=d0, sigma=float(s_at / abs(slope)), slope=float(slope), n_cross=len(cand))


def z_cross2(bs, z):
    """smallest b >= 0 where z falls below 2 (interpolated), if z(0) >= 2."""
    bs, z = np.asarray(bs), np.asarray(z)
    i0 = int(np.argmin(np.abs(bs)))
    if abs(z[i0]) < 2:
        return 0.0
    for i in range(i0, len(bs) - 1):
        if abs(z[i]) >= 2 > abs(z[i + 1]):
            return float(bs[i] + (bs[i + 1] - bs[i]) * (abs(z[i]) - 2) / (abs(z[i]) - abs(z[i + 1])))
    return None


def main():
    global MODMED
    ap = argparse.ArgumentParser(); ap.add_argument("--noB", action="store_true"); a_ = ap.parse_args()
    t0 = time.time()
    out, RES = [], {"criteria_commit": "eda2ff84b7"}
    P = lambda s="": (print(s, flush=True), out.append(s))
    P("DR4PZ1: the DR4 parallax zero point through samples U and V (POST HOC, information only). " + HDR)
    q1 = json.load(open(os.path.join(HERE, "pz1_q1.json")))
    c1, s1 = q1["M1"]["c1"], q1["M1"]["s1"]
    lo_al, hi_al = q1["allowed"]
    SCAN = {"S0": (1.0, 0.0), "S1": (1 / s1, -c1 / s1), "S2": (1 / s1, -c1 / s1 - B3), "S3": (1 / s1, -c1 / s1 + B3),
            "S4": (1.0, 0.044), "S5": (1.0, 0.048), "S6": (1 / 0.991, 0.044 / 0.991), "S7": (1.0, -0.044)}
    LAB = {"S0": "as registered", "S1": "Q1 alone", "S2": "Q1, DR3 scan -0.040", "S3": "Q1, DR3 scan +0.040", "S4": "OCR1 offset +0.044",
           "S5": "PROVISIONAL public +0.048", "S6": "OCR1 full relation", "S7": "sign mutant -0.044 (information)"}
    RES["scan_def"] = {k: dict(a=v[0], b=v[1], label=LAB[k]) for k, v in SCAN.items()}
    RES["allowed"] = [lo_al, hi_al]
    smp = {"U": load_sample("U", CAT_U, EXT_U), "V": load_sample("V", CAT_V, EXT_V)}
    assert smp["V"]["sha"].startswith("f1e214a6aaa8221a")
    for t in smp:
        P(f"  sample {t}: {smp[t]['n']:,d} pairs, sha256 {smp[t]['sha'][:16]}")
    skX, vtX, _ = SX.SM.extended_model("thermal")
    MODMED = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(EDGES[:-1], EDGES[1:])])
    del skX, vtX
    POOLS["thermal"] = nz.orbit_pool(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
    POOLS["flat"] = SX.orbit_pool_x(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), ecc="flat")

    # ---- K0: recomputed observables equal the catalogues at S0
    k0 = {}
    for t, sm in smp.items():
        o, _ = transformed(sm, 1.0, 0.0)
        c = sm["c"]
        k0[t] = max(float(np.max(np.abs(o[x] / c[y] - 1))) for x, y in (("sk", "sep_kAU"), ("dist", "d_pc"), ("M1", "M1_msun"), ("M2", "M2_msun")))
        k0[t] = max(k0[t], float(np.max(np.abs(o["vperp"] / sm["vp_cat"] - 1))))
    P(f"  K0 recomputed sep, d, M1, M2, v_perp vs the catalogues at S0: max relative difference U {k0['U']:.1e}, V {k0['V']:.1e} "
      f"({'PASS' if max(k0.values()) < 1e-9 else 'FAIL'})")
    RES["K0"] = k0
    if max(k0.values()) >= 1e-9:
        raise SystemExit("K0 failed")
    # ---- K1: the sky copy equals ASX1's stored H0 skies
    k1 = {}
    for t, sm in smp.items():
        _, GLs = transformed(sm, 1.0, 0.0)
        z = np.load(SKY_IN[t])
        eq = 0
        for k in (0, 1, 2, 63):
            seed = SEED_SKY[t] + k
            sk, vt, _ = sky_pz(GLs, base_draws(GLs, seed), np.random.default_rng([seed, 77, 0]), 1.0, 0.0, *WIN[t])
            eq += int(np.array_equal(sk.astype(np.float32), z["H0_s"][k]) and np.array_equal(vt.astype(np.float32), z["H0_v"][k]))
        k1[t] = eq
    P(f"  K1 the lane's sky copy at S0 equals ASX1's stored H0 skies (4 of 64 checked per sample): U {k1['U']}/4, V {k1['V']}/4 "
      f"({'PASS' if min(k1.values()) == 4 else 'FAIL'})")
    RES["K1"] = k1
    if min(k1.values()) < 4:
        raise SystemExit("K1 failed")

    # ---- variant A on the scan list and the grid
    REF = {}

    def run_point(name, a, b, bi):
        rr = {}
        for t, sm in smp.items():
            key = (t, round(a, 9), round(b, 9))
            o, GLs = transformed(sm, a, b)
            if key not in REF:
                REF[key] = reference(GLs, t, a, b, *WIN[t])
            D, sig, pl = measure(o["sk"], o["vt"], REF[key][:2], SEED_BOOT + 1000 * SIDX[t] + bi)
            rr[t] = dict(D=D, sig=sig, pools=pl, unresolved=REF[key][2], median_d=float(np.median(o["dist"])))
        rr["nf"] = nearfar(rr["U"]["pools"], rr["V"]["pools"])
        return rr

    A = {}
    for i, (nm, (a, b)) in enumerate(SCAN.items()):
        t1 = time.time()
        A[nm] = run_point(nm, a, b, i)
        P(f"    variant A {nm} ({time.time() - t1:.0f} s)")
    AG = {}
    for i, b in enumerate(GRID):
        AG[float(b)] = run_point(f"g{b:+.3f}", 1.0, float(b), 100 + i)
    P(f"  variant A done ({time.time() - t0:.0f} s)")
    # K2 against DR4UX1
    ux = dict(U=dict(close=(0.0377, 0.0063), mid=(0.0545, 0.0090)), V=dict(close=(0.0606, 0.0081), mid=(0.1071, 0.0073)))
    k2 = all(abs(A["S0"][t]["pools"][p][0] - ux[t][p][0]) <= 0.003 and abs(A["S0"][t]["pools"][p][1] / ux[t][p][1] - 1) <= 0.25
             for t in ux for p in ux[t])
    P("  K2 S0 pools vs DR4UX1 (0.003 in value, 25 % in error): " + "; ".join(
        f"{t} {p} {A['S0'][t]['pools'][p][0]:+.4f} +- {A['S0'][t]['pools'][p][1]:.4f} (UX1 {ux[t][p][0]:+.4f} +- {ux[t][p][1]:.4f})"
        for t in ux for p in ux[t]) + f": {'PASS' if k2 else 'FAIL'}")
    RES["K2"] = bool(k2)

    # ---- tables
    def row(nm, x, base):
        u, v, nf = x["U"]["pools"], x["V"]["pools"], x["nf"]
        bu, bv = base["U"]["pools"], base["V"]["pools"]
        return (f"  {nm:4s} U level {u['level'][0]:+.4f}+-{u['level'][1]:.4f} ({u['level'][0] - bu['level'][0]:+.4f}) close {u['close'][0]:+.4f} "
                f"mid {u['mid'][0]:+.4f} rise {u['rise'][0]:+.4f}+-{u['rise'][1]:.4f} ({u['rise'][0] - bu['rise'][0]:+.4f}) | "
                f"V level {v['level'][0]:+.4f}+-{v['level'][1]:.4f} ({v['level'][0] - bv['level'][0]:+.4f}) close {v['close'][0]:+.4f} "
                f"mid {v['mid'][0]:+.4f} rise {v['rise'][0]:+.4f}+-{v['rise'][1]:.4f} ({v['rise'][0] - bv['rise'][0]:+.4f}) | "
                f"D {nf['D']:+.4f}+-{nf['sD']:.4f} z {nf['z']:+.2f} (level diff z {nf['zlev']:+.2f}) | comb rise {nf['rise_comb'][0]:+.4f}+-{nf['rise_comb'][1]:.4f}")
    P("\nQ2 variant A (membership fixed; Newton reference recomputed with the cuts on the raw parallaxes); changes from S0 in brackets:")
    for nm in SCAN:
        a, b = SCAN[nm]
        P(f"  {nm} = {LAB[nm]} (a {a:.6f}, b {b:+.5f} mas)")
        P(row(nm, A[nm], A["S0"]))
    P("\n  grid (variant A, a = 1): b | U level | V level | U rise | V rise | D = mid_V - mid_U (z)")
    for b, x in AG.items():
        P(f"   {b:+.3f} | {x['U']['pools']['level'][0]:+.4f} | {x['V']['pools']['level'][0]:+.4f} | {x['U']['pools']['rise'][0]:+.4f} | "
          f"{x['V']['pools']['rise'][0]:+.4f} | {x['nf']['D']:+.4f} +- {x['nf']['sD']:.4f} ({x['nf']['z']:+.2f})")

    # ---- Q3 and the word (variant A)
    bs = np.array(list(AG)); Dg = np.array([AG[b]["nf"]["D"] for b in bs]); sDg = np.array([AG[b]["nf"]["sD"] for b in bs])
    zg = Dg / sDg
    q = q3(bs, Dg, sDg); d2 = z_cross2(bs, zg)
    D0 = AG[0.0]["nf"]["D"]
    inside = [(b, D_, s_) for b, D_, s_ in zip(bs, Dg, sDg) if lo_al <= b <= hi_al]
    for e in (lo_al, hi_al):
        inside.append((e, float(np.interp(e, bs, Dg)), float(np.interp(e, bs, sDg))))
    minz = min(abs(D_ / s_) for _, D_, s_ in inside)
    minD = min(D_ for _, D_, _ in inside)
    maxfall = max(D0 - D_ for _, D_, _ in inside)
    if minz < 2:
        rule = "ZERO POINT CARRIES THE NEAR-FAR DIFFERENCE"
    elif maxfall >= D0 / 3:
        rule = "CARRIES PART"
    else:
        rule = "DOES NOT CARRY IT"
    RES["Q3"] = dict(q3=q, delta2=d2, D0=D0, minz_allowed=minz, minD_allowed=minD, max_fall_allowed=maxfall,
                     fall_fraction=maxfall / D0, rule_word=rule)
    P(f"\nQ3 (variant A): D(S0) = {D0:+.4f} (z {AG[0.0]['nf']['z']:+.2f}); zero of D at b = "
      + (f"{q['delta0']:+.4f} +- {q['sigma']:.4f} mas (slope {q['slope']:+.3f} per mas; {q['n_cross']} crossing(s))" if q["delta0"] is not None else "beyond the grid")
      + f"; z falls below 2 at b = " + (f"{d2:+.4f}" if d2 is not None else "beyond the grid") + " mas")
    P(f"  allowed range [{lo_al:+.4f}, {hi_al:+.4f}] mas: min |z| inside {minz:.2f}; largest fall of D inside {maxfall:+.4f} "
      f"({maxfall / D0 * 100:.0f} % of D(S0)); smallest D inside {minD:+.4f}")
    P(f"  rule reading: {rule}")

    # ---- twins (variant A machinery, data references)
    def twin_scan(raw_t):
        Ds, sDs, zs = [], [], []
        for i, b in enumerate(bs):
            pl = {}
            for t in ("U", "V"):
                rw = raw_t[t]
                o = observe(rw["p1"] + b, rw["p2"] + b, rw["dE"], rw["dN"], rw["th"], rw["g1"], rw["g2"])
                key = (t, 1.0, round(float(b), 9))
                _, _, pl[t] = measure(o["sk"], o["vt"], REF[key][:2], rw["seed"] * 7 + i)
            nf = nearfar(pl["U"], pl["V"])
            Ds.append(nf["D"]); sDs.append(nf["sD"]); zs.append(nf["z"])
        return np.array(Ds), np.array(sDs), np.array(zs)

    def twin_raw(t, bp, seed):
        sm = smp[t]
        _, GLs = transformed(sm, 1.0, bp)
        oc, orw, _ = sky_pz(GLs, base_draws(GLs, seed), np.random.default_rng([seed, 77, 0]), 1.0, bp, *WIN[t], full=True)
        return dict(p1=orw["p1"], p2=orw["p2"], dE=orw["dE"], dN=orw["dN"], th=orw["th"], g1=sm["raw"]["g1"], g2=sm["raw"]["g2"], seed=seed)

    TW = {}
    t1 = time.time()
    for j, (nm, bp) in enumerate((("TPa", B_TP), ("TPb", 0.0))):
        reads = []
        for k in range(NTW):
            raw_t = {t: twin_raw(t, bp, SEED_TW + 100 * j + k + 10000 * SIDX[t]) for t in ("U", "V")}
            Ds, sDs, zs = twin_scan(raw_t)
            qq = q3(bs, Ds, sDs)
            i0 = int(np.argmin(np.abs(bs))); im = int(np.argmin(np.abs(bs + B_TP)))
            rd = dict(delta0=qq["delta0"], sigma=qq["sigma"], z0=float(zs[i0]), D0=float(Ds[i0]), Dmut=float(Ds[im]))
            if nm == "TPa":
                rd["pass"] = bool(qq["delta0"] is not None and abs(qq["delta0"] - B_TP) <= 2 * qq["sigma"])
                rd["passc"] = bool(abs(Ds[im]) > abs(Ds[i0]))
            else:
                rd["pass"] = bool(abs(zs[i0]) < 2 and qq["delta0"] is not None and abs(qq["delta0"]) <= 2 * qq["sigma"])
            reads.append(rd)
        TW[nm] = reads
    tpa = sum(r["pass"] for r in TW["TPa"]); tpb = sum(r["pass"] for r in TW["TPb"]); tpc = sum(r["passc"] for r in TW["TPa"])
    ok_tw = tpa >= 8 and tpb >= 8 and tpc >= 8
    P(f"\nTwins ({time.time() - t1:.0f} s): TPa (planted +{B_TP:.3f}) recovered within 2 sigma in {tpa}/10 "
      f"(delta0 " + ", ".join(f"{r['delta0']:+.3f}+-{r['sigma']:.3f}" if r["delta0"] is not None else "none" for r in TW["TPa"]) + ")")
    P(f"  TPb (no offset) |z(0)| < 2 and delta0 within 2 sigma of 0 in {tpb}/10 (z(0) " + ", ".join(f"{r['z0']:+.2f}" for r in TW["TPb"])
      + "; delta0 " + ", ".join(f"{r['delta0']:+.3f}" if r["delta0"] is not None else "none" for r in TW["TPb"]) + ")")
    P(f"  TPc (sign mutant on TPa) |D(-{B_TP:.3f})| > |D(0)| in {tpc}/10 (D(0) / D(mutant): " +
      ", ".join(f"{r['D0']:+.3f}/{r['Dmut']:+.3f}" for r in TW["TPa"]) + ")")
    RES["twins"] = dict(reads=TW, TPa=tpa, TPb=tpb, TPc=tpc, all_pass=ok_tw)
    word = rule if ok_tw else f"NO WORD (twin failed: TPa {tpa}, TPb {tpb}, TPc {tpc}/10); the rule alone gives {rule}"
    RES["word"] = word

    # ---- second path
    sp = {}
    for nm in ("S4", "S6"):
        a, b = SCAN[nm]
        for t, sm in smp.items():
            o0, _ = transformed(sm, 1.0, 0.0); o1, _ = transformed(sm, a, b)
            full = np.log(o1["vt"] / o0["vt"])
            dln = np.log(o1["dist"] / o0["dist"])
            rw = sm["raw"]; eps = 1e-4
            Mt = lambda f: wbp.mass_of_MG(rw["g1"] - 5 * np.log10(o0["dist"] * f / 10)) + wbp.mass_of_MG(rw["g2"] - 5 * np.log10(o0["dist"] * f / 10))
            dlnM = (np.log(Mt(1 + eps)) - np.log(Mt(1 - eps))) / (np.log(1 + eps) - np.log(1 - eps))
            alpha = 1.5 - 0.5 * dlnM
            an = alpha * dln; an125 = 1.25 * dln
            fr = float(np.mean(np.abs(an - full) <= 0.1 * np.abs(full)))
            fr125 = float(np.mean(np.abs(an125 - full) <= 0.1 * np.abs(full)))
            sp[f"{nm}_{t}"] = dict(frac=fr, frac_125=fr125, median_alpha=float(np.median(alpha)), median_exp=float(np.median(full / dln)),
                                   median_full=float(np.median(full)), median_an=float(np.median(an)))
    sp_ok = all(x["frac"] >= 0.95 for x in sp.values())
    RES["second_path"] = dict(rows=sp, passed=sp_ok)
    P("\nSecond path (alpha_i = 1.5 - 0.5 dlnM_t/dln d per pair vs full recomputation; pass >= 95 % of pairs within 10 % of the shift):")
    for k_, x in sp.items():
        P(f"  {k_}: {x['frac'] * 100:.1f} % within 10 % (constant 1.25: {x['frac_125'] * 100:.1f} %); median alpha {x['median_alpha']:.3f}, "
          f"median realised exponent {x['median_exp']:.3f}; median Delta ln vtilde full {x['median_full']:+.5f}, analytic {x['median_an']:+.5f}")
    P(f"  second path: {'PASS' if sp_ok else 'FAIL'}")

    # ---- variant B (re-selection within U + V on disk)
    if not a_.noB:
        t1 = time.time()
        un = {}
        for k in ("c", "star", "raw"):
            un[k] = {x: np.concatenate([smp["U"][k][x], smp["V"][k][x]]) for x in smp["U"][k]}
        for k in ("has_rv", "vr_meas", "L1", "L2"):
            un[k] = np.concatenate([smp["U"][k], smp["V"][k]])
        un["n"] = smp["U"]["n"] + smp["V"]["n"]
        origin = np.r_[np.zeros(smp["U"]["n"], int), np.ones(smp["V"]["n"], int)]
        dV = smp["V"]["c"]["d_pc"]
        dens = float(np.sum(dV >= 490.0) / 10.0)   # pairs per pc in V's outer 10 pc (raw)

        def run_B(a, b, bi):
            o, _ = transformed(un, a, b)
            okc = (o["sep_au"] > 300) & (o["sep_au"] < 100000) & (o["Mt"] > 0.464) & (o["Mt"] < 4.31)
            mem = {"U": np.flatnonzero(okc & (o["dist"] < 250)), "V": np.flatnonzero(okc & (o["dist"] >= 250) & (o["dist"] < 500))}
            rr = {}
            for t in ("U", "V"):
                idx = mem[t]
                oo, GLs = transformed(un, a, b, idx)
                ref = reference(GLs, t, 1.0, 0.0, *WIN[t])
                D, sig, pl = measure(oo["sk"], oo["vt"], ref[:2], SEED_BOOT + 1000 * SIDX[t] + 500 + bi)
                rr[t] = dict(pools=pl, n=int(len(idx)), from_other=int(np.sum(origin[idx] != SIDX[t])))
            rr["nf"] = nearfar(rr["U"]["pools"], rr["V"]["pools"])
            d_edge = 1000.0 / ((1000.0 / 500.0 - b) / a)
            rr["missing_est"] = dens * (d_edge - 500.0)
            return rr
        BB = {nm: run_B(a, b, i) for i, (nm, (a, b)) in enumerate(SCAN.items())}
        BG = {float(b): run_B(1.0, float(b), 100 + i) for i, b in enumerate(GRID)}
        P(f"\nQ2 variant B (re-selection within U + V on disk; information; {time.time() - t1:.0f} s):")
        for nm, x in BB.items():
            P(f"  {nm}: N_U {x['U']['n']:,d} ({x['U']['from_other']:,d} from V), N_V {x['V']['n']:,d} ({x['V']['from_other']:,d} from U), "
              f"est. pairs entering V from beyond raw 500 pc not on disk {x['missing_est']:+.0f}")
            P(row(nm, x, BB["S0"]))
        bsB = np.array(list(BG)); DB = np.array([BG[b]["nf"]["D"] for b in bsB]); sDB = np.array([BG[b]["nf"]["sD"] for b in bsB])
        qB = q3(bsB, DB, sDB)
        DB0 = BG[0.0]["nf"]["D"]
        insB = [(D_, s_) for b, D_, s_ in zip(bsB, DB, sDB) if lo_al <= b <= hi_al] + \
               [(float(np.interp(e, bsB, DB)), float(np.interp(e, bsB, sDB))) for e in (lo_al, hi_al)]
        minzB = min(abs(D_ / s_) for D_, s_ in insB); fallB = max(DB0 - D_ for D_, _ in insB)
        ruleB = "ZERO POINT CARRIES THE NEAR-FAR DIFFERENCE" if minzB < 2 else ("CARRIES PART" if fallB >= DB0 / 3 else "DOES NOT CARRY IT")
        P("  grid B: " + "; ".join(f"{b:+.3f}: D {BG[b]['nf']['D']:+.4f} (z {BG[b]['nf']['z']:+.2f})" for b in bsB))
        P(f"  Q3 variant B: zero of D at " + (f"{qB['delta0']:+.4f} +- {qB['sigma']:.4f} mas" if qB["delta0"] is not None else "beyond the grid")
          + f"; min |z| in the allowed range {minzB:.2f}; largest fall {fallB:+.4f} ({fallB / DB0 * 100:.0f} %); rule reading (information): {ruleB}")
        RES["B"] = dict(scan={k: dict(U=v["U"], V=v["V"], nf=v["nf"], missing_est=v["missing_est"]) for k, v in BB.items()},
                        grid={str(b): v["nf"] for b, v in BG.items()}, q3=qB, minz=minzB, fall=fallB, rule=ruleB)
    else:
        P("\nVariant B not run (--noB).")

    P(f"\nWORD (variant A, the same on both footings; canonical: {word}; alt: {word})")
    P(f"wall {time.time() - t0:.0f} s. Registered DR4 wide-binary labels unchanged (UNDECIDED both footings). " + HDR)
    RES["A_scan"] = {k: dict(U=dict(pools=v["U"]["pools"], D=v["U"]["D"], sig=v["U"]["sig"], unresolved=v["U"]["unresolved"], median_d=v["U"]["median_d"]),
                             V=dict(pools=v["V"]["pools"], D=v["V"]["D"], sig=v["V"]["sig"], unresolved=v["V"]["unresolved"], median_d=v["V"]["median_d"]),
                             nf=v["nf"]) for k, v in A.items()}
    RES["A_grid"] = {str(b): dict(nf=v["nf"], U=v["U"]["pools"], V=v["V"]["pools"]) for b, v in AG.items()}
    RES["wall_s"] = time.time() - t0

    def dflt(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        return float(o)
    json.dump(RES, open(os.path.join(HERE, "pz1_scan.json"), "w"), indent=1, default=dflt)
    open(os.path.join(HERE, "pz1_scan.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
