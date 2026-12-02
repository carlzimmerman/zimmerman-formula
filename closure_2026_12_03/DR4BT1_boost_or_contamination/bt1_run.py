#!/usr/bin/env python3
"""DR4BT1: does the DR4 wide-binary excess follow ACCELERATION or ASTROMETRIC QUALITY (RUWE) when both are controlled at once?
Criteria FROZEN_CRITERIA.md (this folder), committed alone first (2ab6aec291).
Reuses unchanged: DR4HC1 hc1_run.py (load_pairs, orbit_pool_vz, mock_obs, rb_fast), DR4NZ1 nz1_run.py (draw_orbits, chol, gfit,
cached models), DP8's sepbins_data, and ARA5's ara5.py (the part above its K0 block, executed unchanged in a namespace).
POST HOC, information only; statistical errors only; no registered label changes. kappa = 1/2 FITTED; footings never pooled;
Rule 6 stays ADOPTED; adopts nothing. Nothing here says the data confirm, support or rule out a theory.
  OMP_NUM_THREADS=1 nice -n 10 python3 -B bt1_run.py [--nproc 3] [--nperm 500]
Writes bt1_raw.pkl to scratch (real_research/data/widebinaries/dr4_extract_bulk/bt1/); bt1_aggregate.py makes the tables.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, contextlib, io, json, math, os, pickle, time
import multiprocessing as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4HC1_hidden_companion_diagnostics"))
import hc1_run as hc  # noqa: E402  (read-only; imports nz1_run, which disables sockets)

nz, wbp, dp8 = hc.nz, hc.wbp, hc.dp8
G, MSUN, KAU = nz.G, nz.MSUN, nz.KAU
FOOT = ("canonical", "alt")
CAT, RUNG, EXT = hc.CAT, hc.RUNG, hc.EXT
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/bt1")
ARA5 = os.path.join(ROOT, "closure_2026_12_03/ARA5_dr4_shape_test/ara5.py")
EDGES = list(dp8.EDGES)
NMIN = 20
R_NN, R_BL, R_CT, R_B6, R_PERM = 64, 16, 16, 32, 16
SMOKE = os.environ.get("BT1_SMOKE") == "1"
if SMOKE:                                                               # plumbing test only; its output is never read for numbers
    R_NN, R_BL, R_CT, R_B6, R_PERM = 6, 3, 3, 3, 3

# ---------------------------------------------------------------- ARA5's bare-law machinery (unchanged source, part above K0)
_src = open(ARA5).read().split("# ================================================================ K0")[0]
A5 = {"__file__": ARA5, "__name__": "ara5_ns"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(_src, ARA5, "exec"), A5)

GL = {}


def mock_b(c, star, L1, L2, oi, pool, z1, z2, boost=None, xE=None, xN=None):
    """hc.mock_obs with an optional multiplicative velocity factor per pair (identity with hc.mock_obs checked when boost is None)."""
    s, d = c["sep_kAU"], c["d_pc"]
    Mt_true = c["M1_msun"] + c["M2_msun"]
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale
    if boost is not None:
        vE = vE * boost; vN = vN * boost
    if xE is not None:
        vE = vE + xE; vN = vN + xN
    dmuE, dmuN = -vE / (4.74047 * d / 1000), -vN / (4.74047 * d / 1000)
    n1 = np.einsum("nij,nj->ni", L1, z1)
    n2 = np.einsum("nij,nj->ni", L2, z2)
    p = 1000.0 / d
    p1, p2 = p + n1[:, 0], p + n2[:, 0]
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
    return sk, vt, gN


def law_boost(c, pool, oi, foot):
    """sqrt of ARA5's mu-averaged Arm A force boost at the drawn orbit's 3-D separation."""
    u, zl = pool["u"][oi], pool["zl"][oi]
    r3d = (c["sep_kAU"] * KAU / u) * np.sqrt(u ** 2 + zl ** 2)
    Mt = (c["M1_msun"] + c["M2_msun"]) * MSUN
    B = A5["B_M1"](foot, r3d, Mt, None, avg=True)
    return np.sqrt(np.maximum(B, 0.0))


def draw(c, r, seed0):
    n = len(c["sep_kAU"])
    rng = np.random.default_rng(seed0 + r)
    oi = nz.draw_orbits(GL["pool"], c["sep_kAU"], rng)
    z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
    return oi, z1, z2


def fits(vt, gN, masks, foots, seed):
    rr = np.random.default_rng(seed)
    return {f: {k: nz.gfit(vt, gN, m, f, rr)[:2] for k, m in masks.items()} for f in foots}


def job(r):
    c, star, pool, L1, L2 = GL["c"], GL["star"], GL["pool"], GL["L1"], GL["L2"]
    n = len(c["sep_kAU"])
    SUB = GL["sub_gamma"]
    out = {"r": r}
    oi, z1, z2 = draw(c, r, nz.SEED0)                                  # NZ1 / HC1 stream
    sk, vt, gN = mock_b(c, star, L1, L2, oi, pool, z1, z2)
    out["NN"] = (sk, vt)
    out["NN_g"] = fits(vt, gN, SUB, FOOT, 10_000 + r)
    xr = np.random.default_rng(20_000 + r)                              # HC1's added-velocity stream
    g3 = xr.standard_normal((n, 3)); uu = xr.random(n)
    if r < R_CT:
        sel = GL["top"].astype(float)
        sk2, vt2, _ = mock_b(c, star, L1, L2, oi, pool, z1, z2, xE=0.15 * g3[:, 0] * sel, xN=0.15 * g3[:, 1] * sel)
        out["CT"] = (sk2, vt2)
    if r < max(R_BL, R_B6):
        out["BL"], out["BL_g"] = {}, {}
        for f in FOOT:
            b = law_boost(c, pool, oi, f)
            sk2, vt2, gN2 = mock_b(c, star, L1, L2, oi, pool, z1, z2, boost=b)
            if r < R_BL:
                out["BL"][f] = (sk2, vt2)
            out["BL_g"][f] = fits(vt2, gN2, {**SUB, "V1": GL["v1"]}, (f,), 11_000 + r)[f]
    if r < R_B6:
        # companion reading for the ladder: HC1's best H8 setting (0.10 km/s per axis on a random 50 %)
        sel = (uu < 0.5).astype(float)
        sk2, vt2, gN2 = mock_b(c, star, L1, L2, oi, pool, z1, z2, xE=0.10 * g3[:, 0] * sel, xN=0.10 * g3[:, 1] * sel)
        out["B6c_V0"] = fits(vt2, gN2, {"V0": np.ones(n, bool), "V1": GL["v1"]}, FOOT, 12_000 + r)
        out["B6n_V0"] = fits(vt, gN, {"V1": GL["v1"]}, FOOT, 13_000 + r)
        # V3 rung: its own pairs and stars, own stream
        c3, s3 = GL["c3"], GL["star3"]
        n3 = len(c3["sep_kAU"])
        oi3, a1, a2 = draw(c3, r, nz.SEED0 + 7000)
        x3 = np.random.default_rng(27_000 + r)
        h3 = x3.standard_normal((n3, 3)); u3 = x3.random(n3)
        sel3 = (u3 < 0.5).astype(float)
        m3 = {"V3": np.ones(n3, bool)}
        sk3, vt3, gN3 = mock_b(c3, s3, GL["L31"], GL["L32"], oi3, pool, a1, a2, xE=0.10 * h3[:, 0] * sel3, xN=0.10 * h3[:, 1] * sel3)
        out["B6c_V3"] = fits(vt3, gN3, m3, FOOT, 14_000 + r)
        sk3, vt3, gN3 = mock_b(c3, s3, GL["L31"], GL["L32"], oi3, pool, a1, a2)
        out["B6n_V3"] = fits(vt3, gN3, m3, FOOT, 15_000 + r)
        out["B6b_V3"] = {}
        for f in FOOT:
            b3 = law_boost(c3, pool, oi3, f)
            sk3, vt3, gN3 = mock_b(c3, s3, GL["L31"], GL["L32"], oi3, pool, a1, a2, boost=b3)
            out["B6b_V3"][f] = fits(vt3, gN3, m3, (f,), 16_000 + r)[f]
    return out


# ---------------------------------------------------------------- data-side estimators
def rb_sub(sk, vt, m):
    """DP8's registered r_b on the masked pairs; bins with < NMIN pairs dropped (nan)."""
    s_, v_ = sk[m], vt[m]
    cnt = np.array([np.sum((s_ >= lo) & (s_ < hi) & (v_ < wbp.VTCAP)) for lo, hi in zip(EDGES[:-1], EDGES[1:])])
    rb, sg = np.full(7, np.nan), np.full(7, np.nan)
    if np.all(cnt >= NMIN):
        rows = dp8.sepbins_data(s_, v_, GL["skm"], GL["vt1"])
        return np.array([x["ratio"] for x in rows]), np.array([x["sig_med"] for x in rows]), cnt
    for i, (lo, hi) in enumerate(zip(EDGES[:-1], EDGES[1:])):
        if cnt[i] >= NMIN:
            x = dp8.sepbins_data(s_, v_, GL["skm"], GL["vt1"], edges=[lo, hi])[0]
            rb[i], sg[i] = x["ratio"], x["sig_med"]
    return rb, sg, cnt


def wmean(v, sg):
    ok = np.isfinite(v) & np.isfinite(sg)
    w = 1 / sg[ok] ** 2
    return float(np.sum(v[ok] * w) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))


def law_rb(m, foot):
    """ARA5 catalogue-pair route: bare law's predicted r_b per bin on the masked pairs (noiseless excess over Newton)."""
    geo, vb = GL["geo"], GL["vb"][foot]
    mm = m[geo["idx"]]
    v0 = geo["vN"]; v1 = v0 * vb; sk = geo["sk_rep"]
    out = np.full(7, np.nan)
    for i, (lo, hi) in enumerate(zip(EDGES[:-1], EDGES[1:])):
        b = mm & (sk >= lo) & (sk < hi)
        if b.sum() == 0:
            continue
        out[i] = np.median(v1[b & (v1 < wbp.VTCAP)]) / np.median(v0[b & (v0 < wbp.VTCAP)]) - 1
    return out


def perm_job(args):
    kind, k, seed = args
    rng = np.random.default_rng(seed)
    a_idx, q_idx = GL["a_idx"], GL["q_idx"]
    res = []
    for _ in range(k):
        if kind == "Q":
            Rv = GL["Rv"].copy()
            for t in range(3):
                ii = np.where(a_idx == t)[0]
                Rv[ii] = Rv[rng.permutation(ii)]
            qq = (Rv > GL["qe"][0]).astype(int) + (Rv > GL["qe"][1]).astype(int)
            aa = a_idx
        else:
            gv = GL["gN"].copy()
            for t in range(3):
                ii = np.where(q_idx == t)[0]
                gv[ii] = gv[rng.permutation(ii)]
            aa = 2 - ((gv > GL["ge"][0]).astype(int) + (gv > GL["ge"][1]).astype(int))
            qq = q_idx
        res.append(cells_fit(aa, qq, R_PERM)[:2])
    return res


def cells_fit(aa, qq, Rn, data=None):
    """9 cells -> weighted fit; returns b_A, b_Q, sig_A, sig_Q, chi2, cells"""
    sd, vd = (GL["s_d"], GL["vt_d"]) if data is None else data
    D, E, A, Q, cells = [], [], [], [], []
    for a in range(3):
        for q in range(3):
            m = (aa == a) & (qq == q)
            rb, sg, cnt = rb_sub(sd, vd, m)
            mw, me = wmean(rb, sg)
            pw = []
            for (skm_, vtm_) in GL["NN"][:Rn]:
                pr = hc.rb_fast(skm_, vtm_, m)
                ok = np.isfinite(rb) & np.isfinite(sg)
                pw.append(float(np.sum(pr[ok] / sg[ok] ** 2) / np.sum(1 / sg[ok] ** 2)))
            pm, mc = float(np.mean(pw)), float(np.std(pw, ddof=1) / math.sqrt(len(pw)))
            D.append(mw - pm); E.append(math.hypot(me, mc)); A.append(a); Q.append(q)
            cells.append(dict(a=a, q=q, n=int(m.sum()), rb=rb, sg=sg, cnt=cnt, meas=mw, err=me, nn=pm, nn_mc=mc))
    bA, bQ, sA, sQ, chi2 = wls(np.array(D), np.array(E), np.array(A), np.array(Q))
    return bA, bQ, sA, sQ, chi2, cells


def wls(D, E, A, Q):
    X = np.vstack([np.ones_like(A, float), A, Q]).T
    W = 1 / E ** 2
    C = np.linalg.inv(X.T @ (X * W[:, None]))
    beta = C @ (X.T @ (W * D))
    chi2 = float(np.sum(W * (D - X @ beta) ** 2))
    return float(beta[1]), float(beta[2]), float(math.sqrt(C[1, 1])), float(math.sqrt(C[2, 2])), chi2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nproc", type=int, default=3)
    ap.add_argument("--nperm", type=int, default=500)
    a = ap.parse_args()
    os.makedirs(SCR, exist_ok=True)
    t0 = time.time()
    S = np.load(os.path.join(EXT, "stage_A.npz"))
    S = {k: S[k] for k in S.files}
    o = np.argsort(S["source_id"], kind="stable")
    cz = np.load(os.path.join(EXT, "stage_G_corr_primary.npz"))
    c, star, meta = hc.load_pairs(CAT, S, o, cz)
    c3, star3, meta3 = hc.load_pairs(RUNG, S, o, cz)
    del S
    n = meta["n"]
    rch = np.array([float(r["R_chance"]) for r in csv.DictReader(open(CAT))])
    s_d, vt_d = dp8.read_catalogue(CAT)
    gN_d, vt_i, _ = wbp.ingest_csv(CAT)
    Rv = np.fmax(star["ruwe1"], star["ruwe2"])
    qe = np.quantile(Rv, [1 / 3, 2 / 3]); ge = np.quantile(gN_d, [1 / 3, 2 / 3])
    q_idx = (Rv > qe[0]).astype(int) + (Rv > qe[1]).astype(int)
    a_idx = 2 - ((gN_d > ge[0]).astype(int) + (gN_d > ge[1]).astype(int))
    # HC1's H1 over-luminosity flag (lines copied from hc1_run.main, unchanged)
    MG = {t: star["phot_g_mean_mag" + t] + 5 * np.log10(star["parallax" + t] / 100.0) for t in "12"}
    col = {t: star["bp_rp" + t] for t in "12"}
    allc = np.concatenate([col["1"], col["2"]]); allm = np.concatenate([MG["1"], MG["2"]])
    ok = np.isfinite(allc) & np.isfinite(allm)
    edges = np.round(np.arange(-0.5, 5.0001, 0.1), 3)
    cen, med = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        mm = ok & (allc >= lo) & (allc < hi)
        if mm.sum() >= 20:
            cen.append(0.5 * (lo + hi)); med.append(float(np.median(allm[mm])))
    cen, med = np.array(cen), np.array(med)
    flag, elig = {}, np.ones(n, bool)
    for t in "12":
        inr = np.isfinite(col[t]) & (col[t] >= cen[0]) & (col[t] <= cen[-1]) & np.isfinite(MG[t])
        elig &= inr
        ridge = np.interp(np.where(inr, col[t], cen[0]), cen, med)
        flag[t] = inr & (MG[t] < ridge - 0.35)
    h1B = elig & ~(flag["1"] | flag["2"])
    sub_gamma = {"all": np.ones(n, bool), "t1": q_idx == 0, "strict": (q_idx == 0) & h1B, "t3": q_idx == 2}
    print(f"[inputs] {n} pairs; rung {meta3['n']} (found once {meta3['found_once']}); RUWE edges {qe}; gN edges / a0_can {ge / wbp.A0_CAN}; "
          f"V1 {int(np.sum(rch < 0.001))}; H1 not-flagged {int(h1B.sum())}; strict {int(sub_gamma['strict'].sum())}", flush=True)
    # machinery
    _, skm, vt1 = dp8.model_population()
    hc.GL["mmed"] = [float(np.median(vt1[(skm >= lo) & (skm < hi) & (vt1 < wbp.VTCAP)])) for lo, hi in zip(dp8.EDGES[:-1], dp8.EDGES[1:])]
    nz.GL["skm"], nz.GL["vt1"] = skm, vt1
    nz.GL["mod"] = nz.build_models()
    pool = hc.orbit_pool_vz(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
    for f in FOOT:
        A5["solver_m1"](f)
    geo = A5["cat_geometry"](CAT, A5["G4"], A5["MS4"], wbp.AU)
    vb = {f: A5["vboost"]("M1_ArmA", f, geo["r3"], geo["Mt"], geo["M1"], geo["M2"], geo["mu"]) for f in FOOT}
    GL.update(c=c, star=star, pool=pool, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"), c3=c3, star3=star3,
              L31=nz.chol(star3, "1"), L32=nz.chol(star3, "2"), sub_gamma=sub_gamma, top=q_idx == 2, v1=rch < 0.001,
              skm=skm, vt1=vt1, geo=geo, vb=vb, s_d=s_d, vt_d=vt_d, gN=gN_d, Rv=Rv, qe=qe, ge=ge, a_idx=a_idx, q_idx=q_idx)
    # K4 identity
    oi, z1, z2 = draw(c, 0, nz.SEED0)
    A_ = hc.mock_obs(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2)
    B_ = mock_b(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2)
    K4 = bool(all(np.array_equal(x, y) for x, y in zip(A_[:3], B_)))
    # data gammas
    dgam = {f: {k: nz.gfit(vt_i, gN_d, m, f, np.random.default_rng(1)) for k, m in sub_gamma.items()} for f in FOOT}
    gl3, vt3i, _ = wbp.ingest_csv(RUNG)
    dgam_lad = {f: dict(V0=nz.gfit(vt_i, gN_d, np.ones(n, bool), f, np.random.default_rng(1)),
                        V1=nz.gfit(vt_i, gN_d, rch < 0.001, f, np.random.default_rng(1)),
                        V3=nz.gfit(vt3i, gl3, np.ones(len(gl3), bool), f, np.random.default_rng(1))) for f in FOOT}
    print(f"[data gamma] {dgam} ladder {dgam_lad}; K4 {K4} ({time.time() - t0:.0f} s)", flush=True)
    # mocks
    ctx = mp.get_context("fork")
    res = []
    with ctx.Pool(a.nproc) as Pp:
        for i, x in enumerate(Pp.imap(job, range(R_NN))):
            res.append(x)
            if (i + 1) % 8 == 0:
                print(f"  realisation {i + 1}/{R_NN} ({time.time() - t0:.0f} s)", flush=True)
    GL["NN"] = [x["NN"] for x in res]
    # twins (single mocks), computed in the parent
    tw = {}
    oi, z1, z2 = draw(c, 9001, nz.SEED0)
    tw["T1"] = mock_b(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2, boost=law_boost(c, pool, oi, "canonical"))[:2]
    oi, z1, z2 = draw(c, 9002, nz.SEED0)
    tw["T2m"] = mock_b(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2, boost=np.where(q_idx == 2, 1.10, 1.0))[:2]
    oi, z1, z2 = draw(c, 9003, nz.SEED0)
    g3 = np.random.default_rng(nz.SEED0 + 19003).standard_normal((n, 3)); sel = (q_idx == 2).astype(float)
    tw["T2"] = mock_b(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2, xE=0.15 * g3[:, 0] * sel, xN=0.15 * g3[:, 1] * sel)[:2]
    twin_fits = {k: cells_fit(a_idx, q_idx, R_NN, data=v) for k, v in tw.items()}
    # main B1 fit
    B1 = cells_fit(a_idx, q_idx, R_NN)
    print(f"[B1] bA {B1[0]:+.4f} +- {B1[2]:.4f}; bQ {B1[1]:+.4f} +- {B1[3]:.4f}; chi2 {B1[4]:.2f}; twins " +
          "; ".join(f"{k}: bA {v[0]:+.4f}+-{v[2]:.4f} bQ {v[1]:+.4f}+-{v[3]:.4f}" for k, v in twin_fits.items()) + f" ({time.time() - t0:.0f} s)", flush=True)
    B1_16 = cells_fit(a_idx, q_idx, R_PERM)
    # B4 permutations
    perms = {}
    for kind, seed in (("Q", 1001), ("A", 2002)):
        chunks = [a.nperm // 10] * 10
        rng = np.random.default_rng(seed)
        seeds = rng.integers(0, 2 ** 31, len(chunks))
        with ctx.Pool(a.nproc) as Pp:
            rr = Pp.map(perm_job, [(kind, k, int(s)) for k, s in zip(chunks, seeds)])
        perms[kind] = [x for ch in rr for x in ch]
        print(f"[B4] null {kind}: {len(perms[kind])} permutations ({time.time() - t0:.0f} s)", flush=True)
    # B5 correlations and matched comparison
    from scipy.stats import spearmanr
    Mt = c["M1_msun"] + c["M2_msun"]
    Gf = np.fmax(star["phot_g_mean_mag1"], star["phot_g_mean_mag2"])
    colr = np.fmax(star["bp_rp1"], star["bp_rp2"])
    corr = {}
    for nm, x in (("Mtot", Mt), ("G_fainter", Gf), ("bp_rp_redder", colr), ("d_pc", c["d_pc"]), ("s_kAU", c["sep_kAU"]), ("gN", gN_d)):
        okk = np.isfinite(x)
        r_, p_ = spearmanr(Rv[okk], x[okk])
        corr[nm] = (float(r_), float(p_), int(okk.sum()))
    def qcell(x):
        qq = np.quantile(x, [0.25, 0.5, 0.75])
        return np.searchsorted(qq, x, "right")
    cell = qcell(np.log10(c["sep_kAU"])) * 4 + qcell(np.log10(Mt))
    matched = []
    for seed in range(7, 17):
        rr = np.random.default_rng(seed)
        mB, mT = np.zeros(n, bool), np.zeros(n, bool)
        for k in range(16):
            iB = np.where((cell == k) & (q_idx == 0))[0]; iT = np.where((cell == k) & (q_idx == 2))[0]
            m_ = min(len(iB), len(iT))
            if m_ == 0:
                continue
            mB[rr.choice(iB, m_, replace=False)] = True; mT[rr.choice(iT, m_, replace=False)] = True
        row = {}
        for nm, m in (("bottom", mB), ("top", mT)):
            rb, sg, cnt = rb_sub(s_d, vt_d, m)
            mw, me = wmean(rb, sg)
            okb = np.isfinite(rb)
            pw = [float(np.sum(hc.rb_fast(x[0], x[1], m)[okb] / sg[okb] ** 2) / np.sum(1 / sg[okb] ** 2)) for x in GL["NN"]]
            row[nm] = dict(n=int(m.sum()), meas=mw, err=me, nn=float(np.mean(pw)), nn_mc=float(np.std(pw, ddof=1) / 8),
                           med_log_gN=float(np.median(np.log10(gN_d[m] / wbp.A0_CAN))), med_s=float(np.median(c["sep_kAU"][m])),
                           med_Mt=float(np.median(Mt[m])))
        matched.append(row)
    # bare-law catalogue-route predictions per cell / subset
    law = {}
    def law_cells(f, cells):
        outc = []
        for cl in cells:
            m = (a_idx == cl["a"]) & (q_idx == cl["q"])
            lr = law_rb(m, f)
            okb = np.isfinite(cl["rb"]) & np.isfinite(cl["sg"])
            outc.append(float(np.sum(lr[okb] / cl["sg"][okb] ** 2) / np.sum(1 / cl["sg"][okb] ** 2)))
        return outc
    for f in FOOT:
        law[f] = dict(cells=law_cells(f, B1[5]), full=law_rb(np.ones(n, bool), f).tolist(),
                      sub={k: law_rb(m, f).tolist() for k, m in sub_gamma.items()})
    # K1 / K2 and the per-subset tables (B2 / B3)
    full = rb_sub(s_d, vt_d, np.ones(n, bool))
    reg = dp8.sepbins_data(s_d, vt_d, skm, vt1)
    K1 = bool(all(abs(round(x, 4) - y) < 5e-5 for x, y in zip(full[0], nz.REG_RB)))
    K2a = bool(np.array_equal(full[0], [x["ratio"] for x in reg]) and np.array_equal(full[1], [x["sig_med"] for x in reg]))
    a5 = json.load(open(os.path.join(ROOT, "closure_2026_12_03/ARA5_dr4_shape_test/ara5.json")))
    K2b = {f: float(np.max(np.abs(np.array(law[f]["full"]) - np.array(a5["rb"][f]["M1_ArmA"]["rb"])))) for f in FOOT}
    def predw(arrs, m, rb, sg):
        okb = np.isfinite(rb) & np.isfinite(sg)
        bins = np.array([hc.rb_fast(x[0], x[1], m) for x in arrs])
        w = [float(np.sum(b[okb] / sg[okb] ** 2) / np.sum(1 / sg[okb] ** 2)) for b in bins]
        return dict(w=float(np.mean(w)), w_mc=float(np.std(w, ddof=1) / math.sqrt(len(w))), bins=np.nanmean(bins, 0).tolist(),
                    bins_mc=(np.nanstd(bins, 0, ddof=1) / math.sqrt(len(bins))).tolist())
    BLarr = {f: [x["BL"][f] for x in res if "BL" in x and f in x["BL"]] for f in FOOT}
    CTarr = [x["CT"] for x in res if "CT" in x]
    subs = {}
    for k, m0 in sub_gamma.items():
        rows = {}
        for lab, m in [("all", m0)] + [(f"acc{t}", m0 & (a_idx == t)) for t in range(3)]:
            rb, sg, cnt = rb_sub(s_d, vt_d, m)
            mw, me = wmean(rb, sg)
            okb = np.isfinite(rb) & np.isfinite(sg)
            lw = {f: law_rb(m, f) for f in FOOT}
            rows[lab] = dict(n=int(m.sum()), rb=rb.tolist(), sg=sg.tolist(), cnt=cnt.tolist(), meas=mw, err=me, NN=predw(GL["NN"], m, rb, sg),
                             BLn={f: predw(BLarr[f], m, rb, sg) for f in FOOT},
                             law={f: dict(bins=lw[f].tolist(), w=float(np.sum(lw[f][okb] / sg[okb] ** 2) / np.sum(1 / sg[okb] ** 2))) for f in FOOT})
        subs[k] = rows
    cellx = []
    for cl in B1[5]:
        m = (a_idx == cl["a"]) & (q_idx == cl["q"])
        cellx.append(dict(BLn={f: predw(BLarr[f], m, cl["rb"], cl["sg"]) for f in FOOT}, CT=predw(CTarr, m, cl["rb"], cl["sg"])))
    print(f"[checks] K1 {K1}; K2a {K2a}; K2b max diff {K2b}; K4 {K4}", flush=True)
    raw = dict(K1=K1, K2a=K2a, K2b=K2b, subs=subs, cellx=cellx, meta=dict(n=n, qe=qe.tolist(), ge=ge.tolist(), n_v1=int(np.sum(rch < 0.001)), n_v3=meta3["n"], h1B=int(h1B.sum()),
                         n_sub={k: int(v.sum()) for k, v in sub_gamma.items()}, rung_found_once=meta3["found_once"], R=R_NN),
               K4=K4, dgam=dgam, dgam_lad=dgam_lad, B1=B1, B1_16=B1_16, twin_fits=twin_fits, perms=perms, corr=corr, matched=matched,
               law=law, res=res, a_idx=a_idx, q_idx=q_idx, sub_gamma=sub_gamma, wall=time.time() - t0)
    pickle.dump(raw, open(os.path.join(SCR, "bt1_raw_smoke.pkl" if SMOKE else "bt1_raw.pkl"), "wb"))
    print(f"[done] raw -> bt1_raw.pkl ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
