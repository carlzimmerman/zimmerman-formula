#!/usr/bin/env python3
"""DR4HC1: hidden-companion diagnostics of the DR4 wide-binary excess (criteria FROZEN_CRITERIA.md in this folder, committed alone
first). Imports DR4NZ1's machinery unchanged (nz1_run.py: DP8's registered r_b, the frozen pipeline's gamma fit, the Newton + noise
mock on the catalogue's own pairs). Read-only on every input; writes hc1_results.json / .out here, scratch under
real_research/data/widebinaries/dr4_extract_bulk/hc1/.
POST HOC, information only; statistical errors only; no registered label changes. kappa = 1/2 FITTED; footings never pooled;
adopts nothing. Nothing here says the data confirm, support or rule out a theory of gravity.
  nice -n 10 python3 -B hc1_run.py [--R 64] [--R8 32] [--nproc 3]
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, json, math, os, time
import multiprocessing as mp
import numpy as np
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4NZ1_noise_inflation"))
import nz1_run as nz  # noqa: E402  (read-only import; disables sockets)

wbp, dp8 = nz.wbp, nz.dp8
G, MSUN, KAU = nz.G, nz.MSUN, nz.KAU
FOOT = ("canonical", "alt")
REL = nz.REL
CAT = nz.CAT
RUNG = os.path.join(REL, "nss_off_rung_dr4.csv")
EXT = nz.EXT
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/hc1")
MSPLIT = nz.MSPLIT
REG_RB = nz.REG_RB
SIG8 = [0.05, 0.10, 0.15, 0.20, 0.30]
F8 = [0.2, 0.5, 1.0]
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


# ------------------------------------------------------------------ inputs (nz.load_inputs generalised: any pair file, extra columns)
def load_pairs(path, S, sid_sorted_idx, cz):
    rows = list(csv.DictReader(open(path)))
    c = {k: np.array([float(r[k]) for r in rows]) for k in ("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc", "pa_deg")}
    c["sid1"] = np.array([int(r["source_id1"]) for r in rows]); c["sid2"] = np.array([int(r["source_id2"]) for r in rows])
    sid, o = S["source_id"], sid_sorted_idx
    ss = sid[o]
    def rows_of(x):
        lo, hi = np.searchsorted(ss, x, "left"), np.searchsorted(ss, x, "right")
        return o[np.minimum(lo, len(ss) - 1)], hi - lo
    k1, n1 = rows_of(c["sid1"]); k2, n2 = rows_of(c["sid2"])
    cs = cz["source_id"]; co = np.argsort(cs); css = cs[co]
    def crow(x):
        j = np.minimum(np.searchsorted(css, x), len(css) - 1)
        return co[j], css[j] == x
    j1, f1 = crow(c["sid1"]); j2, f2 = crow(c["sid2"])
    star = {}
    for t, k, j, f in (("1", k1, j1, f1), ("2", k2, j2, f2)):
        for fld in ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "pmra", "pmdec",
                    "radial_velocity", "radial_velocity_error", "bp_rp", "ruwe", "ipd_frac_multi_peak"):
            star[fld + t] = np.asarray(S[fld][k], float)
        star["r_pa" + t] = np.where(f, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(f, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
    meta = dict(n=len(rows), found_once=bool(np.all(n1 == 1) and np.all(n2 == 1)), n_missing=int(np.sum(n1 == 0) + np.sum(n2 == 0)),
                n_dup=int(np.sum(n1 > 1) + np.sum(n2 > 1)), corr_missing=int(np.sum(~f1) + np.sum(~f2)))
    return c, star, meta


def orbit_pool_vz(n, rng):
    """nz.orbit_pool with the same rng calls, also returning the line-of-sight velocity component (vtilde units)."""
    e = np.sqrt(rng.uniform(0, 1, n))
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
    Pm = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Qm = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * Pm + yo * Qm
    v3 = vxo * Pm + vyo * Qm
    u = np.hypot(r3[0], r3[1])
    o = np.argsort(u); u = u[o]
    vx, vy, vz = v3[0][o] * np.sqrt(u), v3[1][o] * np.sqrt(u), v3[2][o] * np.sqrt(u)
    phi = np.arctan2(r3[1], r3[0])[o]
    zl = r3[2][o]
    W = np.concatenate([[0.0], np.cumsum(u ** 0.6)])
    return dict(u=u, vx=vx, vy=vy, vz=vz, phi=phi, zl=zl, W=W)


def mock_obs(c, star, L1, L2, oi, pool, z1, z2, xE=None, xN=None):
    """nz.mock_observables, variant f1.0 (no perspective, no mass scatter), plus an optional added relative velocity (km/s)."""
    s, d = c["sep_kAU"], c["d_pc"]
    Mt_true = c["M1_msun"] + c["M2_msun"]
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale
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
    return sk, vt, gN, vscale


GL = {}


def rb_fast(sk, vt, m):
    """DP8's ratio (median(data vtilde) / median(model vtilde) - 1 per bin) without the bootstrap (mocks need the ratio only)."""
    out = np.empty(7)
    for i, (lo, hi) in enumerate(zip(dp8.EDGES[:-1], dp8.EDGES[1:])):
        md = m & (sk >= lo) & (sk < hi) & (vt < wbp.VTCAP)
        out[i] = np.median(vt[md]) / GL["mmed"][i] - 1 if md.any() else np.nan
    return out


def realisation(r):
    c, star, pool = GL["c"], GL["star"], GL["pool"]
    n = len(c["sep_kAU"])
    rng = np.random.default_rng(nz.SEED0 + r)                     # NZ1's stream: orbits, then z1, z2, zm
    oi = nz.draw_orbits(pool, c["sep_kAU"], rng)
    z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
    rng.standard_normal((2, n))
    out = {"rb": {}, "gamma": {}, "h8": {}, "t2": {}}
    sk, vt, gN, vscale = mock_obs(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2)
    for sn, m in GL["subsets"].items():
        out["rb"][sn] = rb_fast(sk, vt, m).tolist()
    frng = np.random.default_rng(10_000 + r)
    for f in FOOT:
        out["gamma"][f] = {sn: nz.gfit(vt, gN, GL["subsets"][sn], f, frng)[0] for sn in GL["gamma_subsets"]}
    # H6: line-of-sight relative velocity from the same orbit draws, plus RV noise
    rv = GL["rv"]
    vz = pool["vz"][oi] * vscale
    zr = np.random.default_rng(30_000 + r).standard_normal(n)
    zp = (vz[rv["m"]] + rv["e"] * zr[rv["m"]]) / rv["e"]
    out["h6"] = {}
    for h in ("low", "high"):
        q = zp[rv[h]]
        out["h6"][h] = dict(width=float(1.4826 * np.median(np.abs(q - np.median(q)))), f3=float(np.mean(np.abs(q) > 3)))
    # H8 and T2: added isotropic velocity (common random numbers across the grid)
    xr = np.random.default_rng(20_000 + r)
    g3 = xr.standard_normal((n, 3))
    uu = xr.random(n)
    if r < GL["R8"]:
        for sg in SIG8:
            for ff in F8:
                sel = (uu < ff).astype(float)
                sk2, vt2, gN2, _ = mock_obs(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2, sg * g3[:, 0] * sel, sg * g3[:, 1] * sel)
                key = f"{sg}|{ff}"
                out["h8"][key] = {sn: rb_fast(sk2, vt2, GL["subsets"][sn]).tolist() for sn in ("all", "mass_low", "mass_high", "eta_t1", "eta_t2", "eta_t3")}
                out["h8"][key]["gamma"] = {f: nz.gfit(vt2, gN2, GL["subsets"]["all"], f, np.random.default_rng(40_000 + r))[0] for f in FOOT}
    sel = GL["subsets"]["h1_A"].astype(float)
    sk2, vt2, _, _ = mock_obs(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2, 0.2 * g3[:, 0] * sel, 0.2 * g3[:, 1] * sel)
    out["t2"] = {sn: rb_fast(sk2, vt2, GL["subsets"][sn]).tolist() for sn in ("h1_A", "h1_B")}
    # H4 extra pairs: own mock, own stream
    c4, s4 = GL["c4"], GL["star4"]
    n4 = len(c4["sep_kAU"])
    rng4 = np.random.default_rng(nz.SEED0 + 5000 + r)
    oi4 = nz.draw_orbits(pool, c4["sep_kAU"], rng4)
    a1, a2 = rng4.standard_normal((n4, 3)), rng4.standard_normal((n4, 3))
    sk4, vt4, gN4, _ = mock_obs(c4, s4, GL["L41"], GL["L42"], oi4, pool, a1, a2)
    m4 = np.ones(n4, bool)
    out["h4"] = dict(rb=rb_fast(sk4, vt4, m4).tolist(), rb_listed=rb_fast(sk4, vt4, GL["h4_listed"]).tolist(),
                     gamma={f: nz.gfit(vt4, gN4, m4, f, frng)[0] for f in FOOT})
    return out


def wmean(a, sig):
    w = 1 / np.asarray(sig) ** 2
    a = np.asarray(a)
    ok = np.isfinite(a) & np.isfinite(w)
    if not ok.any():
        return float("nan"), float("nan")
    return float(np.sum(a[ok] * w[ok]) / np.sum(w[ok])), float(1 / math.sqrt(np.sum(w[ok])))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=int, default=64)
    ap.add_argument("--R8", type=int, default=32)
    ap.add_argument("--nproc", type=int, default=3)
    a = ap.parse_args()
    os.makedirs(SCR, exist_ok=True)
    t0 = time.time()
    S = np.load(os.path.join(EXT, "stage_A.npz"))
    S = {k: S[k] for k in S.files}
    o = np.argsort(S["source_id"], kind="stable")
    cz = np.load(os.path.join(EXT, "stage_G_corr_primary.npz"))
    c, star, meta = load_pairs(CAT, S, o, cz)
    cr, starr, metar = load_pairs(RUNG, S, o, cz)
    del S
    n = meta["n"]
    catkeys = set(zip(c["sid1"].tolist(), c["sid2"].tolist()))
    ex = np.array([(x, y) not in catkeys for x, y in zip(cr["sid1"].tolist(), cr["sid2"].tolist())])
    c4 = {k: v[ex] for k, v in cr.items()}; star4 = {k: v[ex] for k, v in starr.items()}
    # information (departure from the brief's expected 493): which H4 pairs have a component in any multiple-star id file
    import glob
    from astropy.io import fits
    nssid = set()
    for f in sorted(glob.glob(os.path.join(EXT, "nss_ids", "*.fits"))):
        dd = fits.getdata(f)
        for nm in dd.columns.names:
            if "source_id" in nm.lower():
                nssid |= set(int(x) for x in dd[nm])
    h4_listed = np.array([(x in nssid) or (y in nssid) for x, y in zip(c4["sid1"].tolist(), c4["sid2"].tolist())])
    cat_listed = int(sum((x in nssid) or (y in nssid) for x, y in zip(c["sid1"].tolist(), c["sid2"].tolist())))
    cat_missing_from_rung = int(sum((x, y) not in set(zip(cr["sid1"].tolist(), cr["sid2"].tolist())) for x, y in zip(c["sid1"].tolist(), c["sid2"].tolist())))
    P(f"[H4 info] extra pairs {int(ex.sum())} (brief expected 493 = 7909 - 7416; {cat_missing_from_rung} catalogue pairs are absent from the rung); "
      f"extra pairs with a component in an nss_ids file {int(h4_listed.sum())}; catalogue pairs with one {cat_listed}")
    P(f"[inputs] catalogue {n} pairs; K2 every star found exactly once: {meta['found_once']} (missing {meta['n_missing']}, duplicate {meta['n_dup']}); "
      f"corr missing {meta['corr_missing']}; NSS-off rung {metar['n']} pairs, extra (H4) {int(ex.sum())}, rung stars found once {metar['found_once']}, "
      f"H4 stars without corr (set 0): {int(np.sum(~np.isin(c4['sid1'], cz['source_id'])) + np.sum(~np.isin(c4['sid2'], cz['source_id'])))}")
    # ---------------- splits
    Mt = c["M1_msun"] + c["M2_msun"]
    Gf = np.maximum(star["phot_g_mean_mag1"], star["phot_g_mean_mag2"])
    # H1 ridge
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
    h1A = elig & (flag["1"] | flag["2"]); h1B = elig & ~(flag["1"] | flag["2"])
    # H2
    ru1, ru2 = star["ruwe1"], star["ruwe2"]
    rnull = ~np.isfinite(ru1) | ~np.isfinite(ru2)
    rmax = np.where(rnull, np.nan, np.fmax(ru1, ru2))
    q1, q2 = np.nanquantile(rmax, [1 / 3, 2 / 3])
    # H3
    ip1, ip2 = star["ipd_frac_multi_peak1"], star["ipd_frac_multi_peak2"]
    inull = ~np.isfinite(ip1) | ~np.isfinite(ip2)
    # eta (NZ1 D1)
    sdmu = np.sqrt(0.5 * (star["pmra_error1"] ** 2 + star["pmra_error2"] ** 2 + star["pmdec_error1"] ** 2 + star["pmdec_error2"] ** 2))
    eta = 4.74047 * sdmu * c["d_pc"] / 1000 / (np.sqrt(G * Mt * MSUN / (c["sep_kAU"] * KAU)) / 1e3)
    e1, e2 = np.quantile(eta, [1 / 3, 2 / 3])
    low, high = Mt < MSPLIT, Mt >= MSPLIT
    subsets = {"all": np.ones(n, bool), "mass_low": low, "mass_high": high,
               "eta_t1": eta <= e1, "eta_t2": (eta > e1) & (eta <= e2), "eta_t3": eta > e2,
               "h1_A": h1A, "h1_B": h1B,
               "h2_null": rnull, "h2_t1": ~rnull & (rmax <= q1), "h2_t2": ~rnull & (rmax > q1) & (rmax <= q2), "h2_t3": ~rnull & (rmax > q2),
               "h3_A": ~inull & ((ip1 >= 1) | (ip2 >= 1)), "h3_B": ~inull & (ip1 == 0) & (ip2 == 0), "h3_null": inull,
               "h5_A": c["d_pc"] > np.median(c["d_pc"]), "h5_B": c["d_pc"] <= np.median(c["d_pc"]),
               "h7b_bothM": low & (col["1"] >= 1.8) & (col["2"] >= 1.8), "h7b_notbothM": low & ~((col["1"] >= 1.8) & (col["2"] >= 1.8))}
    # H7 matched samples
    ls = np.log10(c["sep_kAU"])
    def qcell(x):
        qq = np.quantile(x, [0.25, 0.5, 0.75])
        return np.searchsorted(qq, x, "right")
    cell = qcell(ls) * 16 + qcell(c["d_pc"]) * 4 + qcell(Gf)
    h7_occ = []
    for seed in range(7, 17):
        rr = np.random.default_rng(seed)
        mL, mH = np.zeros(n, bool), np.zeros(n, bool)
        for k in range(64):
            iL = np.where((cell == k) & low)[0]; iH = np.where((cell == k) & high)[0]
            m_ = min(len(iL), len(iH))
            if m_ == 0:
                continue
            mL[rr.choice(iL, m_, replace=False)] = True; mH[rr.choice(iH, m_, replace=False)] = True
        subsets[f"h7_low_s{seed}"], subsets[f"h7_high_s{seed}"] = mL, mH
        if seed == 7:
            h7_occ = [[int(np.sum((cell == k) & low)), int(np.sum((cell == k) & high))] for k in range(64)]
    # T1 shuffles
    eidx = np.where(elig)[0]
    for seed in range(11, 31):
        fl = np.random.default_rng(seed).permutation(h1A[eidx])
        A_, B_ = np.zeros(n, bool), np.zeros(n, bool)
        A_[eidx[fl]] = True; B_[eidx[~fl]] = True
        subsets[f"t1_A_s{seed}"], subsets[f"t1_B_s{seed}"] = A_, B_
    gamma_subsets = ["all", "mass_low", "mass_high", "h1_A", "h1_B", "h2_null", "h2_t1", "h2_t2", "h2_t3", "h3_A", "h3_B", "h3_null",
                     "h5_A", "h5_B", "h7_low_s7", "h7_high_s7", "h7b_bothM", "h7b_notbothM"]
    gamma_subsets = [s for s in gamma_subsets if subsets[s].sum() >= 50]
    P(f"[splits] ridge bins {len(cen)} ({cen[0]:.2f}..{cen[-1]:.2f}); H1 eligible {int(elig.sum())}, excluded {int((~elig).sum())}; "
      f"RUWE terciles {q1:.4f} {q2:.4f}, max RUWE {np.nanmax(rmax):.4f}; ipd max {np.nanmax(np.fmax(ip1, ip2))}; "
      + ", ".join(f"{k} {int(v.sum())}" for k, v in subsets.items() if not k.startswith("t1_") and not (k.startswith("h7_") and not k.endswith("s7"))))
    # ---------------- machinery
    _, skm, vt1 = dp8.model_population()
    GL["mmed"] = []
    for lo, hi in zip(dp8.EDGES[:-1], dp8.EDGES[1:]):
        mm = (skm >= lo) & (skm < hi) & (vt1 < wbp.VTCAP)
        GL["mmed"].append(float(np.median(vt1[mm])))
    nz.GL["skm"], nz.GL["vt1"] = skm, vt1
    nz.GL["mod"] = nz.build_models()                                # reads NZ1's cached models (read-only)
    pool = orbit_pool_vz(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
    pool_ref = nz.orbit_pool(200_000, np.random.default_rng(nz.SEED0 - 1))
    pool_s = orbit_pool_vz(200_000, np.random.default_rng(nz.SEED0 - 1))
    pool_identity = bool(all(np.array_equal(pool_ref[k], pool_s[k]) for k in pool_ref))
    del pool_ref, pool_s
    L1, L2 = nz.chol(star, "1"), nz.chol(star, "2")
    # mock identity against NZ1's mock_observables (f1.0)
    rng = np.random.default_rng(nz.SEED0)
    oi = nz.draw_orbits(pool, c["sep_kAU"], rng); z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3)); zm = rng.standard_normal((2, n))
    A_ = nz.mock_observables(c, star, L1, L2, oi, pool, z1, z2, zm, nz.VARIANTS["f1.0"])
    B_ = mock_obs(c, star, L1, L2, oi, pool, z1, z2)
    mock_identity = bool(all(np.array_equal(x, y) for x, y in zip(A_, B_[:3])))
    # ---------------- data
    s_d, vt_d = dp8.read_catalogue(CAT)
    gN_d, vt_i, _ = wbp.ingest_csv(CAT)
    data = {}
    subsets = {k: v for k, v in subsets.items() if v.sum() > 0}       # empty groups (e.g. no NULL RUWE) reported by count only
    GL["subsets"] = subsets
    for sn, m in subsets.items():
        rows = dp8.sepbins_data(s_d[m], vt_d[m], skm, vt1)
        rb = [r["ratio"] for r in rows]; sg = [r["sig_med"] for r in rows]
        data[sn] = dict(n=int(m.sum()), rb=rb, sig=sg, nb=[r["n"] for r in rows], wm=wmean(rb, sg))
        if sn in gamma_subsets:
            data[sn]["gamma"] = {f: nz.gfit(vt_i, gN_d, m, f, np.random.default_rng(1)) for f in FOOT}
    full = dp8.sepbins_data(s_d, vt_d, skm, vt1)
    K1 = bool(all(abs(round(r["ratio"], 4) - x) < 5e-5 for r, x in zip(full, REG_RB)))
    K3 = bool([r["ratio"] for r in full] == data["all"]["rb"] and abs(data["all"]["gamma"]["canonical"][0] - 1.1375) < 1e-9
              and abs(data["all"]["gamma"]["alt"][0] - 1.1525) < 1e-9)
    fast_identity = bool(np.allclose(rb_fast(s_d, vt_d, np.ones(n, bool)), [r["ratio"] for r in full], atol=1e-12))
    # H4 data
    s_r, vt_r = dp8.read_catalogue(RUNG)
    gN_r, vt_ri, _ = wbp.ingest_csv(RUNG)
    rows = dp8.sepbins_data(s_r[ex], vt_r[ex], skm, vt1)
    rb4 = [r["ratio"] for r in rows]; sg4 = [r["sig_med"] for r in rows]
    data["h4_A"] = dict(n=int(ex.sum()), rb=rb4, sig=sg4, nb=[r["n"] for r in rows], wm=wmean(rb4, sg4),
                        gamma={f: nz.gfit(vt_ri[ex], gN_r[ex], np.ones(int(ex.sum()), bool), f, np.random.default_rng(1)) for f in FOOT})
    rows = dp8.sepbins_data(s_r[ex][h4_listed], vt_r[ex][h4_listed], skm, vt1)
    rbl = [r["ratio"] for r in rows]; sgl = [r["sig_med"] for r in rows]
    data["h4_listed"] = dict(n=int(h4_listed.sum()), rb=rbl, sig=sgl, nb=[r["n"] for r in rows], wm=wmean(rbl, sgl))
    P(f"[checks] K1 {K1}; K2 {meta['found_once']}; K3 {K3}; pool identity {pool_identity}; mock identity {mock_identity}; fast r_b identity {fast_identity} "
      f"({time.time() - t0:.0f} s)")
    # H6 data
    rv1, rv2 = star["radial_velocity1"], star["radial_velocity2"]
    ev = np.hypot(star["radial_velocity_error1"], star["radial_velocity_error2"])
    mrv = np.isfinite(rv1) & np.isfinite(rv2) & np.isfinite(ev) & (ev > 0)
    vcirc = np.sqrt(G * Mt * MSUN / (c["sep_kAU"] * KAU)) / 1e3
    zd = ((rv1 - rv2) / ev)[mrv]
    GL["rv"] = dict(m=mrv, e=ev[mrv], low=low[mrv], high=high[mrv])
    h6d = {}
    for h, hm in (("low", low[mrv]), ("high", high[mrv])):
        q = zd[hm]
        h6d[h] = dict(n=int(hm.sum()), width=float(1.4826 * np.median(np.abs(q - np.median(q)))), f3=float(np.mean(np.abs(q) > 3)),
                      med_abs_drv_over_vc=float(np.median(np.abs((rv1 - rv2)[mrv][hm]) / vcirc[mrv][hm])), med_err=float(np.median(ev[mrv][hm])),
                      med_vc=float(np.median(vcirc[mrv][hm])))
    # ---------------- mocks
    GL.update(h4_listed=h4_listed, c=c, star=star, pool=pool, L1=L1, L2=L2, subsets=subsets, gamma_subsets=gamma_subsets, R8=a.R8,
              c4=c4, star4=star4, L41=nz.chol(star4, "1"), L42=nz.chol(star4, "2"))
    ctx = mp.get_context("fork")
    res = []
    with ctx.Pool(a.nproc) as Pp:
        for i, x in enumerate(Pp.imap(realisation, range(a.R))):
            res.append(x)
            if (i + 1) % 8 == 0:
                print(f"  realisation {i + 1}/{a.R} ({time.time() - t0:.0f} s)", flush=True)
    json.dump(dict(data=data, h6d=h6d, res=res, checks=dict(K1=K1, K2=meta["found_once"], K3=K3, pool_identity=pool_identity,
                                                           mock_identity=mock_identity, fast_identity=fast_identity),
                   meta=dict(cat=meta, rung=metar, n_h4=int(ex.sum()), n_h4_listed=int(h4_listed.sum()), cat_listed=cat_listed,
                             cat_missing_from_rung=cat_missing_from_rung, n_subsets={k: int(v.sum()) for k, v in subsets.items()}, h1_elig=int(elig.sum()), ruwe_terciles=[float(q1), float(q2)],
                             ridge=dict(cen=cen.tolist(), med=med.tolist()), h7_occ=h7_occ, gamma_subsets=gamma_subsets,
                             rv_pairs=int(mrv.sum()), R=a.R, R8=a.R8)),
              open(os.path.join(SCR, "hc1_raw.json"), "w"))
    P(f"[done] raw -> hc1_raw.json ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
