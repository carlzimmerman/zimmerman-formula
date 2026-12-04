#!/usr/bin/env python3
"""DR4RS1: what does DR4RC1's chance rung R < 0.0001 select on among wide-pool pairs?
(criteria FROZEN_CRITERIA.md, committed alone first as 73fb611c49)

Separation-matched removed - kept Delta against the 64 conditioned Newton skies (same pair labels), feature table at matched
separation, mediation, the velocity channel (R's own 2 erf(z) term emulated for each mock pair), twins TN / TP / TS / TV,
words per sample.  POST HOC, not blind, information only, no weight for any registered label.  Loading and gate G0 use
DR4RC1 / DR4ZX1 machinery (imported, unchanged).  No network.  No footing enters (Newtonian vtilde, Newton skies).
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
No line here says data confirm, support or rule out a theory.
  caffeinate -i nice -n 17 python3 -I -B rs1_run.py
"""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os, time, warnings, zlib
import numpy as np
warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
INP = os.path.join(ROOT, "_external_data", "dr4zx1_inputs")
WORK = os.path.join(ROOT, "_external_data", "dr4rs1_work")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03", "DR4ZX1_rise_versus_contamination_level"))
import zx1_run as Z  # noqa: E402  (imports ASX1 -> sx1_run / cs1_mocks: socket guard and pipeline hash checks)
sys.path.pop(0)
A = Z.A
wbp = A.wbp
from astropy.table import Table  # noqa: E402
from astropy.io import fits  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
from scipy.special import erf  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

EDGES, NB, NCL, R_SKY = Z.EDGES, Z.NB, Z.NCL, Z.R_SKY
TAGS = ["U", "V"]
UX2_V = os.path.join(ROOT, "closure_2026_12_03/DR4UX2_far_pool_30_100_kau/work/ux2_sample_V.csv")
CATS = {"U": A.CAT_U, "V": os.path.join(INP, "asx1_sample_V_copy.csv")}
EXTS = {"U": A.EXT_U, "V": A.EXT_V}
STF = {"U": os.path.join(A.EXT_U, "stage_F.npz"),
       "V": os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell/stage_F/stage_F.npz")}
Q4 = {"U": dict(n=4488, rise=0.009), "V": dict(n=9228, rise=0.030)}       # DR4RC1 Q4 at R < 0.0001 (printed to 3 decimals)
THR = 1e-4
WIDE_EDGES = EDGES[NCL:]                                                  # 2, 3, 5, 7, 10, 15, 20, 30
SUB_EDGES = []
for lo, hi in zip(WIDE_EDGES[:-1], WIDE_EDGES[1:]):
    SUB_EDGES += [lo, math.sqrt(lo * hi)]
SUB_EDGES = np.array(SUB_EDGES + [WIDE_EDGES[-1]])
NSUB = 14
NBOOT, MINN, KNN = 200, 5, 10
Z_LEE = 2.77
SEED = 20261260000
NTW = 10
FEATS = ["theta", "dist", "abs_b", "sigma18", "vperp1", "G_faint", "sig_dplx", "dplx_rel", "verf"]
REPR = {"theta": "FULL", "dist": "FULL", "abs_b": "FULL", "sigma18": "FULL", "vperp1": "PARTIAL", "G_faint": "FULL",
        "sig_dplx": "FULL", "dplx_rel": "PARTIAL", "verf": "NOT"}
ELIG = [f for f in FEATS if REPR[f] != "NOT"]
XNAMES = ["log10 theta", "4/plx1", "4 sigma_dplx", "4 log10 Sigma18", "vperp1/50", "|dplx|/sigma_dplx", "2 erf(z)"]
HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. POST HOC, information only."
lines = []


def P(s=""):
    print(s, flush=True); lines.append(s)


def sub_of(s):
    k = np.searchsorted(SUB_EDGES, s, "right") - 1
    return np.where((k >= 0) & (k < NSUB), k, -1)


def rng_of(*key):
    return np.random.default_rng([SEED] + [zlib.crc32(x.encode()) if isinstance(x, str) else int(x) for x in key])


# ---------------------------------------------------------------- generic cell machinery (this lane's own)
def cell_ids(sub, g, strat, nS):
    ok = (sub >= 0) & (g >= 0) & (strat >= 0)
    return np.where(ok, (g * nS + strat) * NSUB + sub, -1)


def cell_rb(cell, vt, ncell, norm):
    ok = (cell >= 0) & (vt < wbp.VTCAP)
    out = np.full(ncell, np.nan); n = np.zeros(ncell, int)
    key, v = cell[ok], vt[ok]
    o = np.argsort(key, kind="stable"); key, v = key[o], v[o]
    u, st = np.unique(key, return_index=True)
    en = np.append(st[1:], len(key))
    for kk, a, b in zip(u, st, en):
        n[kk] = b - a
        if b - a >= 2:
            out[kk] = np.median(v[a:b]) / norm[kk % NSUB] - 1
    return out, n


def cell_boot(cell, vt, ncell, norm, key):
    ok = (cell >= 0) & (vt < wbp.VTCAP)
    e = np.full(ncell, np.nan)
    kc, v = cell[ok], vt[ok]
    o = np.argsort(kc, kind="stable"); kc, v = kc[o], v[o]
    u, st = np.unique(kc, return_index=True)
    en = np.append(st[1:], len(kc))
    for kk, a, b in zip(u, st, en):
        if b - a >= 2:
            x = v[a:b]
            rng = rng_of("boot", *key, int(kk))
            idx = rng.integers(0, len(x), (NBOOT, len(x)))
            e[kk] = np.median(x[idx], axis=1).std(ddof=1) / norm[kk % NSUB]
    return e


class Sample:
    pass


def load():
    """samples as DR4RC1 (R with V's R_new rows from DR4UX2), real features, Sigma18, the 64 H0 skies."""
    smp = {"U": A.load_sample("U", A.CAT_U, A.EXT_U), "V": A.load_sample("V", CATS["V"], A.EXT_V)}
    ux2 = {}
    for r in csv.DictReader(open(UX2_V)):
        ux2[(int(r["source_id1"]), int(r["source_id2"]))] = float(r["R_chance"])
    out = {}
    for t in TAGS:
        sm = smp[t]
        rows = list(csv.DictReader(open(CATS[t])))
        i1 = np.array([int(r["source_id1"]) for r in rows]); i2 = np.array([int(r["source_id2"]) for r in rows])
        R = np.array([float(r["R_chance"]) for r in rows])
        if t == "V":
            new = np.array([int(r["R_new"]) for r in rows]) == 1
            for k in np.flatnonzero(new):
                v = ux2.get((i1[k], i2[k]))
                R[k] = np.nan if v is None else v
        X = Sample(); X.t = t; X.sm = sm; X.n = sm["n"]; X.s = sm["s"]; X.vt = sm["vt"]; X.R = R; X.i1 = i1; X.i2 = i2
        c = sm["GL"]["c"]; X.d = c["d_pc"]; X.b = c["b_gal"]; X.M = c["M1_msun"] + c["M2_msun"]; X.theta = c["theta"]
        X.mass_ok = True
        out[t] = X
    return out


def star_cols(X):
    S = np.load(os.path.join(EXTS[X.t], "stage_A.npz"))
    sid = S["source_id"]; o = np.argsort(sid)
    cols = {}
    jj = {}
    for nm, ids in (("1", X.i1), ("2", X.i2)):
        j = o[np.searchsorted(sid[o], ids)]
        assert np.all(sid[j] == ids)
        jj[nm] = j; cols["idx" + nm] = j
    for f in ("ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "phot_g_mean_mag"):
        col = S[f]
        for nm in ("1", "2"):
            cols[f + nm] = np.asarray(col[jj[nm]], float)
        del col
    return cols, sid


def sigma18(ext, ra, dec):
    import healpy as hp
    with fits.open(os.path.join(ext, "sigma18_hpx7.fits")) as h:
        d = h[1].data
        pix, cnt = np.array(d["hpx7"], dtype=np.int64), np.array(d["n"], dtype=np.float64)
    m = np.zeros(hp.nside2npix(128)); m[pix] = cnt
    vec = hp.ang2vec(ra, dec, lonlat=True)
    out = np.empty(len(ra))
    for i in range(len(ra)):
        out[i] = m[hp.query_disc(128, vec[i], np.radians(1.0), nest=True, inclusive=False)].sum() / np.pi
    return out


def dmu_sigma(pmra1, pmdec1, pmra2, pmdec2, e_ra1, e_de1, e_ra2, e_de2):
    dra, dde = pmra1 - pmra2, pmdec1 - pmdec2
    dmu = np.sqrt(dra ** 2 + dde ** 2)
    sig = np.sqrt((e_ra1 ** 2 + e_ra2 ** 2) * dra ** 2 + (e_de1 ** 2 + e_de2 ** 2) * dde ** 2) / np.where(dmu > 0, dmu, 1)
    zero = np.sqrt(e_ra1 ** 2 + e_ra2 ** 2 + e_de1 ** 2 + e_de2 ** 2)
    return dmu, np.where(dmu > 0, sig, zero)


def features(X):
    c, sid = star_cols(X)
    swap = c["phot_g_mean_mag1"] > c["phot_g_mean_mag2"]          # builder: brighter component first
    g = lambda f, w: np.where(swap, c[f + ("2" if w == "a" else "1")], c[f + ("1" if w == "a" else "2")])
    pa, pb = g("parallax", "a"), g("parallax", "b")
    ea, eb = g("parallax_error", "a"), g("parallax_error", "b")
    sdp = np.hypot(ea, eb)
    vperp1 = 4.74047 * np.hypot(g("pmra", "a"), g("pmdec", "a")) / pa
    dmu, sdmu = dmu_sigma(g("pmra", "a"), g("pmdec", "a"), g("pmra", "b"), g("pmdec", "b"),
                          g("pmra_error", "a"), g("pmdec_error", "a"), g("pmra_error", "b"), g("pmdec_error", "b"))
    th = X.theta
    dmu_orb = 0.44428 * pa ** 1.5 * th ** -0.5
    z = np.where(sdmu > 0, (dmu - dmu_orb) / sdmu, -1e3)
    s18 = np.full(X.n, np.nan)
    wi = np.flatnonzero(X.wide)                                  # Sigma18 only where it is used (the wide pool)
    s18[wi] = sigma18(EXTS[X.t], g("ra", "a")[wi], g("dec", "a")[wi])
    Xc = np.vstack([np.log10(th), 4 / pa, 4 * sdp, 4 * np.log10(np.maximum(s18, 1.0)), vperp1 / 50, np.abs(pa - pb) / sdp,
                    2 * erf(z)]).T
    X.Xc = Xc; X.dmu = dmu; X.sdmu = sdmu; X.dmu_orb = dmu_orb; X.pa = pa
    X.F = dict(theta=th, dist=X.d, abs_b=np.abs(X.b), sigma18=s18, vperp1=vperp1,
               G_faint=np.maximum(c["phot_g_mean_mag1"], c["phot_g_mean_mag2"]), sig_dplx=sdp, dplx_rel=np.abs(pa - pb) / sdp,
               verf=2 * erf(z))
    X.ia = np.where(swap, c["idx2"], c["idx1"]); X.ib = np.where(swap, c["idx1"], c["idx2"])
    X.stageA_sid = sid


def main():
    t0 = time.time()
    os.makedirs(WORK, exist_ok=True)
    RES = {"criteria_commit": "73fb611c49", "departures": []}
    P("DR4RS1: what the chance rung R < 0.0001 selects. " + HDR)
    P("  no footing enters (Newtonian vtilde against Newton skies): no number here depends on the footing.")
    smp = load()
    skX, vtX, _ = A.SX.SM.extended_model("thermal")
    modmed = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(EDGES[:-1], EDGES[1:])])
    del skX, vtX
    norm = np.array([modmed[NCL + k // 2] for k in range(NSUB)])
    sky = {}
    for t in TAGS:
        z = np.load(os.path.join(INP, f"asx1_skies_{t}.npz"))
        sky[t] = (z["H0_s"].astype(float), z["H0_v"].astype(float))
    cpops = Z.companion_c(); cdict = dict(zip(TAGS, cpops["C"]))

    # ================================================================ G0 reproduction (DR4ZX1 machinery)
    P("")
    P("G0: reproduction of DR4RC1 Q4 at R < 0.0001")
    G0 = {}
    for t in TAGS:
        X = smp[t]
        lab0 = np.where((X.s >= 0.3) & (X.s < 30), 0, -1)
        jb = Z.bin_of(X.s)
        keep = (lab0 == 0) & ((jb < NCL) | (np.nan_to_num(X.R, nan=1.0) < THR))
        lab = np.where(keep, 0, -1)
        r = Z.rb_cells(X.s, X.vt, lab, 1, modmed)
        e, n = Z.boot_cells(X.s, X.vt, lab, 1, modmed, (f"rung{THR}", TAGS.index(t)))
        NS = Z.newton_stack(sky[t], lab, 1, modmed)
        D = r - np.nanmean(NS, 0); S = np.sqrt(e ** 2 + np.nanstd(NS, 0, ddof=1) ** 2 / R_SKY)
        p = Z.pools(D[0], S[0]); nw = int(n[0][NCL:].sum())
        ok = (nw == Q4[t]["n"]) and abs(p["R"] - Q4[t]["rise"]) <= 0.0006
        G0[t] = dict(n_wide=nw, rise=p["R"], sR=p["sR"], ok=bool(ok))
        P(f"  {t}: kept wide n {nw} (Q4 {Q4[t]['n']}), rise {p['R']:+.4f} +- {p['sR']:.4f} (Q4 {Q4[t]['rise']:+.3f}) -> {'PASS' if ok else 'FAIL'}")
        X.lab0 = lab0
        X.wide = (lab0 == 0) & (X.s >= 2.0) & (X.s < 30.0)
        X.rem = X.wide & ~(np.nan_to_num(X.R, nan=1.0) < THR)
        X.kept = X.wide & (np.nan_to_num(X.R, nan=1.0) < THR)
        X.sub = np.where(X.wide, sub_of(X.s), -1)
    RES["G0"] = G0

    # ================================================================ features, FX, CV
    P("")
    P("FX / CV: features against stage F's Xc; velocity conversion")
    for t in TAGS:
        X = smp[t]
        features(X)
        F = np.load(STF[t])
        a, b = F["a"], F["b"]
        sA = X.stageA_sid
        ka = sA[a]; kb = sA[b]
        lo, hi = np.minimum(ka, kb), np.maximum(ka, kb)
        want = {}
        plo, phi = np.minimum(X.i1, X.i2), np.maximum(X.i1, X.i2)
        for k in range(X.n):
            want[(int(plo[k]), int(phi[k]))] = k
        cand = np.flatnonzero(np.isin(lo, plo))
        row_of = np.full(X.n, -1)
        for j in cand:
            k = want.get((int(lo[j]), int(hi[j])))
            if k is not None:
                row_of[k] = j
        Xc_f, R_f = F["Xc"], F["R"]
        X.row_F = row_of
        found = np.flatnonzero((row_of >= 0) & X.wide)
        dif = np.abs(X.Xc[found] - Xc_f[row_of[found]])
        frac = (dif < 1e-5).mean(0)
        Rd = np.abs(X.R[found] - R_f[row_of[found]]) / np.maximum(np.abs(R_f[row_of[found]]), 1e-300)
        fx_ok = bool(np.all(frac >= 0.99))
        RES.setdefault("FX", {})[t] = dict(n_wide=int(X.wide.sum()), n_found=int(len(found)), frac_agree=frac.tolist(), ok=fx_ok,
                                           frac_R_equal_1e6=float(np.mean(Rd < 1e-6)))
        P(f"  {t}: wide pairs {int(X.wide.sum())}, found in stage F {len(found)}; per-column agreement (|diff| < 1e-5) "
          + ", ".join(f"{v:.4f}" for v in frac) + f" -> {'PASS' if fx_ok else 'FAIL'}; sample R equal to stage F's R (rel 1e-6) {np.mean(Rd < 1e-6):.4f}")
        # velocity conversion
        dmu_imp = X.vt * np.sqrt(wbp.G * X.M * wbp.MSUN / (X.s * wbp.KAU)) / 1e3 / (4.74047 * X.d / 1000)
        w = X.wide & np.isfinite(dmu_imp) & (X.dmu > 0)
        rat = X.dmu[w] / dmu_imp[w]
        cv = float(np.median(np.abs(rat - 1)))
        RES.setdefault("CV", {})[t] = dict(median_abs_ratio_minus_1=cv, median_ratio=float(np.median(rat)), ok=bool(cv < 0.02))
        P(f"  {t}: CV median |dmu_stageA / dmu_from_vtilde - 1| = {cv:.4f} (median ratio {np.median(rat):.4f}) -> {'PASS' if cv < 0.02 else 'FAIL'}")
        X.train_X, X.train_y = Xc_f, np.log10(np.maximum(R_f, 1e-12))
        del F

    # ================================================================ emulator
    P("")
    P("EG: kNN emulator of log10 R (k = 10, inverse-distance weights) on each sample's stage F candidates")
    for t in TAGS:
        X = smp[t]
        ok = np.all(np.isfinite(X.train_X), 1) & np.isfinite(X.train_y)
        tidx = np.flatnonzero(ok)
        tree = cKDTree(X.train_X[tidx])
        X.tree, X.tidx = tree, tidx
        inv = np.full(len(X.train_y), -1); inv[tidx] = np.arange(len(tidx))
        X.inv = inv

        def emu(Q, self_rows=None, X=X):
            dd, ii = X.tree.query(Q, k=KNN + 1, workers=2)
            if self_rows is not None:
                sr = np.where(self_rows >= 0, X.inv[np.maximum(self_rows, 0)], -2)
                drop = ii == sr[:, None]
                # drop the self row if present, else the farthest neighbour
                nod = ~drop.any(1)
                drop[nod, -1] = True
            else:
                drop = np.zeros_like(ii, bool); drop[:, -1] = True
            dd = dd[~drop].reshape(len(Q), KNN); ii = ii[~drop].reshape(len(Q), KNN)
            w = 1 / (dd + 1e-6)
            return np.sum(w * X.train_y[X.tidx[ii]], 1) / np.sum(w, 1)
        X.emu = emu
        wi = np.flatnonzero(X.wide)
        X.logR_emu = np.full(X.n, np.nan)
        X.logR_emu[wi] = emu(X.Xc[wi], X.row_F[wi])
        lr = np.log10(np.maximum(np.nan_to_num(X.R, nan=1.0), 1e-12))
        agree = float(np.mean((X.logR_emu[wi] < -4) == (lr[wi] < -4)))
        rho = float(spearmanr(X.logR_emu[wi], lr[wi])[0])
        eg = (agree >= 0.85) and (rho >= 0.80)
        RES.setdefault("EG", {})[t] = dict(agree=agree, spearman=rho, ok=bool(eg), n_emu_removed=int(np.sum(X.logR_emu[wi] >= -4)),
                                           n_real_removed=int(X.rem.sum()))
        P(f"  {t}: rung agreement {agree:.4f}, Spearman {rho:.3f} -> {'PASS' if eg else 'FAIL'}; removed real {int(X.rem.sum())}, emulated {int(np.sum(X.logR_emu[wi] >= -4))}")
        X.eg = eg

    # ================================================================ mock R (velocity channel)
    for t in TAGS:
        X = smp[t]
        wi = np.flatnonzero(X.wide)
        fp = os.path.join(WORK, f"rs1_Rmock_{t}.npy")
        Rm = np.full((R_SKY, len(wi)), np.nan, np.float32)
        Zm = np.full((R_SKY, len(wi)), np.nan, np.float32)
        for k in range(R_SKY):
            sm_, vm_ = sky[t][0][k][wi], sky[t][1][k][wi]
            dmu_m = vm_ * np.sqrt(wbp.G * X.M[wi] * wbp.MSUN / (sm_ * wbp.KAU)) / 1e3 / (4.74047 * X.d[wi] / 1000)
            zm = np.where(X.sdmu[wi] > 0, (dmu_m - X.dmu_orb[wi]) / X.sdmu[wi], -1e3)
            Q = X.Xc[wi].copy(); Q[:, 6] = 2 * erf(zm)
            Q[~np.isfinite(Q[:, 6]), 6] = 2.0
            Rm[k] = X.emu(Q); Zm[k] = zm
        np.save(fp, Rm)
        X.wi = wi; X.Rmock = Rm.astype(float)
        P(f"  {t}: mock R emulated for {R_SKY} skies x {len(wi)} wide pairs ({os.path.relpath(fp, ROOT)}); mean emulated removed "
          f"fraction per sky {np.mean(Rm >= -4):.4f} (data emulated {np.mean(X.logR_emu[wi] >= -4):.4f}, data real {X.rem.sum() / X.wide.sum():.4f})")
        RES.setdefault("mockR", {})[t] = dict(removed_frac_mock=float(np.mean(Rm >= -4)), removed_frac_data_emu=float(np.mean(X.logR_emu[wi] >= -4)),
                                             removed_frac_data_real=float(X.rem.sum() / X.wide.sum()),
                                             mock_verf_median=float(np.median(2 * erf(Zm))), data_verf_median=float(np.median(X.F["verf"][wi])))

    # ================================================================ machinery bound to samples
    skysub = {t: np.array([sub_of(sky[t][0][k]) for k in range(R_SKY)]) for t in TAGS}
    STACK = {}

    def stack(t, g, strat, nS, key, gsky=None):
        """(64, ncell) mock r_b; g / strat per real pair (gsky: per-sky g, shape (64, n))."""
        if key is not None and (t, key) in STACK:
            return STACK[(t, key)]
        X = smp[t]; ncell = 2 * nS * NSUB
        out = np.full((R_SKY, ncell), np.nan)
        for k in range(R_SKY):
            gk = g if gsky is None else gsky[k]
            sb = np.where(X.wide, skysub[t][k], -1)
            out[k] = cell_rb(cell_ids(sb, gk, strat, nS), sky[t][1][k], ncell, norm)[0]
        if key is not None:
            STACK[(t, key)] = out
        return out

    def delta(t, g, strat, nS, key, vt=None, s=None, excl=None, bkey=None, gsky=None):
        X = smp[t]; ncell = 2 * nS * NSUB
        vt_ = X.vt if vt is None else vt
        sb = X.sub if s is None else np.where(X.wide, sub_of(s), -1)
        cell = cell_ids(sb, g, strat, nS)
        r, n = cell_rb(cell, vt_, ncell, norm)
        e = cell_boot(cell, vt_, ncell, norm, (t, bkey or key or "x"))
        NS = stack(t, g, strat, nS, key, gsky)
        if excl is not None:
            NS = NS[np.arange(R_SKY) != excl]
        mN, sdN = np.nanmean(NS, 0), np.nanstd(NS, 0, ddof=1)
        D = r - mN; S = np.sqrt(e ** 2 + sdN ** 2 / NS.shape[0])
        return D.reshape(2, nS, NSUB), S.reshape(2, nS, NSUB), n.reshape(2, nS, NSUB), NS.reshape(NS.shape[0], 2, nS, NSUB), r.reshape(2, nS, NSUB)

    def matched(D, S, n):
        ok = np.isfinite(D[0]) & np.isfinite(D[1]) & (n[0] >= MINN) & (n[1] >= MINN) & np.isfinite(S[0]) & np.isfinite(S[1])
        d = (D[1] - D[0])[ok]; w = 1 / (S[0] ** 2 + S[1] ** 2)[ok]
        val = float(np.sum(w * d) / np.sum(w)); sig = float(1 / math.sqrt(np.sum(w)))
        W = np.zeros(D[0].shape); W[ok] = w / np.sum(w)
        return dict(val=val, sig=sig, z=val / sig, ncell=int(ok.sum()), W=W)

    def raw_W(t, g, vt=None, s=None, excl=None):
        """each group's own DR4ZX1 wide pool (7 bins, inverse-variance) -- information."""
        X = smp[t]
        lab = np.where(X.wide, g, -1)
        s_ = X.s if s is None else s; v_ = X.vt if vt is None else vt
        r = Z.rb_cells(s_, v_, lab, 2, modmed)
        e, _ = Z.boot_cells(s_, v_, lab, 2, modmed, ("rs1raw", TAGS.index(t)))
        key = ("raw", t, g.tobytes().__hash__())
        NS = STACK.get(key)
        if NS is None:
            NS = Z.newton_stack(sky[t], lab, 2, modmed); STACK[key] = NS
        if excl is not None:
            NS = NS[np.arange(R_SKY) != excl]
        D = r - np.nanmean(NS, 0); S = np.sqrt(e ** 2 + np.nanstd(NS, 0, ddof=1) ** 2 / NS.shape[0])
        out = []
        for h in range(2):
            d, s2 = D[h, NCL:], S[h, NCL:]
            ok = np.isfinite(d) & np.isfinite(s2) & (s2 > 0)
            w = 1 / s2[ok] ** 2
            out.append((float(np.sum(w * d[ok]) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))))
        return dict(W_A=out[1], W_B=out[0], diff=out[1][0] - out[0][0], sig=math.hypot(out[1][1], out[0][1]))

    def split_labels(t, f, nq, vals=None):
        """quantile labels (0..nq-1) of feature f inside each sub-bin by rank (stable); -1 outside the wide pool."""
        X = smp[t]; v = X.F[f] if vals is None else vals
        lab = np.full(X.n, -1)
        for k in range(NSUB):
            ib = np.flatnonzero((X.sub == k) & np.isfinite(v))
            if len(ib) < nq:
                continue
            o = np.argsort(v[ib], kind="stable")
            rk = np.empty(len(ib), int); rk[o] = np.arange(len(ib))
            lab[ib] = np.minimum(rk * nq // len(ib), nq - 1)
        return lab

    def g_rung(t):
        X = smp[t]
        return np.where(X.rem, 1, np.where(X.kept, 0, -1))

    zeros = {t: np.where(smp[t].wide, 0, -1) for t in TAGS}

    # ================================================================ 1. descriptive
    P("")
    P("1. Descriptive (no Delta): quantiles 10/25/50/75/90 % of removed (R >= 1e-4 or NaN) and kept wide pairs")
    desc = {}
    for t in TAGS:
        X = smp[t]; desc[t] = {}
        P(f"  {t}: removed {int(X.rem.sum())}, kept {int(X.kept.sum())}")
        allf = [("s_kAU", X.s)] + [(f, X.F[f]) for f in FEATS] + [("log10R", np.log10(np.maximum(np.nan_to_num(X.R, nan=1.0), 1e-12)))]
        for nm, v in allf:
            qr = np.nanpercentile(v[X.rem], [10, 25, 50, 75, 90]); qk = np.nanpercentile(v[X.kept], [10, 25, 50, 75, 90])
            # matched standardized difference
            smd, wt = 0.0, 0.0
            sdp_ = np.nanstd(v[X.wide])
            for k in range(NSUB):
                a_ = v[X.rem & (X.sub == k)]; b_ = v[X.kept & (X.sub == k)]
                if len(a_) >= 2 and len(b_) >= 2:
                    nk = len(a_) + len(b_)
                    smd += nk * (np.nanmean(a_) - np.nanmean(b_)) / sdp_; wt += nk
            desc[t][nm] = dict(removed=qr.tolist(), kept=qk.tolist(), matched_smd=smd / wt if wt else float("nan"))
            P(f"    {nm:9s} removed " + " ".join(f"{x:9.4g}" for x in qr) + " | kept " + " ".join(f"{x:9.4g}" for x in qk)
              + f" | matched SMD {desc[t][nm]['matched_smd']:+.3f}")
        # removed fraction per wide bin
        jb = Z.bin_of(X.s)
        fr = [float(X.rem[X.wide & (jb == j)].sum() / max(1, (X.wide & (jb == j)).sum())) for j in range(NCL, NB)]
        desc[t]["removed_fraction_per_bin"] = fr
        P("    removed fraction per wide bin: " + " ".join(f"{x:.3f}" for x in fr))
        # within-sub-bin Spearman matrix
        M = np.zeros((len(FEATS), len(FEATS))); wt = 0
        for k in range(NSUB):
            m = X.sub == k
            if m.sum() < 20:
                continue
            arr = np.vstack([X.F[f][m] for f in FEATS]).T
            rr = spearmanr(arr)[0]
            M += m.sum() * rr; wt += m.sum()
        M /= wt
        desc[t]["spearman_within_subbin"] = M.tolist()
        P("    within-sub-bin Spearman (rows/cols " + ", ".join(FEATS) + "):")
        for i, f in enumerate(FEATS):
            P(f"      {f:9s} " + " ".join(f"{M[i, j]:+.2f}" for j in range(len(FEATS))))
        X.rho = {f: M[FEATS.index("sigma18"), i] for i, f in enumerate(FEATS)}
    RES["descriptive"] = desc

    # rung attribution (emulator)
    P("")
    P("  rung attribution (emulator): fraction of removed pairs kept when one R feature is set to the kept median of its sub-bin")
    attr = {}
    for t in TAGS:
        X = smp[t]
        ri = np.flatnonzero(X.rem)
        base_rem = float(np.mean(X.logR_emu[ri] >= -4))
        fr = []
        for c in range(7):
            Q = X.Xc[ri].copy()
            for k in range(NSUB):
                mk = X.sub[ri] == k
                kk = X.kept & (X.sub == k)
                if mk.any() and kk.any():
                    Q[mk, c] = np.median(X.Xc[kk, c])
            fr.append(float(np.mean(X.emu(Q) < -4)))
        attr[t] = dict(emu_removed_of_removed=base_rem, flip_fraction=dict(zip(XNAMES, fr)))
        P(f"    {t}: emulator calls {base_rem:.3f} of the removed pairs removed; flipped to kept by feature: "
          + ", ".join(f"{nm} {x:.3f}" for nm, x in zip(XNAMES, fr)))
    RES["rung_attribution"] = attr

    # ================================================================ 2. headline: separation-matched removed - kept
    P("")
    P("2. Separation-matched removed - kept Delta (14 sub-bins, common inverse-variance weights)")
    head = {}
    one = {t: np.where(smp[t].wide, 0, -1) for t in TAGS}
    for t in TAGS:
        g = g_rung(t)
        D, S, n, NS, r = delta(t, g, one[t], 1, "rung")
        m = matched(D, S, n)
        rw = raw_W(t, g)
        head[t] = dict(D=m["val"], sig=m["sig"], z=m["z"], ncell=m["ncell"], raw=rw,
                       Delta_removed=D[1, 0].tolist(), Delta_kept=D[0, 0].tolist(), sig_removed=S[1, 0].tolist(), sig_kept=S[0, 0].tolist(),
                       n_removed=n[1, 0].tolist(), n_kept=n[0, 0].tolist())
        P(f"  {t}: D = {m['val']:+.4f} +- {m['sig']:.4f} (z {m['z']:+.2f}; {m['ncell']} cells); raw own-weight W removed "
          f"{rw['W_A'][0]:+.4f} +- {rw['W_A'][1]:.4f}, kept {rw['W_B'][0]:+.4f} +- {rw['W_B'][1]:.4f}, raw diff {rw['diff']:+.4f} +- {rw['sig']:.4f}")
        P(f"     per sub-bin Delta removed: " + " ".join(f"{x:+.3f}" for x in D[1, 0]))
        P(f"     per sub-bin Delta kept:    " + " ".join(f"{x:+.3f}" for x in D[0, 0]))
        P(f"     n removed / kept:          " + " ".join(f"{a}/{b}" for a, b in zip(n[1, 0], n[0, 0])))
    RES["headline"] = head
    np.savez(os.path.join(HERE, "rs1_headline_cells.npz"), **{f"{t}_{k}": np.array(head[t][k]) for t in TAGS
                                                              for k in ("Delta_removed", "Delta_kept", "sig_removed", "sig_kept", "n_removed", "n_kept")})

    # ================================================================ 3. feature table + mock check + thirds
    P("")
    P("3. Feature table at matched separation: Delta(high half) - Delta(low half), z; thirds top - bottom (information); "
      "mock-only high - low (mean of 64 skies, SD/8); representation")
    ftab = {}
    for t in TAGS:
        X = smp[t]; ftab[t] = {}
        for f in FEATS:
            gh = split_labels(t, f, 2)
            D, S, n, NS, r = delta(t, gh, one[t], 1, f"half_{f}")
            m = matched(D, S, n)
            W = m["W"][0]
            per_sky = np.array([np.nansum(W * (NS[k, 1, 0] - NS[k, 0, 0])) for k in range(R_SKY)])
            raw_data = float(np.nansum(W * (r[1, 0] - r[0, 0])))
            g3 = split_labels(t, f, 3)
            g3b = np.where(g3 == 2, 1, np.where(g3 == 0, 0, -1))
            D3, S3, n3, _, _ = delta(t, g3b, one[t], 1, f"third_{f}")
            m3 = matched(D3, S3, n3)
            ftab[t][f] = dict(diff=m["val"], sig=m["sig"], z=m["z"], thirds=m3["val"], thirds_sig=m3["sig"], thirds_z=m3["z"],
                              mock_hi_lo=float(per_sky.mean()), mock_hi_lo_err=float(per_sky.std(ddof=1) / math.sqrt(R_SKY)),
                              data_rb_hi_lo=raw_data, repr=REPR[f])
            P(f"  {t} {f:9s} [{REPR[f]:7s}] half {m['val']:+.4f} +- {m['sig']:.4f} (z {m['z']:+.2f}) | thirds {m3['val']:+.4f} +- {m3['sig']:.4f} "
              f"(z {m3['z']:+.2f}) | mock hi-lo {per_sky.mean():+.4f} +- {per_sky.std(ddof=1) / 8:.4f} | data r_b hi-lo {raw_data:+.4f}")
    RES["features"] = ftab

    # ================================================================ mediation
    P("")
    P("   Mediation: D|k (14 sub-bins x terciles of feature k), D|rand (mean of 5 random terciles), rho_k = D|k / D|rand")
    med = {}
    for t in TAGS:
        X = smp[t]; g = g_rung(t); med[t] = {}
        rands = []
        for i in range(5):
            rr = rng_of("randT", TAGS.index(t), i).random(X.n)
            lab = split_labels(t, None, 3, vals=rr)
            D, S, n, _, _ = delta(t, g, lab, 3, f"medrand{i}")
            rands.append(matched(D, S, n))
        Drand = float(np.mean([x["val"] for x in rands])); srand = float(np.mean([x["sig"] for x in rands]))
        med[t]["rand"] = dict(val=Drand, sig=srand, draws=[x["val"] for x in rands])
        P(f"  {t}: D|rand {Drand:+.4f} (mean sig {srand:.4f}; draws " + " ".join(f"{x['val']:+.4f}" for x in rands) + f"); headline D {head[t]['D']:+.4f}")
        for f in FEATS:
            lab = split_labels(t, f, 3)
            D, S, n, _, _ = delta(t, g, lab, 3, f"med_{f}")
            m = matched(D, S, n)
            rho = m["val"] / Drand if Drand != 0 else float("nan")
            med[t][f] = dict(val=m["val"], sig=m["sig"], z=m["z"], rho=rho, ncell=m["ncell"])
            P(f"    {f:9s} D|k {m['val']:+.4f} +- {m['sig']:.4f} (z {m['z']:+.2f}, {m['ncell']} cells), rho {rho:+.2f}")
    RES["mediation"] = med

    # ================================================================ 4. velocity channel
    P("")
    P("4. Velocity channel: D_emu (data by emulated R, mocks by the real pair's label), D_va (each mock sky by its own emulated R), "
      "D_va1 (data by real R, mocks by own emulated R)")
    vel = {}
    for t in TAGS:
        X = smp[t]
        g_emu = np.full(X.n, -1); g_emu[X.wi] = (X.logR_emu[X.wi] >= -4).astype(int)
        gsky = np.full((R_SKY, X.n), -1); gsky[:, X.wi] = (X.Rmock >= -4).astype(int)
        D, S, n, _, _ = delta(t, g_emu, one[t], 1, "emu_naive")
        m_emu = matched(D, S, n)
        D, S, n, NSva, _ = delta(t, g_emu, one[t], 1, "va", gsky=gsky)
        m_va = matched(D, S, n)
        D, S, n, _, _ = delta(t, g_rung(t), one[t], 1, "va1", gsky=gsky, bkey="va1")
        m_va1 = matched(D, S, n)
        vel[t] = dict(D_emu=m_emu["val"], s_emu=m_emu["sig"], z_emu=m_emu["z"], D_va=m_va["val"], s_va=m_va["sig"], z_va=m_va["z"],
                      D_va1=m_va1["val"], s_va1=m_va1["sig"], z_va1=m_va1["z"], eg=bool(X.eg))
        P(f"  {t}: D_emu {m_emu['val']:+.4f} +- {m_emu['sig']:.4f} (z {m_emu['z']:+.2f}); D_va {m_va['val']:+.4f} +- {m_va['sig']:.4f} "
          f"(z {m_va['z']:+.2f}); D_va1 {m_va1['val']:+.4f} +- {m_va1['sig']:.4f} (z {m_va1['z']:+.2f}); EG {'PASS' if X.eg else 'FAIL'}")
    RES["velocity"] = vel

    # ================================================================ 5. twins
    P("")
    P("5. Twins")
    tw = {t: {"TN": [], "TP": [], "TS": [], "TV": []} for t in TAGS}
    for t in TAGS:
        X = smp[t]; g = g_rung(t)
        # TN: random removed set with the rung's per-sub-bin counts (real data)
        for i in range(NTW):
            rng = rng_of("TN", TAGS.index(t), i)
            gn = np.full(X.n, -1)
            for k in range(NSUB):
                ib = np.flatnonzero(X.sub == k)
                nr = int(X.rem[ib].sum())
                pick = rng.permutation(len(ib))[:nr]
                gn[ib] = 0; gn[ib[pick]] = 1
            D, S, n, _, _ = delta(t, gn, one[t], 1, None, bkey=f"TN{i}")
            m = matched(D, S, n)
            tw[t]["TN"].append(dict(D=m["val"], sig=m["sig"], z=m["z"], ok=bool(abs(m["z"]) < 2)))
        # TP / TS / TV on mock sky i as data
        hiS = split_labels(t, "sigma18", 2) == 1
        for i in range(NTW):
            s_i, v_i = sky[t][0][i], sky[t][1][i].copy()
            # TP
            vp = np.where(X.wide & hiS, v_i * 1.12, v_i)
            zs = {}
            for f in FEATS:
                gh = split_labels(t, f, 2)
                D, S, n, _, _ = delta(t, gh, one[t], 1, f"half_{f}", vt=vp, s=s_i, excl=i, bkey=f"TP{i}{f}")
                zs[f] = matched(D, S, n)["z"]
            z8 = {f: zs[f] for f in FEATS if f != "verf"}
            top = max(z8, key=lambda f: abs(z8[f]))
            others = [f for f in z8 if f != "sigma18" and abs(X.rho[f]) < 0.30 and abs(z8[f]) >= Z_LEE]
            okp = (top == "sigma18") and abs(z8["sigma18"]) >= Z_LEE and not others
            tw[t]["TP"].append(dict(z=zs, top=top, others_over=others, ok=bool(okp)))
            # TS
            boost = 1 + 0.15 * np.log10(np.maximum(s_i, 1e-9) / 2.0) / math.log10(15.0)
            vs = np.where(X.wide, v_i * boost, v_i)
            D, S, n, _, _ = delta(t, g, one[t], 1, "rung", vt=vs, s=s_i, excl=i, bkey=f"TSh{i}")
            mh = matched(D, S, n)
            rw = raw_W(t, g, vt=vs, s=s_i, excl=i)
            zsf = {}
            for f in ELIG:
                gh = split_labels(t, f, 2)
                D, S, n, _, _ = delta(t, gh, one[t], 1, f"half_{f}", vt=vs, s=s_i, excl=i, bkey=f"TS{i}{f}")
                zsf[f] = matched(D, S, n)["z"]
            oks = abs(mh["z"]) < 2 and all(abs(v) < Z_LEE for v in zsf.values())
            tw[t]["TS"].append(dict(D=mh["val"], sig=mh["sig"], z=mh["z"], raw_diff=rw["diff"], raw_sig=rw["sig"], zf=zsf, ok=bool(oks)))
            # TV
            if X.eg:
                gi = np.full(X.n, -1); gi[X.wi] = (X.Rmock[i] >= -4).astype(int)
                gsky = np.full((R_SKY, X.n), -1); gsky[:, X.wi] = (X.Rmock >= -4).astype(int)
                D, S, n, _, _ = delta(t, gi, one[t], 1, "va", vt=v_i, s=s_i, excl=i, bkey=f"TVa{i}", gsky=gsky)
                mva = matched(D, S, n)
                D, S, n, _, _ = delta(t, gi, one[t], 1, None, vt=v_i, s=s_i, excl=i, bkey=f"TVn{i}")
                mnv = matched(D, S, n)
                tw[t]["TV"].append(dict(D_va=mva["val"], z_va=mva["z"], D_naive=mnv["val"], z_naive=mnv["z"], sig_naive=mnv["sig"], ok=bool(abs(mva["z"]) < 2)))
            P(f"  {t} sky {i}: TN z {tw[t]['TN'][i]['z']:+.2f} | TP z sigma18 {zs['sigma18']:+.2f} top {top} others {others} -> {okp} | "
              f"TS D z {mh['z']:+.2f} raw {rw['diff']:+.4f} +- {rw['sig']:.4f} max|z_f| {max(abs(v) for v in zsf.values()):.2f} -> {oks}"
              + (f" | TV z_va {tw[t]['TV'][i]['z_va']:+.2f} naive {tw[t]['TV'][i]['D_naive']:+.4f} (z {tw[t]['TV'][i]['z_naive']:+.2f})" if X.eg else ""))
    score = {t: {k: sum(x["ok"] for x in v) for k, v in tw[t].items()} for t in TAGS}
    passed = {t: {"TN": score[t]["TN"] >= 9, "TP": score[t]["TP"] >= 8, "TS": score[t]["TS"] >= 8,
                  "TV": (score[t]["TV"] >= 8) if smp[t].eg else None} for t in TAGS}
    for t in TAGS:
        P(f"  {t}: TN {score[t]['TN']}/10, TP {score[t]['TP']}/10, TS {score[t]['TS']}/10, TV "
          + (f"{score[t]['TV']}/10" if smp[t].eg else "not run (EG failed)") + " -> " + ", ".join(f"{k} {'PASS' if v else ('n/a' if v is None else 'FAIL')}" for k, v in passed[t].items()))
    RES["twins"] = dict(reads=tw, score=score, passed=passed)

    # ================================================================ save inputs for the second path
    for t in TAGS:
        X = smp[t]
        np.savez(os.path.join(WORK, f"rs1_inputs_{t}.npz"), s=X.s, vt=X.vt, wide=X.wide, rem=X.rem, kept=X.kept, modmed=modmed,
                 headline_D=head[t]["D"], headline_sig=head[t]["sig"])
    RES["wall_s"] = time.time() - t0

    def dflt(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, np.integer):
            return int(o)
        return float(o)
    json.dump(RES, open(os.path.join(HERE, "rs1_results.json"), "w"), indent=1, default=dflt)
    P(f"wall {RES['wall_s']:.0f} s. Words are formed by rs1_words.py after the second path (rs1_check.py). " + HDR)
    open(os.path.join(HERE, "rs1_results.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
