#!/usr/bin/env python3
"""ASX1: does the DR4 wide-binary excess follow angular or physical separation? (criteria FROZEN_CRITERIA.md, 5cdba49597)

POST HOC, information only, no weight for any registered label.  Samples U (DR4SX1, d < 250 pc) and V (DR4UX1's shell
sample, 250-500 pc), read-only.  DR4SX1's r_b on (s x theta) cells against 64 conditioned Newton skies per sample
(sx1_run's machinery imported unchanged; for V the one conditioning function replaced by the shell's distance window),
slopes alpha (angle at fixed AU) and beta (AU at fixed angle), words, twins, data control, test-2 slices.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out
a theory.
  nice -n 15 python3 -B asx1_run.py --scr <scratch dir> [--V <path to ux1_sample_V.csv>]
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, json, math, os, shutil, time, warnings
import numpy as np
warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4SX1_rb_outside_2_30_kau"))
import sx1_run as SX  # noqa: E402  (imports DR4CS1's cs1_mocks: socket guard, hash checks of the pipeline and DP8)
sys.path.pop(0)
CM, H, nz, wbp, dp8, B = SX.CM, SX.H, SX.nz, SX.wbp, SX.dp8, SX.B

EXT_U = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract")
EXT_V = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")
CAT_U = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv")
S_EDGES = [0.3, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0]
T_EDGES = [0.0, 2.0, 3.0, 5.0, 8.0, 13.0, 20.0, 40.0, 80.0, 1e9]
NS, NT = len(S_EDGES) - 1, len(T_EDGES) - 1
NMIN, R, NBOOT, NTW = 150, 64, 100, 10
SEED_SKY = {"U": 20261231000, "V": 20261232000}
SEED_TW, SEED_CAL, SEED_C1 = 20261233000, 20261233999, 20261234000
Z_PRES, Z_ABS, Z_T2 = 3.2, 2.0, 3.6
TA_TARGET, TF_FACTOR = 0.045, 1.04
HYPS = ["H0", "H0_flat", "H0_f1.3", "T_canonical", "T_alt", "H2_canonical", "H2_alt", "COMP"]
TWINS = ["TA", "TU", "TF", "TN", "TUp", "TD"]
TEMPL = ["T_canonical", "T_alt", "H2_canonical", "H2_alt", "COMP"]
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."
SIDX = {"U": 0, "V": 1}


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


# ---------------------------------------------------------------- the shell's conditioning (distance window only; = ux1_run.cut_ok_shell)
_cut_ok_U = SX.cut_ok


def cut_ok_shell(o, star):
    p1, p2 = o["p1"], o["p2"]
    e1, e2 = star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
        ok = (p1 > 0) & (p2 > 0) & (o["dist"] >= 250.0) & (o["dist"] < 500.0) & (p1 / e1 >= 40) & (p2 / e2 >= 40)
        ok &= np.abs(1000 / p1 - 1000 / p2) < np.minimum(4 * sd, 8)
        ok &= (o["sep_au"] > 300) & (o["sep_au"] < 100000) & (o["Mt"] > 0.464) & (o["Mt"] < 4.31)
        th = o["th"]
        ok &= np.abs(p1 - p2) / np.hypot(e1, e2) < np.where(th < 4, 6.0, 3.0)
        dmu, sdmu = B.delta_mu_and_sigma(o["dE"], o["dN"], 0.0, 0.0, star["pmra_error1"], star["pmdec_error1"],
                                         star["pmra_error2"], star["pmdec_error2"])
        ok &= dmu < 0.44428 * p1 ** 1.5 * th ** -0.5 + 2 * sdmu
    return ok


# ---------------------------------------------------------------- twins as hypotheses inside sx1_run's conditioned sky
_boost_add_sx = SX.boost_add
TWPAR = {"A_TA": None}


def boost_add_asx(h, c, pool, oi, cu, cx):
    if h == "TA":     # added pm difference, sigma_mu = A (3"/theta) mas/yr per axis, velocity 4.74 sigma_mu d
        sv = TWPAR["A_TA"] * (3.0 / c["theta"]) * 4.74047 * c["d_pc"] / 1000.0
        return None, (sv * cx[:, 0], sv * cx[:, 1])
    if h == "TU":
        return CM.boost_of("H2_canonical", c, pool, oi), None
    if h == "TUp":
        return CM.boost_of("T_canonical", c, pool, oi), None
    if h == "TF":
        return np.full(len(c["sep_kAU"]), TF_FACTOR), None
    if h == "TD":     # distance-only artefact: pm errors x (1 + 0.5 d/250), as an added Gaussian of the missing variance
        f = 1 + 0.5 * c["d_pc"] / 250.0
        se = np.hypot(c["pme1"], c["pme2"]) * np.sqrt(f ** 2 - 1)
        sv = se * 4.74047 * c["d_pc"] / 1000.0
        return None, (sv * cx[:, 0], sv * cx[:, 1])
    if h == "TN":
        return None, None
    return _boost_add_sx(h, c, pool, oi, cu, cx)


SX.boost_add = boost_add_asx


# ---------------------------------------------------------------- samples
def load_sample(tag, cat, ext):
    rows = list(csv.DictReader(open(cat)))
    n = len(rows)
    fcol = lambda k: np.array([float(r[k]) for r in rows])
    c = {k: fcol(k) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance")}
    if tag == "U":
        assert np.all(c["d_pc"] < 250.0)
    else:
        assert np.all((c["d_pc"] >= 250.0) & (c["d_pc"] < 500.0))
    c["theta"] = fcol("theta_arcsec")
    sid1 = np.array([int(r["source_id1"]) for r in rows]); sid2 = np.array([int(r["source_id2"]) for r in rows])
    _, vt_d, _ = wbp.ingest_csv(cat)
    S = np.load(os.path.join(ext, "stage_A.npz"))
    sid = S["source_id"]; o_ = np.argsort(sid)
    cz = np.load(os.path.join(ext, "stage_G_corr_primary.npz")); cs_ = cz["source_id"]; co = np.argsort(cs_)
    kk = {t: o_[np.searchsorted(sid[o_], x)] for t, x in (("1", sid1), ("2", sid2))}
    for t, x in (("1", sid1), ("2", sid2)):
        assert np.all(sid[kk[t]] == x)
    star, extra = {}, {}
    for f in ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "pmra", "pmdec",
              "radial_velocity", "bp_rp", "ruwe", "ipd_frac_multi_peak", "ra", "dec"):
        col = S[f]
        for t in ("1", "2"):
            (star if f not in ("bp_rp", "ruwe", "ipd_frac_multi_peak", "ra", "dec") else extra)[f + t] = np.asarray(col[kk[t]], float)
        del col
    for t, x in (("1", sid1), ("2", sid2)):
        j = co[np.clip(np.searchsorted(cs_[co], x), 0, len(cs_) - 1)]
        have = cs_[j] == x
        star["r_pa" + t] = np.where(have, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(have, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
    del S, sid, o_
    c["pme1"] = np.hypot(star["pmra_error1"], star["pmdec_error1"]) / math.sqrt(2)
    c["pme2"] = np.hypot(star["pmra_error2"], star["pmdec_error2"]) / math.sqrt(2)
    r1, r2 = star["radial_velocity1"], star["radial_velocity2"]
    has_rv = np.isfinite(r1) | np.isfinite(r2)
    vr_meas = np.where(np.isfinite(r1) & np.isfinite(r2), 0.5 * (r1 + r2), np.where(np.isfinite(r1), r1, np.where(np.isfinite(r2), r2, 0.0)))
    GL = dict(c=c, star=star, n=n, has_rv=has_rv, vr_meas=vr_meas, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"))
    # test-2 variables
    eps = math.radians(23.4393)
    ra, de = np.radians(extra["ra1"]), np.radians(extra["dec1"])
    becl = np.degrees(np.arcsin(np.sin(de) * math.cos(eps) - np.cos(de) * math.sin(eps) * np.sin(ra)))
    var = dict(G_faint=np.maximum(star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]),
               bp_rp_red=np.fmax(extra["bp_rp1"], extra["bp_rp2"]),
               ruwe_max=np.maximum(extra["ruwe1"], extra["ruwe2"]),
               ipd_max=np.maximum(extra["ipd_frac_multi_peak1"], extra["ipd_frac_multi_peak2"]),
               abs_b=np.abs(c["b_gal"]), abs_ecl_lat=np.abs(becl),
               rel_plx_err=np.maximum(star["parallax_error1"] / star["parallax1"], star["parallax_error2"] / star["parallax2"]),
               dist=c["d_pc"])
    return dict(tag=tag, n=n, s=c["sep_kAU"], vt=vt_d, theta=c["theta"], d=c["d_pc"], var=var, GL=GL, sha=sha256(cat))


def install(smp, pools):
    SX.GL.clear(); SX.GL.update(smp["GL"]); SX.GL.update(pools)
    SX.cut_ok = _cut_ok_U if smp["tag"] == "U" else cut_ok_shell


# ---------------------------------------------------------------- cells
def sbin(s):
    return np.searchsorted(S_EDGES, s, "right") - 1


def tbin(t):
    return np.searchsorted(T_EDGES, t, "right") - 1


def cell_rb(s, vt, lab, nlab, modmed, boot=0, seedtag=None):
    """r_b per (s-bin, label) with label in 0..nlab-1 (theta bin or tercile): median(vt<VTCAP)/m_j - 1; optional bootstrap SD."""
    jb = sbin(s)
    ok = (vt < wbp.VTCAP) & (jb >= 0) & (jb < NS) & (lab >= 0)
    r = np.full((NS, nlab), np.nan); e = np.full((NS, nlab), np.nan); n = np.zeros((NS, nlab), int)
    for j in range(NS):
        for k in range(nlab):
            v = vt[ok & (jb == j) & (lab == k)]
            n[j, k] = len(v)
            if len(v) >= 2:
                r[j, k] = np.median(v) / modmed[j] - 1
                if boot:
                    rng = np.random.default_rng(list(seedtag) + [j, k])
                    idx = rng.integers(0, len(v), (boot, len(v)))
                    e[j, k] = np.median(v[idx], axis=1).std(ddof=1) / modmed[j]
    return r, e, n


def wls(y, sig, xs, groups):
    """y = c_group + slope * xs; returns slope, sigma (inflated by sqrt(chi2/dof) if > 1), sigma_raw, chi2, dof."""
    ok = np.isfinite(y) & np.isfinite(sig) & (sig > 0)
    y, sig, xs, groups = y[ok], sig[ok], xs[ok], np.asarray(groups)[ok]
    ug = sorted(set(groups.tolist()))
    X = np.zeros((len(y), len(ug) + 1))
    for i, g in enumerate(groups):
        X[i, ug.index(g)] = 1.0
    X[:, -1] = xs
    keep = X[:, :-1].sum(0) >= 1
    X = np.column_stack([X[:, :-1][:, keep], X[:, -1]])
    W = 1 / sig ** 2
    A = X.T @ (X * W[:, None])
    cov = np.linalg.pinv(A)
    b = cov @ (X.T @ (W * y))
    res = y - X @ b
    chi2 = float(np.sum(W * res ** 2)); dof = len(y) - X.shape[1]
    sr = float(math.sqrt(cov[-1, -1]))
    s_ = sr * math.sqrt(max(1.0, chi2 / dof)) if dof > 0 else sr
    return dict(slope=float(b[-1]), sigma=s_, sigma_raw=sr, chi2=chi2, dof=int(dof), ncell=int(len(y)))


def slopes(cells, D, sig):
    """(a) alpha at fixed AU and (b) beta at fixed angle over the fitted cells; D, sig dicts keyed by sample -> (NS, NT)."""
    y, s_, xt, xs, ga, gb = [], [], [], [], [], []
    for (tag, j, k), (mt, ms) in cells.items():
        y.append(D[tag][j, k]); s_.append(sig[tag][j, k]); xt.append(math.log10(mt / 10.0)); xs.append(math.log10(ms / 2.0))
        ga.append(f"{tag}s{j}"); gb.append(f"{tag}t{k}")
    y, s_, xt, xs = map(np.array, (y, s_, xt, xs))
    return dict(a=wls(y, s_, xt, ga), b=wls(y, s_, xs, gb))


def word(alpha, sa, beta, sb):
    za, zb = alpha / sa, beta / sb
    if abs(za) >= Z_PRES and abs(zb) < Z_ABS:
        w = "ANGLE-DRIVEN"
    elif abs(zb) >= Z_PRES and abs(za) < Z_ABS:
        w = "AU-DRIVEN, " + ("RISING" if beta > 0 else "FALLING")
    elif abs(za) >= Z_PRES and abs(zb) >= Z_PRES:
        w = "MIXED"
    else:
        w = "UNDECIDED" + (", FLAT IN BOTH" if abs(za) < Z_ABS and abs(zb) < Z_ABS else "")
    return w, za, zb


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--scr", required=True); ap.add_argument("--V", default="")
    a_ = ap.parse_args()
    scr = a_.scr; os.makedirs(scr, exist_ok=True)
    t0 = time.time()
    lines, RES = [], {"criteria_commit": "5cdba49597"}
    P = lambda s_="": (print(s_, flush=True), lines.append(s_))
    P("ASX1: the DR4 wide-binary excess against angular and physical separation (POST HOC, information only). " + HDR)
    samples = {"U": load_sample("U", CAT_U, EXT_U)}
    if a_.V and os.path.exists(a_.V):
        vcopy = os.path.join(scr, "asx1_sample_V_copy.csv")
        shutil.copyfile(a_.V, vcopy)
        samples["V"] = load_sample("V", vcopy, EXT_V)
        RES["V_source_sha256"] = sha256(a_.V)
        assert RES["V_source_sha256"] == samples["V"]["sha"]
    else:
        P("  sample V NOT PRESENT: primary word on U alone (criteria section 1 fallback)")
    TAGS = list(samples)
    for t in TAGS:
        sm = samples[t]
        P(f"  sample {t}: {sm['n']:,d} pairs, d {sm['d'].min():.1f}-{sm['d'].max():.1f} pc, sha256 {sm['sha'][:16]}")
    RES["samples"] = {t: dict(n=samples[t]["n"], sha256=samples[t]["sha"]) for t in TAGS}
    # model medians per coarse s-bin; KA
    skX, vtX, _ = SX.SM.extended_model("thermal")
    modmed = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(S_EDGES[:-1], S_EDGES[1:])])
    sU, vU = samples["U"]["s"], samples["U"]["vt"]
    ka_ref = dp8.sepbins_data(sU, vU, skX, vtX, edges=[0.3, 0.5])[0]["ratio"]
    ka_me = cell_rb(sU, vU, np.zeros(len(sU), int), 1, modmed)[0][0, 0]
    ka = ka_ref == ka_me
    P(f"  KA cell r_b on DR4SX1's 0.3-0.5 kAU bin equals sepbins_data's ratio exactly: {'PASS' if ka else 'FAIL'} ({ka_me:.6f} / {ka_ref:.6f})")
    del skX, vtX
    if not ka:
        raise SystemExit("KA failed")
    pools = dict(pool_thermal=nz.orbit_pool(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1)),
                 pool_flat=SX.orbit_pool_x(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), ecc="flat"))
    for f in SX.FOOTS:
        CM.a5()["solver_m1"](f)
    # ---- data cells (theta label), counts, fitted cells (>= NMIN in the data)
    data = {}
    cells = {}
    for t in TAGS:
        sm = samples[t]
        lab = tbin(sm["theta"])
        r, e, n = cell_rb(sm["s"], sm["vt"], lab, NT, modmed, NBOOT, (20261203, SIDX[t]))
        data[t] = dict(r=r, e=e, n=n, lab=lab)
        jb = sbin(sm["s"])
        for j in range(NS):
            for k in range(NT):
                if n[j, k] >= NMIN:
                    m = (jb == j) & (lab == k) & (sm["vt"] < wbp.VTCAP)
                    cells[(t, j, k)] = (float(np.median(sm["theta"][m])), float(np.median(sm["s"][m])))
    P(f"  fitted cells (>= {NMIN} pairs): {len(cells)} (" + ", ".join(f"{t} {sum(1 for c_ in cells if c_[0] == t)}" for t in TAGS) + ")")
    # ---- skies (per-pair mock s and vtilde, stored)
    sky = {}
    for t in TAGS:
        sm = samples[t]
        fp = os.path.join(scr, f"asx1_skies_{t}.npz")
        if os.path.exists(fp):
            z = np.load(fp); sky[t] = {h: (z[h + "_s"], z[h + "_v"]) for h in HYPS}
            P(f"  skies {t}: loaded from scratch")
            continue
        install(sm, pools)
        t1 = time.time()
        arr = {h: (np.empty((R, sm["n"]), np.float32), np.empty((R, sm["n"]), np.float32)) for h in HYPS}
        for k in range(R):
            base = SX.base_draws(SEED_SKY[t] + k)
            for vi, h in enumerate(HYPS):
                s_k, v_k, _ = SX.conditioned_sky(h, base, np.random.default_rng([SEED_SKY[t] + k, 77, vi]))
                arr[h][0][k] = s_k; arr[h][1][k] = v_k
            if (k + 1) % 16 == 0:
                P(f"    {t} sky {k + 1}/{R} ({time.time() - t1:.0f} s)")
        np.savez(fp, **{h + "_s": arr[h][0] for h in HYPS}, **{h + "_v": arr[h][1] for h in HYPS})
        sky[t] = arr
    # ---- Newton and template cell means
    def cell_means(t, h, lab, nlab):
        ss, vv = sky[t][h]
        A_ = np.array([cell_rb(ss[k].astype(float), vv[k].astype(float), lab, nlab, modmed)[0] for k in range(R)])
        return np.nanmean(A_, 0), np.nanstd(A_, 0, ddof=1)
    mean = {t: {} for t in TAGS}
    for t in TAGS:
        for h in HYPS:
            mean[t][h] = cell_means(t, h, data[t]["lab"], NT)
    D = {t: data[t]["r"] - mean[t]["H0"][0] for t in TAGS}
    SG = {t: np.sqrt(data[t]["e"] ** 2 + mean[t]["H0"][1] ** 2 / R) for t in TAGS}

    def full_reading(Dd, Sd, cl=None):
        cl = cells if cl is None else cl
        f = slopes(cl, Dd, Sd)
        sys_a = max(abs(slopes(cl, {t: mean[t][h][0] - mean[t]["H0"][0] for t in Dd}, Sd)["a"]["slope"]) for h in ("H0_flat", "H0_f1.3"))
        sys_b = max(abs(slopes(cl, {t: mean[t][h][0] - mean[t]["H0"][0] for t in Dd}, Sd)["b"]["slope"]) for h in ("H0_flat", "H0_f1.3"))
        sa = math.hypot(f["a"]["sigma"], sys_a); sb = math.hypot(f["b"]["sigma"], sys_b)
        w, za, zb = word(f["a"]["slope"], sa, f["b"]["slope"], sb)
        return dict(alpha=f["a"]["slope"], s_alpha_stat=f["a"]["sigma"], s_alpha_sys=sys_a, s_alpha=sa, z_alpha=za,
                    beta=f["b"]["slope"], s_beta_stat=f["b"]["sigma"], s_beta_sys=sys_b, s_beta=sb, z_beta=zb, word=w,
                    fit_a=f["a"], fit_b=f["b"])
    prim = full_reading(D, SG)
    RES["primary"] = prim
    per = {}
    for t in TAGS:
        per[t] = full_reading({t: D[t]}, {t: SG[t]}, {c_: v for c_, v in cells.items() if c_[0] == t})
    RES["per_sample"] = per
    # template-predicted slopes (with the data's weights)
    tmpl = {}
    for h in TEMPL:
        f = slopes(cells, {t: mean[t][h][0] - mean[t]["H0"][0] for t in TAGS}, SG)
        tmpl[h] = dict(alpha=f["a"]["slope"], beta=f["b"]["slope"])
    RES["template_slopes"] = tmpl
    # ---- g_N variant (information): beta on log10 median g_N of the cell (data pairs) instead of log s
    # ---- twins
    def measure_sky(t, s_k, v_k):
        r, e, _ = cell_rb(s_k, v_k, data[t]["lab"], NT, modmed, NBOOT, (20261203, SIDX[t], 9))
        return r - mean[t]["H0"][0], np.sqrt(e ** 2 + mean[t]["H0"][1] ** 2 / R)

    def twin_sky(t, h, seed):
        install(samples[t], pools)
        base = SX.base_draws(seed)
        s_k, v_k, _ = SX.conditioned_sky(h, base, np.random.default_rng([seed, 77, 0]))
        return s_k, v_k

    def pooled(Dd, Sd):
        y = np.array([Dd[c_[0]][c_[1], c_[2]] for c_ in cells]); s_ = np.array([Sd[c_[0]][c_[1], c_[2]] for c_ in cells])
        w = 1 / s_ ** 2
        return float(np.sum(w * y) / np.sum(w))
    # A_TA calibration on one mock sky (no data excess used)
    cal = {t: None for t in TAGS}
    lo_, hi_ = 0.0, 3.0
    zc = {}
    for t in TAGS:
        install(samples[t], pools)
        zc[t] = SX.base_draws(SEED_CAL + SIDX[t])
    for it in range(30):
        TWPAR["A_TA"] = 0.5 * (lo_ + hi_)
        Dd, Sd = {}, {}
        for t in TAGS:
            install(samples[t], pools)
            s_k, v_k, _ = SX.conditioned_sky("TA", dict((k, v.copy()) for k, v in zc[t].items()), np.random.default_rng([SEED_CAL, 77, SIDX[t]]))
            r, _, _ = cell_rb(s_k, v_k, data[t]["lab"], NT, modmed)
            Dd[t] = r - mean[t]["H0"][0]; Sd[t] = SG[t]
        pv = pooled(Dd, Sd)
        if pv > TA_TARGET:
            hi_ = TWPAR["A_TA"]
        else:
            lo_ = TWPAR["A_TA"]
        if hi_ - lo_ < 0.002:
            break
    P(f"  A_TA calibrated on mock sky {SEED_CAL}: {TWPAR['A_TA']:.4f} mas/yr at 3 arcsec (pooled planted excess {pv:+.4f}, target {TA_TARGET})")
    RES["A_TA"] = TWPAR["A_TA"]; RES["A_TA_pooled"] = pv
    tw = {}
    for j, h in enumerate(TWINS):
        reads = []
        for k in range(NTW):
            Dd, Sd = {}, {}
            for t in TAGS:
                s_k, v_k = twin_sky(t, h, SEED_TW + 100 * j + k + 10000 * SIDX[t])
                Dd[t], Sd[t] = measure_sky(t, s_k, v_k)
            rd = full_reading(Dd, Sd)
            reads.append(dict(word=rd["word"], alpha=rd["alpha"], z_alpha=rd["z_alpha"], beta=rd["beta"], z_beta=rd["z_beta"],
                              pooled=pooled(Dd, Sd)))
        tw[h] = reads
        P(f"  twin {h}: words " + "; ".join(x["word"] for x in reads))
    ta_ok = sum(1 for x in tw["TA"] if x["word"] == "ANGLE-DRIVEN" or (x["word"] == "MIXED" and abs(x["z_alpha"]) >= 2 * abs(x["z_beta"]))) >= 8
    tu_ok = sum(1 for x in tw["TU"] if x["word"].startswith("AU-DRIVEN")) >= 8
    tf_ok = sum(1 for x in tw["TF"] if not (x["word"].startswith("ANGLE") or x["word"].startswith("AU-") or x["word"] == "MIXED")) >= 8
    tn_ok = sum(1 for x in tw["TN"] if abs(x["z_alpha"]) < 2 and abs(x["z_beta"]) < 2) >= 8
    RES["twins"] = dict(reads=tw, TA=ta_ok, TU=tu_ok, TF=tf_ok, TN=tn_ok)
    # ---- data control C1: theta shuffled within (sample, s-bin)
    Dc, Sc, cells_c = {}, {}, {}
    rngc = np.random.default_rng(SEED_C1)
    for t in TAGS:
        sm = samples[t]
        th = sm["theta"].copy(); jb = sbin(sm["s"])
        for j in range(NS):
            ib = np.flatnonzero(jb == j); th[ib] = th[rngc.permutation(ib)]
        lab = tbin(th)
        r, e, n = cell_rb(sm["s"], sm["vt"], lab, NT, modmed, NBOOT, (20261203, SIDX[t], 7))
        mH, sH = cell_means(t, "H0", lab, NT)
        Dc[t] = r - mH; Sc[t] = np.sqrt(e ** 2 + sH ** 2 / R)
        for j in range(NS):
            for k in range(NT):
                if n[j, k] >= NMIN:
                    m = (jb == j) & (lab == k) & (sm["vt"] < wbp.VTCAP)
                    cells_c[(t, j, k)] = (float(np.median(th[m])), float(np.median(sm["s"][m])))
    fc = slopes(cells_c, Dc, Sc)
    c1 = abs(fc["a"]["slope"]) < 2 * fc["a"]["sigma"]
    RES["control_C1"] = dict(alpha=fc["a"]["slope"], sigma=fc["a"]["sigma"], passed=bool(c1))
    P(f"  control C1 (theta shuffled within s-bins): alpha {fc['a']['slope']:+.4f} +- {fc['a']['sigma']:.4f}: {'PASS' if c1 else 'FAIL'}")
    # ---- final word
    ok_all = ta_ok and tu_ok and tf_ok and tn_ok and c1
    final = prim["word"] if ok_all else f"NO WORD (twin/control failed: TA {ta_ok}, TU {tu_ok}, TF {tf_ok}, TN {tn_ok}, C1 {c1}); the rule alone gives {prim['word']}"
    RES["final_word"] = final
    # ---- test 2: terciles stratified at fixed s
    t2 = {}
    for vn in samples["U"]["var"]:
        labs = {}
        for t in TAGS:
            sm = samples[t]; x = sm["var"][vn]; jb = sbin(sm["s"])
            lab = np.full(sm["n"], -1)
            if vn == "ipd_max":
                lab = np.where(np.isfinite(x), np.clip(x, 0, 2).astype(int), -1)
            else:
                for j in range(NS):
                    ib = np.flatnonzero((jb == j) & np.isfinite(x))
                    if len(ib) < 3:
                        continue
                    q1, q2 = np.quantile(x[ib], [1 / 3, 2 / 3])
                    lab[ib] = np.where(x[ib] <= q1, 0, np.where(x[ib] <= q2, 1, 2))
            labs[t] = lab
        res_v = {k: [] for k in ["DATA"] + HYPS[1:]}
        vi_ = list(samples["U"]["var"]).index(vn)
        for q in range(3):
            ys, ss, th_ = [], [], {k: [] for k in HYPS[1:]}
            for t in TAGS:
                sm = samples[t]
                lq = np.where(labs[t] == q, 0, -1)
                mH, sH = cell_means(t, "H0", lq, 1)
                r, e, n = cell_rb(sm["s"], sm["vt"], lq, 1, modmed, NBOOT, (20261203, SIDX[t], 50 + vi_, q))
                ok = n[:, 0] >= NMIN
                ys += list((r[:, 0] - mH[:, 0])[ok]); ss += list(np.sqrt(e[:, 0] ** 2 + sH[:, 0] ** 2 / R)[ok])
                for key in HYPS[1:]:
                    th_[key] += list((cell_means(t, key, lq, 1)[0][:, 0] - mH[:, 0])[ok])
            ys, ss = np.array(ys), np.array(ss)
            if len(ys) == 0:
                for key in res_v:
                    res_v[key].append((float("nan"), float("nan")))
                continue
            w = 1 / ss ** 2   # the data's weights, for the data and every template alike
            res_v["DATA"].append((float(np.sum(w * ys) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))))
            for key in HYPS[1:]:
                res_v[key].append((float(np.sum(w * np.array(th_[key])) / np.sum(w)), 0.0))
        d0, d2 = res_v["DATA"][0], res_v["DATA"][2]
        trend = d2[0] - d0[0]; st = math.hypot(d0[1], d2[1])
        tr = {k: res_v[k][2][0] - res_v[k][0][0] for k in res_v if k != "DATA"}
        sys_t = max(abs(tr["H0_flat"]), abs(tr["H0_f1.3"]))
        stt = math.hypot(st, sys_t)
        fp_ = all(abs(trend - tr[k]) >= Z_T2 * stt for k in ("T_canonical", "T_alt", "H2_canonical", "H2_alt"))
        w2 = "ARTEFACT FINGERPRINT" if fp_ else ("NO TREND" if abs(trend) < 2 * stt else "UNDECIDED")
        t2[vn] = dict(terciles=res_v["DATA"], trend=trend, sigma_stat=st, sigma_sys=sys_t, sigma=stt, z=trend / stt,
                      template_trends=tr, word=w2)
    RES["test2"] = t2
    RES["wall_s"] = time.time() - t0
    # ---------------------------------------------------------------- print
    P("")
    P(f"WORD (test 1, {'U + V' if 'V' in TAGS else 'U alone'}, footing-free): {final}")
    P(f"  (a) angle at fixed AU: alpha = {prim['alpha']:+.4f} per decade of theta, sigma {prim['s_alpha']:.4f} (stat {prim['s_alpha_stat']:.4f}, "
      f"sys {prim['s_alpha_sys']:.4f}), z {prim['z_alpha']:+.2f}; chi2 {prim['fit_a']['chi2']:.1f} / {prim['fit_a']['dof']}")
    P(f"  (b) AU at fixed angle: beta = {prim['beta']:+.4f} per decade of s, sigma {prim['s_beta']:.4f} (stat {prim['s_beta_stat']:.4f}, "
      f"sys {prim['s_beta_sys']:.4f}), z {prim['z_beta']:+.2f}; chi2 {prim['fit_b']['chi2']:.1f} / {prim['fit_b']['dof']}")
    for t in TAGS:
        x = per[t]
        P(f"  {t} alone (information): alpha {x['alpha']:+.4f} +- {x['s_alpha']:.4f} (z {x['z_alpha']:+.2f}), beta {x['beta']:+.4f} +- "
          f"{x['s_beta']:.4f} (z {x['z_beta']:+.2f}): {x['word']}")
    P("  template-predicted slopes with the data's weights (alpha / beta): " +
      "; ".join(f"{h} {v['alpha']:+.4f} / {v['beta']:+.4f}" for h, v in tmpl.items()) + "; Newton, form B, LCDM 0 / 0")
    for t in TAGS:
        P(f"  cells {t}: Delta (sigma) [n]; rows s-bins {S_EDGES}, columns theta-bins {T_EDGES[:-1]} arcsec ('.' = fewer than {NMIN})")
        for j in range(NS):
            row = []
            for k in range(NT):
                n_ = data[t]["n"][j, k]
                row.append(f"{D[t][j, k]:+.3f}({D[t][j, k] / SG[t][j, k]:+.1f})[{n_}]" if n_ >= NMIN else ".")
            P(f"   {S_EDGES[j]:4.1f}-{S_EDGES[j + 1]:4.1f}: " + "  ".join(row))
    P("  twins (10 skies each): " + "; ".join(f"{h} pass {RES['twins'][h]}" for h in ("TA", "TU", "TF", "TN")))
    for h in TWINS:
        za = np.mean([x["z_alpha"] for x in tw[h]]); zb = np.mean([x["z_beta"] for x in tw[h]])
        P(f"    {h}: mean z_alpha {za:+.2f}, mean z_beta {zb:+.2f}, mean pooled planted Delta {np.mean([x['pooled'] for x in tw[h]]):+.4f}")
    P("")
    P("Test 2 (information; terciles stratified at fixed s; trend = top - bottom, pooled 0.3-30 kAU):")
    for vn, x in t2.items():
        P(f"  {vn:12s} terciles " + " ".join(f"{a:+.4f}+-{b:.4f}" for a, b in x["terciles"]) +
          f" | trend {x['trend']:+.4f} +- {x['sigma']:.4f} (z {x['z']:+.2f}) | T can {x['template_trends']['T_canonical']:+.4f}, "
          f"H2 can {x['template_trends']['H2_canonical']:+.4f} | {x['word']}")
    P(f"wall {time.time() - t0:.0f} s. " + HDR)

    def dflt(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        return float(o)
    RES["cells"] = {t: dict(Delta=D[t], sigma=SG[t], n=data[t]["n"], r=data[t]["r"], newton=mean[t]["H0"][0]) for t in TAGS}
    RES["cell_keys"] = [list(map(str, k)) + list(v) for k, v in cells.items()]
    json.dump(RES, open(os.path.join(HERE, "asx1_results.json"), "w"), indent=1, default=dflt)
    open(os.path.join(HERE, "asx1_results.out"), "w").write("\n".join(lines) + "\n")
    np.savez(os.path.join(scr, "asx1_cells_newton.npz"), **{f"{t}_H0": mean[t]["H0"][0] for t in TAGS}, **{f"{t}_H0sd": mean[t]["H0"][1] for t in TAGS})


if __name__ == "__main__":
    main()
