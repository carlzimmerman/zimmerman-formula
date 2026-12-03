#!/usr/bin/env python3
"""DR4CT1: does the DR4 wide-binary excess follow angular separation or physical separation? (FROZEN_CRITERIA.md, 5ea9ad0b41)

POST HOC, information only, no weight for any registered label.  Samples U (DR4SX1, d < 250 pc) and V (DR4UX1's shell
sample, sha256-checked copy), read-only.  ASX1's loaders and DR4SX1's conditioned Newton skies imported unchanged.
Per-pair scaled velocity x = vtilde / m_j (s-bin model median); Delta = median(x)_data - mean over 64 skies of median(x)_mock.
Maps, common-partition descriptions, decoupling test, collapse test, close bright-plus-faint excess, sky-isolated subset,
twins TT/TS/TC/TG/TD/TN.  kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.  No line here says data
confirm, support or rule out a theory.
  caffeinate -i nice -n 17 python3 -I -B ct1_run.py --scr <scratch dir> --V <path to ux1_sample_V.csv>
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math, os, time, warnings, zlib
import numpy as np
from scipy.stats import chi2 as CHI2
warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/ASX1_angle_vs_au_excess"))
import asx1_run as A  # noqa: E402  (imports DR4SX1's sx1_run and DR4CS1's mocks; read-only)
sys.path.pop(0)
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4FR1_magnitude_frame_term"))
import fr1_common as FC  # noqa: E402
sys.path.pop(0)
SX, CM, nz, wbp, dp8 = A.SX, A.CM, A.nz, A.wbp, A.dp8

SHA_V = "f1e214a6aaa8221a1621f4629e2184fb207a02c422473bdb0d4349fa330060a3"
S_EDGES = A.S_EDGES
NS = len(S_EDGES) - 1
TH_EDGES = [0.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 1e9]
DM_EDGES = [0.0, 1.0, 2.0, 4.0, 99.0]
GM_EDGES = [0.0, 13.0, 15.0, 16.0, 17.01]          # map (b)
GP_EDGES = [0.0, 15.0, 16.2, 99.0]                 # partition P_G
DSL = [0.0, 125.0, 190.0, 250.0, 310.0, 375.0, 440.0, 500.01]
NTH, NDM, NGM, NGP, NDS = len(TH_EDGES) - 1, len(DM_EDGES) - 1, len(GM_EDGES) - 1, len(GP_EDGES) - 1, len(DSL) - 1
R, NBOOT, NMIN, NMIN_C, NTW, MARGIN, PCOLL = 64, 100, 100, 150, 10, 9.0, 0.0455
SEED_SKY = {"U": 20261251000, "V": 20261252000}
SEED_TW = 20261254000
SIDX = {"U": 0, "V": 1}
ISO, ISO2 = 8.0, 16.0
TWINS = ["TT", "TS", "TC", "TG", "TD", "TN"]
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing. No line here says data confirm, support or rule out a theory."
VARS = ["ls", "lt", "ld", "gf", "dm", "lr"]
VNAME = dict(ls="s", lt="theta", ld="d", gf="G_faint", dm="|dG|", lr="RUWE")


# ---------------------------------------------------------------- planted twins (pure functions of one variable)
def boost_ct(h, c, pool, oi, cu, cx):
    if h == "TT":
        return 1.0 + 0.08 * np.sqrt(4.0 / c["theta"]), None
    if h == "TS":
        return 1.0 + 0.06 * (c["sep_kAU"] / 2.0) ** 0.3, None
    if h == "TD":
        return 1.0 + 0.12 * c["d_pc"] / 500.0, None
    if h == "TC":
        return A.boost_add_asx("COMP", c, pool, oi, cu, cx)
    if h == "TG":
        return A.boost_add_asx("H2_canonical", c, pool, oi, cu, cx)
    if h == "TN":
        return None, None
    return A.boost_add_asx(h, c, pool, oi, cu, cx)


SX.boost_add = boost_ct


def binl(x, edges):
    b = np.searchsorted(edges, x, "right") - 1
    return np.where((b >= 0) & (b < len(edges) - 1) & np.isfinite(x), b, -1)


def gmed(lab, x, nlab):
    """group medians of x by integer label (lab < 0 or non-finite x left out)."""
    m = (lab >= 0) & np.isfinite(x)
    l, xv = lab[m], x[m]
    o = np.lexsort((xv, l)); l, xv = l[o], xv[o]
    cnt = np.bincount(l, minlength=nlab)
    st = np.concatenate([[0], np.cumsum(cnt)[:-1]])
    med = np.full(nlab, np.nan)
    ok = cnt > 0
    lo, hi = st + (cnt - 1) // 2, st + cnt // 2
    med[ok] = 0.5 * (xv[lo[ok]] + xv[hi[ok]])
    return med, cnt


# ---------------------------------------------------------------- per-sample data and labels
def prepare(sm):
    st = sm["GL"]["star"]
    ext = A.EXT_U if sm["tag"] == "U" else A.EXT_V
    S = np.load(os.path.join(ext, "stage_A.npz"))
    sid = S["source_id"]; o = np.argsort(sid)
    import csv as _csv
    rows = list(_csv.DictReader(open(sm["cat"])))
    q = {}
    for t, key in (("1", "source_id1"), ("2", "source_id2")):
        x = np.array([int(r[key]) for r in rows])
        k = o[np.searchsorted(sid[o], x)]
        assert np.all(sid[k] == x)
        q["ruwe" + t] = np.asarray(S["ruwe"][k], float); q["ipd" + t] = np.asarray(S["ipd_frac_multi_peak"][k], float)
    g1, g2 = st["phot_g_mean_mag1"], st["phot_g_mean_mag2"]
    faint2 = g2 >= g1
    P = dict(s=sm["s"], v=sm["vt"], th=sm["theta"], d=sm["d"],
             gf=np.maximum(g1, g2), gb=np.minimum(g1, g2), dm=np.abs(g1 - g2),
             ruwe_max=np.maximum(q["ruwe1"], q["ruwe2"]),
             ruwe_f=np.where(faint2, q["ruwe2"], q["ruwe1"]), ruwe_b=np.where(faint2, q["ruwe1"], q["ruwe2"]),
             ipd_f=np.where(faint2, q["ipd2"], q["ipd1"]), ipd_b=np.where(faint2, q["ipd1"], q["ipd2"]))
    P["thb"] = binl(P["th"], TH_EDGES); P["dmb"] = binl(P["dm"], DM_EDGES); P["gmb"] = binl(P["gf"], GM_EDGES)
    P["gpb"] = binl(P["gf"], GP_EDGES); P["dsb"] = binl(P["d"], DSL)
    q1, q2 = np.quantile(P["ruwe_max"][np.isfinite(P["ruwe_max"])], [1 / 3, 2 / 3])
    P["rq_edges"] = [float(q1), float(q2)]
    P["rb"] = np.where(P["ruwe_max"] <= q1, 0, np.where(P["ruwe_max"] <= q2, 1, 2))
    M = FC.classes(P["gb"], P["gf"])
    P["cls"] = np.where(M["STRADDLE"], 0, 1)
    P["clean_f"] = (P["ruwe_f"] < 1.2) & (P["ipd_f"] == 0)
    P["cov"] = dict(lt=np.log10(P["th"]), ld=np.log10(P["d"]), gf=P["gf"], dm=P["dm"], lr=np.log10(P["ruwe_max"]))
    return P


def partitions(P):
    """label builders: name -> (nlab, f(sb) -> labels).  sb = s-bin array of the sky being measured."""
    dsb, thb, dmb, gmb, gpb, rb, cls, cf = P["dsb"], P["thb"], P["dmb"], P["gmb"], P["gpb"], P["rb"], P["cls"], P["clean_f"]
    iso, iso2 = P["th"] >= ISO, P["th"] >= ISO2

    def L(cond, val):
        return np.where(cond, val, -1)
    p0 = lambda sb: L((dsb >= 0) & (sb >= 0), dsb * NS + sb)
    return {
        "P0": (NDS * NS, p0),
        "P_G": (NDS * NS * NGP, lambda sb: L((p0(sb) >= 0) & (gpb >= 0), p0(sb) * NGP + gpb)),
        "P_dm": (NDS * NS * NDM, lambda sb: L((p0(sb) >= 0) & (dmb >= 0), p0(sb) * NDM + dmb)),
        "P_R": (NDS * NS * 3, lambda sb: L(p0(sb) >= 0, p0(sb) * 3 + rb)),
        "TH": (NTH, lambda sb: L((sb >= 0) & (thb >= 0), thb)),
        "SB": (NS, lambda sb: L(sb >= 0, sb)),
        "M_th_dm": (NTH * NDM, lambda sb: L((sb >= 0) & (thb >= 0) & (dmb >= 0), thb * NDM + dmb)),
        "M_th_gf": (NTH * NGM, lambda sb: L((sb >= 0) & (thb >= 0) & (gmb >= 0), thb * NGM + gmb)),
        "M_s_dm": (NS * NDM, lambda sb: L((sb >= 0) & (dmb >= 0), sb * NDM + dmb)),
        "C_th_dm": (NTH * NDM, lambda sb: L((sb >= 0) & (sb < 3) & (thb >= 0) & (dmb >= 0), thb * NDM + dmb)),
        "C_th_gf": (NTH * NGM, lambda sb: L((sb >= 0) & (sb < 3) & (thb >= 0) & (gmb >= 0), thb * NGM + gmb)),
        "C_s_dm": (NS * NDM, lambda sb: L((sb >= 0) & (sb < 3) & (dmb >= 0), sb * NDM + dmb)),
        "CLS": (4, lambda sb: L(sb >= 0, cls * 2 + (sb >= 3))),            # 0 STR close, 1 STR wide, 2 SAME close, 3 SAME wide
        "CLS_clean": (4, lambda sb: L((sb >= 0) & cf, cls * 2 + (sb >= 3))),
        "ISO": (NS, lambda sb: L((sb >= 0) & iso, sb)),
        "ISO16": (NS, lambda sb: L((sb >= 0) & iso2, sb)),
        "NISO": (NS, lambda sb: L((sb >= 0) & ~iso, sb)),
        "ISO_pool": (2, lambda sb: L(sb >= 0, np.where(iso, 0, 1))),
        "ALL": (1, lambda sb: L(sb >= 0, 0 * sb)),
    }


def xnorm(s, v, modmed):
    sb = binl(s, S_EDGES)
    ok = (sb >= 0) & (v < wbp.VTCAP)
    x = np.where(ok, v / modmed[np.clip(sb, 0, NS - 1)], np.nan)
    return np.where(ok, sb, -1), x


def measure(P, parts, s, v, modmed, boot, seedtag, names=None):
    """r = median(x) - 1 per label, counts, bootstrap SD, data-covariate medians (log s from the measured sky's s)."""
    sb, x = xnorm(s, v, modmed)
    out = {}
    for nm, (nlab, f) in parts.items():
        if names is not None and nm not in names:
            continue
        lab = f(sb)
        lab = np.where(np.isfinite(x), lab, -1)
        med, cnt = gmed(lab, x, nlab)
        r = med - 1
        e = np.full(nlab, np.nan)
        cov = {k: np.full(nlab, np.nan) for k in VARS}
        if boot:
            m = lab >= 0
            idx_all = np.flatnonzero(m)
            o = idx_all[np.argsort(lab[m], kind="stable")]
            st = np.concatenate([[0], np.cumsum(cnt)[:-1]])
            ls = np.log10(s)
            for k in range(nlab):
                if cnt[k] < 2:
                    continue
                ii = o[st[k]:st[k] + cnt[k]]
                xv = x[ii]
                rng = np.random.default_rng(list(seedtag) + [zlib.crc32(nm.encode()) % 100000, k])
                bi = rng.integers(0, len(xv), (NBOOT, len(xv)))
                e[k] = np.median(xv[bi], axis=1).std(ddof=1)
                cov["ls"][k] = np.median(ls[ii])
                for c_ in ("lt", "ld", "gf", "dm", "lr"):
                    cov[c_][k] = np.median(P["cov"][c_][ii])
        out[nm] = dict(r=r, n=cnt, e=e, cov=cov)
    return out


# ---------------------------------------------------------------- fits
def design(cov, vars_, quad=True, extra=None):
    cols = [np.ones(len(cov["ls"]))]
    for v in vars_:
        x = cov[v] - np.nanmean(cov[v])
        cols.append(x)
        if quad:
            cols.append(x ** 2)
    if extra is not None:
        cols = extra + cols[1:]
    return np.column_stack(cols)


def wfit(y, sig, X):
    w = 1 / sig ** 2
    A_ = X.T @ (X * w[:, None])
    b = np.linalg.lstsq(A_, X.T @ (w * y), rcond=None)[0]
    res = y - X @ b
    return float(np.sum(w * res ** 2)), int(len(y) - np.linalg.matrix_rank(X)), b


def cells_of(meas_by_sample, newton_by_sample, pname, nmin=NMIN):
    """stack the cells of partition pname over samples: Delta, sigma, covariates, sample tag, label."""
    rows = []
    for t in meas_by_sample:
        m, nw = meas_by_sample[t][pname], newton_by_sample[t][pname]
        D = m["r"] - nw["mean"]
        sg = np.sqrt(m["e"] ** 2 + nw["sd"] ** 2 / R)
        for k in range(len(D)):
            if m["n"][k] >= nmin and np.isfinite(D[k]) and np.isfinite(sg[k]) and sg[k] > 0:
                rows.append(dict(t=t, k=k, D=float(D[k]), sg=float(sg[k]), n=int(m["n"][k]), **{c: float(m["cov"][c][k]) for c in VARS}))
    return rows


ONE = {"P0": ["ls", "lt", "ld"], "P_G": ["ls", "lt", "ld", "gf"], "P_dm": ["ls", "lt", "ld", "dm"], "P_R": ["ls", "lt", "ld", "lr"]}
PAIRS = {"P0": [("lt", "ls"), ("lt", "ld"), ("ls", "ld")],
         "P_G": [("lt", "gf"), ("ls", "gf"), ("ld", "gf")],
         "P_dm": [("lt", "dm"), ("ls", "dm")],
         "P_R": [("lt", "lr"), ("ls", "lr")]}


def describe(rows, pname):
    y = np.array([r["D"] for r in rows]); sg = np.array([r["sg"] for r in rows])
    cov = {c: np.array([r[c] for r in rows]) for c in VARS}
    out = {"ncell": len(rows)}
    c0, d0, _ = wfit(y, sg, np.ones((len(y), 1)))
    out["const"] = dict(chi2=c0, dof=d0)
    for v in ONE[pname]:
        c1, d1, _ = wfit(y, sg, design(cov, [v]))
        out[v] = dict(chi2=c1, dof=d1, dchi2=c0 - c1)
    for a, b in PAIRS[pname]:
        c2, d2, _ = wfit(y, sg, design(cov, [a, b]))
        out[a + "+" + b] = dict(chi2=c2, dof=d2, dchi2=c0 - c2)
    if pname == "P0":   # within-slice information: slice intercepts + quadratic in x
        slab = np.array([f"{r['t']}{r['k'] // NS}" for r in rows])
        us = sorted(set(slab))
        Z = np.column_stack([(slab == u).astype(float) for u in us])
        for v in ("ls", "lt"):
            x = cov[v] - cov[v].mean()
            c3, d3, _ = wfit(y, sg, np.column_stack([Z, x, x ** 2]))
            out["slice+" + v] = dict(chi2=c3, dof=d3)
        c4, d4, _ = wfit(y, sg, Z)
        out["slice"] = dict(chi2=c4, dof=d4)
    return out


def collapse(meas, newton, pname):
    if not all(t in meas for t in ("U", "V")):
        return dict(p=float("nan"), k=0, chi2=float("nan"))
    a, b = meas["U"][pname], meas["V"][pname]
    Da = a["r"] - newton["U"][pname]["mean"]; Db = b["r"] - newton["V"][pname]["mean"]
    sa = np.sqrt(a["e"] ** 2 + newton["U"][pname]["sd"] ** 2 / R); sb_ = np.sqrt(b["e"] ** 2 + newton["V"][pname]["sd"] ** 2 / R)
    m = (a["n"] >= NMIN_C) & (b["n"] >= NMIN_C)
    k = int(m.sum())
    if k < 2:
        return dict(p=float("nan"), k=k, chi2=float("nan"), bins=[])
    c = float(np.sum((Da[m] - Db[m]) ** 2 / (sa[m] ** 2 + sb_[m] ** 2)))
    return dict(p=float(CHI2.sf(c, k)), k=k, chi2=c, bins=np.flatnonzero(m).tolist(),
                DU=Da[m].tolist(), DV=Db[m].tolist(), sU=sa[m].tolist(), sV=sb_[m].tolist())


def rule(meas, newton):
    des = {p: describe(cells_of(meas, newton, p), p) for p in ("P0", "P_G", "P_dm", "P_R")}
    p0 = des["P0"]
    Dts = p0["ls"]["chi2"] - p0["lt"]["chi2"]
    ct, cs_ = collapse(meas, newton, "TH"), collapse(meas, newton, "SB")
    ang = Dts >= MARGIN and p0["const"]["chi2"] - p0["lt"]["chi2"] >= MARGIN and ct["p"] >= PCOLL
    phy = Dts <= -MARGIN and p0["const"]["chi2"] - p0["ls"]["chi2"] >= MARGIN and cs_["p"] >= PCOLL
    carriers = {}
    mts = min(p0["lt"]["chi2"], p0["ls"]["chi2"])
    if p0["ld"]["chi2"] <= mts - MARGIN:
        carriers["d"] = mts - p0["ld"]["chi2"]
    for p, v in (("P_G", "gf"), ("P_dm", "dm"), ("P_R", "lr")):
        mm = min(des[p]["lt"]["chi2"], des[p]["ls"]["chi2"])
        if des[p][v]["chi2"] <= mm - MARGIN:
            carriers[VNAME[v]] = mm - des[p][v]["chi2"]
    if ang and not phy:
        w = "EXCESS FOLLOWS ANGULAR SEPARATION"
    elif phy and not ang:
        w = "EXCESS FOLLOWS PHYSICAL SEPARATION"
    elif carriers:
        best = max(carriers, key=carriers.get)
        w = f"EXCESS FOLLOWS NEITHER ({best} carries it" + (f"; also {', '.join(k for k in carriers if k != best)}" if len(carriers) > 1 else "") + ")"
    else:
        w = "UNDECIDED"
    return dict(word=w, Dts=Dts, collapse_theta=ct, collapse_s=cs_, carriers=carriers, des=des,
                d_margin_P0=mts - p0["ld"]["chi2"])


def pooled(meas, newton, t, pname, labs):
    m, nw = meas[t][pname], newton[t][pname]
    D = m["r"] - nw["mean"]; sg = np.sqrt(m["e"] ** 2 + nw["sd"] ** 2 / R)
    k = [j for j in labs if m["n"][j] >= NMIN and np.isfinite(D[j])]
    if not k:
        return float("nan"), float("nan"), 0
    w = 1 / sg[k] ** 2
    return float(np.sum(w * D[k]) / np.sum(w)), float(1 / math.sqrt(np.sum(w))), int(sum(m["n"][j] for j in k))


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--scr", required=True); ap.add_argument("--V", required=True)
    a_ = ap.parse_args()
    scr = a_.scr; os.makedirs(scr, exist_ok=True)
    t0 = time.time()
    L, RES = [], {"criteria_commit": "5ea9ad0b41"}
    Pp = lambda s_="": (print(s_, flush=True), L.append(s_))
    Pp("DR4CT1: the DR4 wide-binary excess against angular and physical separation (POST HOC, information only). " + HDR)
    assert A.sha256(a_.V) == SHA_V, "sample V copy does not match DR4UX1's committed sha256"
    smp = {"U": A.load_sample("U", A.CAT_U, A.EXT_U), "V": A.load_sample("V", a_.V, A.EXT_V)}
    smp["U"]["cat"], smp["V"]["cat"] = A.CAT_U, a_.V
    TAGS = ["U", "V"]
    PR = {t: prepare(smp[t]) for t in TAGS}
    PT = {t: partitions(PR[t]) for t in TAGS}
    for t in TAGS:
        Pp(f"  sample {t}: {smp[t]['n']:,d} pairs, sha256 {smp[t]['sha'][:16]}; RUWE_max tercile edges {PR[t]['rq_edges'][0]:.3f}, {PR[t]['rq_edges'][1]:.3f}")
    RES["samples"] = {t: dict(n=smp[t]["n"], sha256=smp[t]["sha"], ruwe_tercile_edges=PR[t]["rq_edges"]) for t in TAGS}
    skX, vtX, _ = SX.SM.extended_model("thermal")
    modmed = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(S_EDGES[:-1], S_EDGES[1:])])
    sU, vU = smp["U"]["s"], smp["U"]["vt"]
    ka_ref = dp8.sepbins_data(sU, vU, skX, vtX, edges=[0.3, 0.5])[0]["ratio"]
    sbU, xU = xnorm(sU, vU, modmed)
    ka_me = float(np.median(xU[sbU == 0]) - 1)
    ka = abs(ka_me - ka_ref) < 1e-12
    Pp(f"  KA r on U 0.3-0.5 kAU equals DR4SX1's sepbins_data ratio: {'PASS' if ka else 'FAIL'} ({ka_me:.12f} / {ka_ref:.12f}; |diff| {abs(ka_me - ka_ref):.1e})")
    RES["KA"] = dict(mine=ka_me, ref=ka_ref, passed=bool(ka))
    if not ka:
        raise SystemExit("KA failed")
    del skX, vtX
    pools = dict(pool_thermal=nz.orbit_pool(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1)),
                 pool_flat=SX.orbit_pool_x(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), ecc="flat"))
    for f in SX.FOOTS:
        CM.a5()["solver_m1"](f)
    # ---- Newton skies
    sky = {}
    for t in TAGS:
        fp = os.path.join(scr, f"ct1_skies_{t}.npz")
        if os.path.exists(fp):
            z = np.load(fp); sky[t] = (z["s"], z["v"]); Pp(f"  skies {t}: loaded from scratch"); continue
        A.install(smp[t], pools)
        ss = np.empty((R, smp[t]["n"]), np.float32); vv = np.empty((R, smp[t]["n"]), np.float32)
        for k in range(R):
            base = SX.base_draws(SEED_SKY[t] + k)
            s_k, v_k, _ = SX.conditioned_sky("H0", base, np.random.default_rng([SEED_SKY[t] + k, 77, 0]))
            ss[k], vv[k] = s_k, v_k
        np.savez(fp, s=ss, v=vv); sky[t] = (ss, vv)
        Pp(f"  skies {t}: {R} built ({time.time() - t0:.0f} s)")
    for t in TAGS:
        dl = np.abs(np.log10(sky[t][0][0].astype(float) / smp[t]["s"]))
        Pp(f"  mock vs data s ({t}, sky 0): median |log10 ratio| {np.median(dl):.4f}, 95th pct {np.quantile(dl, 0.95):.4f}")
    np.savez(os.path.join(scr, "ct1_data.npz"), **{f"{t}_{k}": PR[t][k] for t in TAGS for k in ("s", "v", "d", "th", "dsb")}, modmed=modmed)
    # ---- Newton cell means
    newton = {}
    for t in TAGS:
        acc = {nm: [] for nm in PT[t]}
        for k in range(R):
            mk = measure(PR[t], PT[t], sky[t][0][k].astype(float), sky[t][1][k].astype(float), modmed, False, ())
            for nm in acc:
                acc[nm].append(mk[nm]["r"])
        newton[t] = {nm: dict(mean=np.nanmean(np.array(v), 0), sd=np.nanstd(np.array(v), 0, ddof=1)) for nm, v in acc.items()}
    Pp(f"  Newton cell means done ({time.time() - t0:.0f} s)")
    # ---- data
    meas = {t: measure(PR[t], PT[t], PR[t]["s"], PR[t]["v"], modmed, True, (20261203, 51, SIDX[t])) for t in TAGS}
    Pp(f"  data cells done ({time.time() - t0:.0f} s)")

    def D_sig(t, nm):
        m, nw = meas[t][nm], newton[t][nm]
        return m["r"] - nw["mean"], np.sqrt(m["e"] ** 2 + nw["sd"] ** 2 / R), m["n"]
    # ---- maps
    Pp("")
    Pp("[maps] Delta (sigma) [n]; '.' = fewer than 100 pairs")
    MAPS = [("M_th_dm", "theta", TH_EDGES, "|dG|", DM_EDGES), ("M_th_gf", "theta", TH_EDGES, "G_faint", GM_EDGES),
            ("M_s_dm", "s kAU", S_EDGES, "|dG|", DM_EDGES), ("C_th_dm", "theta (close 0.3-2 kAU)", TH_EDGES, "|dG|", DM_EDGES),
            ("C_th_gf", "theta (close)", TH_EDGES, "G_faint", GM_EDGES), ("C_s_dm", "s kAU (close)", S_EDGES, "|dG|", DM_EDGES)]
    RES["maps"] = {}
    for nm, rn, re_, cn, ce in MAPS:
        nr, nc = len(re_) - 1, len(ce) - 1
        for t in TAGS:
            D, sg, n = D_sig(t, nm)
            RES["maps"][f"{t}|{nm}"] = dict(Delta=D.reshape(nr, nc).tolist(), sigma=sg.reshape(nr, nc).tolist(), n=n.reshape(nr, nc).tolist())
            Pp(f"  {t} {nm}: rows {rn} {re_[:-1]}, columns {cn} {ce[:-1]}")
            for i in range(nr):
                if nm.startswith("C_s") and i >= 3:
                    continue
                row = []
                for j in range(nc):
                    k = i * nc + j
                    row.append(f"{D[k]:+.3f}({D[k] / sg[k]:+.1f})[{n[k]}]" if n[k] >= NMIN else ".")
                Pp(f"    {re_[i]:6.1f}: " + "  ".join(row))
    # ---- descriptions and the word
    rd = rule(meas, newton)
    RES["rule"] = rd
    Pp("")
    Pp("[descriptions] chi2 / dof and Delta chi2 against a constant (one-variable: quadratic, 3 parameters; pairs: 5)")
    for p in ("P0", "P_G", "P_dm", "P_R"):
        de = rd["des"][p]
        Pp(f"  {p} ({de['ncell']} cells): constant {de['const']['chi2']:.1f}/{de['const']['dof']}; " +
           "; ".join(f"{('+'.join(VNAME[x] for x in k.split('+')))} {v['chi2']:.1f}/{v['dof']} (D {v['dchi2']:+.1f})"
                     for k, v in de.items() if k not in ("ncell", "const") and not k.startswith("slice")))
    p0 = rd["des"]["P0"]
    Pp(f"  within-slice information (P0): slice intercepts {p0['slice']['chi2']:.1f}/{p0['slice']['dof']}; + s {p0['slice+ls']['chi2']:.1f}; + theta {p0['slice+lt']['chi2']:.1f}")
    Pp(f"  DECOUPLING D_ts = chi2(s) - chi2(theta) on P0 = {rd['Dts']:+.2f} (positive favours theta; margin {MARGIN})")
    for nm, c in (("theta", rd["collapse_theta"]), ("s", rd["collapse_s"])):
        Pp(f"  collapse in {nm}: chi2 {c['chi2']:.1f} / {c['k']} common bins, p {c['p']:.4f} -> {'COLLAPSE' if c['p'] >= PCOLL else 'NO COLLAPSE'}")
        for i, b in enumerate(c.get("bins", [])):
            Pp(f"    bin {b}: U {c['DU'][i]:+.4f} +- {c['sU'][i]:.4f} | V {c['DV'][i]:+.4f} +- {c['sV'][i]:.4f}")
    Pp(f"  carriers beating both theta and s by >= {MARGIN}: {rd['carriers'] if rd['carriers'] else 'none'}; d margin on P0 {rd['d_margin_P0']:+.1f}")
    Pp(f"  the rule alone gives: {rd['word']}")
    # ---- section 6: close bright + faint
    Pp("")
    Pp("[close bright-plus-faint excess, 0.3-2 kAU]")
    rows = cells_of(meas, newton, "C_th_dm")
    y = np.array([r["D"] for r in rows]); sg = np.array([r["sg"] for r in rows])
    X = np.column_stack([np.ones(len(y)), np.array([r["lt"] for r in rows]), np.array([r["dm"] for r in rows])])
    w = 1 / sg ** 2
    cov = np.linalg.inv(X.T @ (X * w[:, None])); b = cov @ (X.T @ (w * y))
    chi = float(np.sum(w * (y - X @ b) ** 2)); dof = len(y) - 3
    infl = math.sqrt(max(1.0, chi / dof))
    eb = np.sqrt(np.diag(cov)) * infl
    sixfit = dict(a=b[0], b_logtheta=b[1], s_b=eb[1], c_dmag=b[2], s_c=eb[2], chi2=chi, dof=dof, ncell=len(y))
    Pp(f"  fit Delta = a + b log10 theta + c |dG| over {len(y)} close cells (U + V): b {b[1]:+.4f} +- {eb[1]:.4f} (z {b[1] / eb[1]:+.2f}), "
       f"c {b[2]:+.4f} +- {eb[2]:.4f} (z {b[2] / eb[2]:+.2f}); chi2 {chi:.1f}/{dof}")
    sig_ = (b[2] / eb[2] >= 2) and (b[1] / eb[1] <= -2)
    Pp(f"  neighbour signature (c > 0 and b < 0, each |z| >= 2): {'PRESENT' if sig_ else 'NOT SEEN'}")
    sixfit["signature"] = bool(sig_)
    cls_out = {}
    for nm in ("CLS", "CLS_clean"):
        for t in TAGS:
            D, sgc, n = D_sig(t, nm)
            cls_out[f"{t}|{nm}"] = dict(D=D.tolist(), s=sgc.tolist(), n=n.tolist())
        comb = {}
        for pool_i, pn in ((0, "close"), (1, "wide")):
            dd, ee = [], []
            for t in TAGS:
                D, sgc, n = D_sig(t, nm)
                diff = D[pool_i] - D[2 + pool_i]; er = math.hypot(sgc[pool_i], sgc[2 + pool_i])
                dd.append(diff); ee.append(er)
                Pp(f"  {nm:9s} {t} {pn}: STRADDLE {D[pool_i]:+.4f}+-{sgc[pool_i]:.4f} [{n[pool_i]}], SAME {D[2 + pool_i]:+.4f}+-{sgc[2 + pool_i]:.4f} [{n[2 + pool_i]}], diff {diff:+.4f} +- {er:.4f} (z {diff / er:+.2f})")
            ww = 1 / np.array(ee) ** 2
            cd = float(np.sum(ww * np.array(dd)) / ww.sum()); ce = float(1 / math.sqrt(ww.sum()))
            comb[pn] = (cd, ce)
            Pp(f"  {nm:9s} U+V {pn}: STRADDLE - SAME {cd:+.4f} +- {ce:.4f} (z {cd / ce:+.2f})")
        cls_out[nm + "_combined"] = comb
    # quality columns in close theta x dG cells (data only)
    Pp("  quality columns, close pairs (data only): fainter / brighter star median RUWE and fraction with ipd_frac_multi_peak > 0, per theta x |dG| cell (U+V)")
    qual = {}
    for i in range(NTH):
        row = []
        for j in range(NDM):
            mm = np.concatenate([(PR[t]["thb"] == i) & (PR[t]["dmb"] == j) & (PR[t]["s"] >= 0.3) & (PR[t]["s"] < 2.0) for t in TAGS])
            rf = np.concatenate([PR[t]["ruwe_f"] for t in TAGS])[mm]; rb_ = np.concatenate([PR[t]["ruwe_b"] for t in TAGS])[mm]
            pf = np.concatenate([PR[t]["ipd_f"] for t in TAGS])[mm]; pb = np.concatenate([PR[t]["ipd_b"] for t in TAGS])[mm]
            if mm.sum() >= NMIN:
                qual[f"{i},{j}"] = dict(n=int(mm.sum()), ruwe_f=float(np.median(rf)), ruwe_b=float(np.median(rb_)),
                                        ipd_f=float(np.mean(pf > 0)), ipd_b=float(np.mean(pb > 0)))
                q = qual[f"{i},{j}"]
                row.append(f"{q['ruwe_f']:.3f}/{q['ruwe_b']:.3f} {q['ipd_f']:.3f}/{q['ipd_b']:.3f}")
            else:
                row.append(".")
        Pp(f"    theta {TH_EDGES[i]:5.1f}: " + " | ".join(row))
    RES["close"] = dict(fit=sixfit, classes=cls_out, quality=qual)
    # ---- section 7: sky-isolated (r_b side)
    Pp("")
    Pp(f"[sky-isolated subset, theta >= {ISO:.0f} arcsec (theta >= {ISO2:.0f} information)]")
    iso_out = {}
    for t in TAGS:
        for nm in ("ALL", "ISO", "ISO16", "NISO"):
            labs = [0] if nm == "ALL" else list(range(NS))
            if nm == "ALL":
                fo = pooled(meas, newton, t, "SB", list(range(NS)))
                cl = pooled(meas, newton, t, "SB", [0, 1, 2]); wd = pooled(meas, newton, t, "SB", [3, 4, 5])
            else:
                fo = pooled(meas, newton, t, nm, labs)
                cl = pooled(meas, newton, t, nm, [0, 1, 2]); wd = pooled(meas, newton, t, nm, [3, 4, 5])
            okr = cl[2] >= NMIN_C and wd[2] >= NMIN_C
            rise = (wd[0] - cl[0], math.hypot(wd[1], cl[1])) if okr else (float("nan"), float("nan"))
            iso_out[f"{t}|{nm}"] = dict(offset=fo, close=cl, wide=wd, rise=rise)
            Pp(f"  {t} {nm:5s}: offset {fo[0]:+.4f} +- {fo[1]:.4f} [{fo[2]}]; close {cl[0]:+.4f} +- {cl[1]:.4f} [{cl[2]}]; wide {wd[0]:+.4f} +- {wd[1]:.4f} [{wd[2]}]; "
               + (f"rise {rise[0]:+.4f} +- {rise[1]:.4f}" if okr else "rise not defined"))
    RES["iso"] = iso_out
    # ---- twins
    Pp("")
    Pp(f"[twins] {NTW} skies each, U + V, full rule")
    tw = {}
    for j, h in enumerate(TWINS):
        reads = []
        for k in range(NTW):
            mt = {}
            for t in TAGS:
                A.install(smp[t], pools)
                seed = SEED_TW + 100 * j + k + 10000 * SIDX[t]
                base = SX.base_draws(seed)
                s_k, v_k, _ = SX.conditioned_sky(h, base, np.random.default_rng([seed, 77, 0]))
                mt[t] = measure(PR[t], PT[t], s_k, v_k, modmed, True, (20261203, 52, SIDX[t], j, k),
                                names=("P0", "P_G", "P_dm", "P_R", "TH", "SB"))
            r_ = rule(mt, newton)
            pl = np.mean([pooled(mt, newton, t, "SB", list(range(NS)))[0] for t in TAGS])
            reads.append(dict(word=r_["word"], Dts=r_["Dts"], p_theta=r_["collapse_theta"]["p"], p_s=r_["collapse_s"]["p"],
                              d_margin=r_["d_margin_P0"], carriers=r_["carriers"], pooled=float(pl)))
        tw[h] = reads
        Pp(f"  {h}: D_ts " + ", ".join(f"{x['Dts']:+.0f}" for x in reads))
        Pp(f"      words: " + "; ".join(x["word"].replace("EXCESS FOLLOWS ", "") for x in reads))
        Pp(f"      mean pooled planted Delta {np.mean([x['pooled'] for x in reads]):+.4f}; mean p_theta {np.nanmean([x['p_theta'] for x in reads]):.3f}, mean p_s {np.nanmean([x['p_s'] for x in reads]):.3f}; mean d margin {np.mean([x['d_margin'] for x in reads]):+.1f}")
    isA = lambda x: x["word"].startswith("EXCESS FOLLOWS ANGULAR")
    isP = lambda x: x["word"].startswith("EXCESS FOLLOWS PHYSICAL")
    passes = dict(TT=sum(map(isA, tw["TT"])) >= 8, TS=sum(map(isP, tw["TS"])) >= 8, TC=sum(map(isP, tw["TC"])) >= 8,
                  TG=sum(map(isP, tw["TG"])) >= 8,
                  TD=sum(1 for x in tw["TD"] if not isA(x) and not isP(x)) >= 8 and sum(1 for x in tw["TD"] if x["d_margin"] >= MARGIN) >= 8,
                  TN=sum(1 for x in tw["TN"] if not isA(x) and not isP(x)) >= 8)
    Pp("  passes: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in passes.items()))
    RES["twins"] = dict(reads=tw, passes=passes)
    RES["wall_s"] = time.time() - t0
    # ---- store the P0 table for the second path and TM
    p0tab = {t: dict(D=(meas[t]["P0"]["r"] - newton[t]["P0"]["mean"]).tolist(),
                     sigma=np.sqrt(meas[t]["P0"]["e"] ** 2 + newton[t]["P0"]["sd"] ** 2 / R).tolist(),
                     n=meas[t]["P0"]["n"].tolist()) for t in TAGS}
    RES["P0_table"] = p0tab
    Pp(f"wall {time.time() - t0:.0f} s. " + HDR)

    def dflt(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        return float(o)
    json.dump(RES, open(os.path.join(HERE, "ct1_results.json"), "w"), indent=1, default=dflt)
    open(os.path.join(HERE, "ct1_results.out"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
