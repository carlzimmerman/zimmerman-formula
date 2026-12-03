#!/usr/bin/env python3
"""DR4UX2 measurement, skies, families, fits, words and twins (criteria FROZEN_CRITERIA.md, committed alone first as c437093498).

POST HOC, information only.  Samples: V (250-500 pc shell with R_chance < 0.01 at every separation, ux2_build.py) and U
(DR4SX1's sample U, read-only).  Machinery imported, never edited: DR4SX1's sx1_run (conditioned skies), DR4SR1's sr1_skies
(templates), DR4UX1's cut_ok_shell (the shell's conditioning window).  Module globals swapped in memory per sample (GL, cut_ok)
and boost_add wrapped in memory for this lane's hypotheses (families, RV variants, twins).
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B ux2_run.py
"""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4UX1_union_rise_with_separation"))
import ux1_run as UR  # noqa: E402  (imports sr1_skies -> sx1_run; sets SR.cut_ok to the shell window and wraps boost_add)
sys.path.pop(0)
SK, SR = UR.SK, UR.SR
CM, H, wbp, nz = SR.CM, SR.H, SR.wbp, SR.nz
from scipy.stats import chi2 as CHI2  # noqa: E402

SEXT = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")
EXTU = SR.EXT
SX1 = os.path.join(ROOT, "closure_2026_12_03/DR4SX1_rb_outside_2_30_kau")
EI = SR.EDGES_I                       # 16 bins
NB = len(EI) - 1
MIDI, FARI = list(range(5, 12)), list(range(12, 16))
GROW = list(range(5, 16))             # 2-100 kAU
ALLI = list(range(16))
R_MAIN, R_FAM, N_TW, N_BOOT = 64, 64, 20, 400
SEED_V, SEED_U, SEED_FAM, SEED_TW = 20261223000, 20261205000, 20261223100, 20261223900
SEED_BOOT = {"V": 20261223500, "U": 20261223501, "Vz": 20261223502}
FOOTS = ("canonical", "alt")
GAM = [1.000, 1.025, 1.050, 1.075, 1.100, 1.1375, 1.175, 1.225, 1.300, 1.400]
SIG = [0.0, 0.025, 0.05, 0.075, 0.10, 0.14, 0.20, 0.30, 0.40]
FRAC = [0.5, 1.0]
THAT = {"canonical": 1.1375, "alt": 1.1575}
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."
MAIN_H = ["H0", "H0_noP", "H0_rvmod", "H0_rv5", "TP6_canonical", "TP6_alt", "T_canonical", "T_alt", "H2_canonical", "H2_alt", "COMP"]
LNAMES = ["L|1.0000"] + [f"L|{g:.4f}|{f}" for f in FOOTS for g in GAM[1:]]
VNAMES = ["V|0.000|1.0"] + [f"V|{s:.3f}|{fr}" for fr in FRAC for s in SIG[1:]]
FAM_H = ["H0"] + LNAMES + VNAMES
TW_H = ["TWL|canonical", "TWL|alt", "TWV1", "TWV2", "TWN", "TWN0"]


def law_gamma(c, pool, oi, g, foot):
    a0 = H.FOOT[foot]
    Mt = (c["M1_msun"] + c["M2_msun"]) * SR.MSUN
    r3 = CM.r3d_of(c, pool, oi)
    return wbp.gamma_of_y(SR.G * Mt / r3 ** 2 / a0, g, wbp.y_extN(a0))


_prev_boost = SR.boost_add


def boost_add(h, c, pool, oi, cu, cx):
    n = len(c["sep_kAU"])
    if h.startswith("L|"):
        p = h.split("|")
        if len(p) == 2:
            return np.ones(n), None
        return law_gamma(c, pool, oi, float(p[1]), p[2]), None
    if h.startswith("V|"):
        _, s, fr = h.split("|")
        m = (cu < float(fr)).astype(float)
        return None, (float(s) * m * cx[:, 0], float(s) * m * cx[:, 1])
    if h in ("H0_noP", "H0_rvmod", "H0_rv5", "TWN0"):
        return None, None
    if h.startswith("TWL|"):
        f = h.split("|")[1]
        return SK.BASE_SCALE * law_gamma(c, pool, oi, THAT[f], f), None
    if h == "TWV1":
        m = (cu < SR.COMP_FRAC).astype(float)
        return np.full(n, SK.BASE_SCALE), (SR.COMP_SIG * m * cx[:, 0], SR.COMP_SIG * m * cx[:, 1])
    if h == "TWV2":
        return None, (SR.TW2_SIG * cx[:, 0], SR.TW2_SIG * cx[:, 1])
    if h == "TWN":
        return np.full(n, SK.BASE_SCALE), None
    return _prev_boost(h, c, pool, oi, cu, cx)


SR.boost_add = boost_add
CUT_SHELL = UR.cut_ok_shell


def cut_ok_u(o, star):
    """DR4SX1's cut_ok (d < 250) -- the function object it defined, recovered from its module source without re-running it."""
    return _CUT_U(o, star)


def _load_sx1_cut():
    src = open(os.path.join(SX1, "sx1_run.py")).read()
    i0 = src.index("def cut_ok(o, star):"); i1 = src.index("# ----", i0)
    ns = {"np": np, "B": SR.B}
    exec(compile(src[i0:i1], "<sx1_run.cut_ok>", "exec"), ns)
    return ns["cut_ok"]


_CUT_U = _load_sx1_cut()


# ---------------------------------------------------------------- sample state
def load_sample(name, cat, ext, lo, hi):
    rows = list(csv.DictReader(open(cat)))
    n = len(rows)
    fcol = lambda k: np.array([float(r[k]) for r in rows])
    c = {k: fcol(k) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance")}
    assert np.all((c["d_pc"] >= lo) & (c["d_pc"] < hi)), f"a pair outside the window in {name}"
    sid1 = np.array([int(r["source_id1"]) for r in rows]); sid2 = np.array([int(r["source_id2"]) for r in rows])
    th, ruwe_max = fcol("theta_arcsec"), fcol("ruwe_max")
    Rt = fcol("R_true") if "R_true" in rows[0] else c["R_chance"]
    _, vt, _ = wbp.ingest_csv(cat)
    Sz = np.load(os.path.join(ext, "stage_A.npz"))
    sid = Sz["source_id"]; o_ = np.argsort(sid)
    cz = np.load(os.path.join(ext, "stage_G_corr_primary.npz")); cs_ = cz["source_id"]; co = np.argsort(cs_)
    star = {}
    kk = {t: o_[np.searchsorted(sid[o_], x)] for t, x in (("1", sid1), ("2", sid2))}
    for t, x in (("1", sid1), ("2", sid2)):
        assert np.all(sid[kk[t]] == x)
    for f in ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "pmra", "pmdec", "radial_velocity"):
        col = Sz[f]
        for t in ("1", "2"):
            star[f + t] = np.asarray(col[kk[t]], float)
        del col
    for t, x in (("1", sid1), ("2", sid2)):
        j = co[np.clip(np.searchsorted(cs_[co], x), 0, len(cs_) - 1)]
        have = cs_[j] == x
        star["r_pa" + t] = np.where(have, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(have, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
    del sid, o_, Sz
    r1, r2 = star["radial_velocity1"], star["radial_velocity2"]
    has_rv = np.isfinite(r1) | np.isfinite(r2)
    vr_meas = np.where(np.isfinite(r1) & np.isfinite(r2), 0.5 * (r1 + r2), np.where(np.isfinite(r1), r1, np.where(np.isfinite(r2), r2, 0.0)))
    st = dict(c=c, star=star, n=n, has_rv=has_rv, vr_meas=vr_meas, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"))
    return dict(name=name, cat=cat, n=n, s=c["sep_kAU"], vt=vt, th=th, ruwe=ruwe_max, R=Rt, state=st,
                cut=CUT_SHELL if lo >= 250 else cut_ok_u, sha=H.sha256(cat))


def activate(smp, subsets):
    for k in ("c", "star", "n", "has_rv", "vr_meas", "L1", "L2"):
        SR.GL.pop(k, None)
    SR.GL.update(smp["state"])
    SR.GL["subsets"] = subsets
    SR.cut_ok = smp["cut"]


def rbI(s, vt, m):
    return SR.rb_fast(s, vt, m, SR.GL["modmed_I"], EI)


def run_skies(smp, subsets, hyps, seeds, tag):
    """conditioned skies; one redraw stream per sky shared by every hypothesis (common random numbers; H0 equals DR4SX1's)."""
    activate(smp, subsets)
    out = {sn: {h: [] for h in hyps} for sn in subsets}
    has0, vr0 = SR.GL["has_rv"], SR.GL["vr_meas"]
    for sd in seeds:
        base = SR.base_draws(sd)
        for h in hyps:
            if h == "H0_rvmod":
                SR.GL["has_rv"] = np.zeros(smp["n"], bool)
            elif h == "H0_rv5":
                SR.GL["vr_meas"] = vr0 + 5.0 * np.random.default_rng([sd, tag, 5]).standard_normal(smp["n"])
            sk, vt, _ = SR.conditioned_sky(h, base, np.random.default_rng([sd, tag, 0]))
            SR.GL["has_rv"], SR.GL["vr_meas"] = has0, vr0
            for sn, m in subsets.items():
                out[sn][h].append(rbI(sk, vt, m))
    return {sn: {h: np.array(v) for h, v in d.items()} for sn, d in out.items()}


def cached(name, fn):
    p = os.path.join(WORK, name)
    if os.path.exists(p):
        z = np.load(p); d = {}
        for k in z.files:
            sn, h = k.split("#"); d.setdefault(sn, {})[h] = z[k]
        return d
    d = fn()
    np.savez(p, **{f"{sn}#{h}": v for sn, dd in d.items() for h, v in dd.items()})
    return d


# ---------------------------------------------------------------- statistics
def wpool(d, s, idx):
    d, s = np.asarray(d, float)[idx], np.asarray(s, float)[idx]
    ok = np.isfinite(d) & np.isfinite(s) & (s > 0)
    w = 1 / s[ok] ** 2
    return float(np.sum(d[ok] * w) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))


def comb(xs):
    w = np.array([1 / s ** 2 for _, s in xs]); v = np.array([x for x, _ in xs])
    xc = float(np.sum(w * v) / np.sum(w)); sc = float(1 / math.sqrt(np.sum(w)))
    c2 = float(np.sum((v - xc) ** 2 * w))
    return dict(value=xc, sigma=sc, chi2=c2, p=float(CHI2.sf(c2, len(xs) - 1)), z_V_minus_U=(xs[1][0] - xs[0][0]) / math.hypot(xs[0][1], xs[1][1]),
                w=(w / w.sum()).tolist())


def gls_offset(y, S, C, idx):
    """min over a free flat offset b of (y - S - b)^T C^-1 (y - S - b) on bins idx; returns chi2, b."""
    yy = (y - S)[idx]; Ci = np.linalg.inv(C[np.ix_(idx, idx)]); one = np.ones(len(idx))
    b = float(one @ Ci @ yy / (one @ Ci @ one))
    r = yy - b
    return float(r @ Ci @ r), b


def gls_free(y, S, C, idx):
    """offset b and amplitude A free: returns chi2, b, A, sA."""
    yy = y[idx]; Ci = np.linalg.inv(C[np.ix_(idx, idx)])
    X = np.array([np.ones(len(idx)), S[idx]]).T
    Cov = np.linalg.inv(X.T @ Ci @ X); p = Cov @ X.T @ Ci @ yy
    r = yy - X @ p
    return float(r @ Ci @ r), float(p[0]), float(p[1]), float(math.sqrt(Cov[1, 1]))


def excess_word(F, s, F_BL):
    if F >= 3 * s:
        return "FAR EXCESS PRESENT"
    if abs(F) < 2 * s and abs(F - F_BL) >= 3 * s:
        return "NO FAR EXCESS"
    return "UNDECIDED"


def family_tables(sh, cs):
    """fine-grid shapes and shape covariances: law per footing (gamma), velocity per fraction (sigma)."""
    fam = {}
    for f in FOOTS:
        names = ["L|1.0000"] + [f"L|{g:.4f}|{f}" for g in GAM[1:]]
        fam[f"L|{f}"] = (np.array(GAM), names)
    for fr in FRAC:
        names = ["V|0.000|1.0"] + [f"V|{s:.3f}|{fr}" for s in SIG[1:]]
        fam[f"V|{fr}"] = (np.array(SIG), names)
    out = {}
    for k, (grid, names) in fam.items():
        step = 0.0025
        fine = np.round(np.arange(grid[0], grid[-1] + step / 2, step), 6)
        S = np.array([[np.interp(x, grid, [sh[nm][b] for nm in names]) for b in range(NB)] for x in fine])
        near = [names[int(np.argmin(np.abs(grid - x)))] for x in fine]
        out[k] = dict(theta=fine, S=S, CS=[cs[nm] for nm in near])
    return out


def family_fit(Ds, Cbases, fts, fam_key_list, idx):
    """joint over samples (list): theta shared, one offset per sample. Returns best chi2 and theta (and which family key)."""
    best = (np.inf, None, None, None)
    for fk in fam_key_list:
        th = fts[0][fk]["theta"]
        for i in range(len(th)):
            c2 = 0.0; bs = []
            for D, Cb, ft in zip(Ds, Cbases, fts):
                x, b = gls_offset(D, ft[fk]["S"][i], Cb + ft[fk]["CS"][i], idx)
                c2 += x; bs.append(b)
            if c2 < best[0]:
                best = (c2, float(th[i]), fk, bs)
    return dict(chi2=best[0], theta=best[1], fam=best[2], b=best[3])


def growth_word(fL, fV, dofL, dofV):
    d = fV["chi2"] - fL["chi2"]
    pL, pV = float(CHI2.sf(fL["chi2"], dofL)), float(CHI2.sf(fV["chi2"], dofV))
    if d >= 4 and pL >= 0.01:
        w = "GROWTH LIKE A LAW"
    elif d <= -4 and pV >= 0.01:
        w = "GROWTH LIKE ADDED VELOCITY"
    else:
        w = "UNDECIDED" + (" (neither family fits)" if pL < 0.01 and pV < 0.01 else "")
    return dict(word=w, Delta=d, pL=pL, pV=pV)


# ---------------------------------------------------------------- main
def main():
    t0 = time.time()
    lines, RES = [], {"criteria_commit": "c437093498"}
    P = lambda s_="": (print(s_, flush=True), lines.append(s_))
    P("DR4UX2: far pool 30-100 kAU, shell V (R cut) and 250 pc U (POST HOC, information only). " + HDR)
    GL = SR.GL
    skX, vtX, _ = SR.SM.extended_model("thermal")
    GL.update(skX=skX, vtX=vtX)
    GL["modmed_I"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(EI[:-1], EI[1:])])
    GL["modmed_W"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(SR.EDGES_W[:-1], SR.EDGES_W[1:])])
    del skX, vtX
    GL["pool_thermal"] = nz.orbit_pool(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
    GL["pool_flat"] = SR.orbit_pool_x(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), ecc="flat")
    for f in FOOTS:
        CM.a5()["solver_m1"](f)
    V = load_sample("V", os.path.join(WORK, "ux2_sample_V.csv"), SEXT, 250.0, 500.0)
    U = load_sample("U", SR.CATU, EXTU, 0.0, 250.0)
    Vz = load_sample("Vz", os.path.join(WORK, "ux2_sample_V_noR.csv"), SEXT, 250.0, 500.0)
    assert U["sha"].startswith("d33195d271bf28f6"), "sample U changed"
    P(f"  V {V['n']:,d} pairs (R < 0.01 at every separation; sha256 {V['sha'][:16]}); U {U['n']:,d} (sha256 {U['sha'][:16]}); "
      f"V without the R cut {Vz['n']:,d}")
    RES["samples"] = {k: dict(n=x["n"], sha256=x["sha"]) for k, x in (("V", V), ("U", U), ("Vz", Vz))}
    subs = {"V": {"all": np.ones(V["n"], bool), "clean": V["ruwe"] <= SR.RUWE_EDGES[0], "top": V["ruwe"] > SR.RUWE_EDGES[1],
                  "th4": V["th"] >= 4.0},
            "U": {"all": np.ones(U["n"], bool)},
            "Vz": {"all": np.ones(Vz["n"], bool), "R001": Vz["R"] < 0.001, "R01": Vz["R"] < 0.01, "R1": Vz["R"] < 0.1}}
    KC = int(subs["Vz"]["R01"].sum()) == V["n"]
    P(f"  KC: V without the R cut restricted to R < 0.01 has as many pairs as V: {KC}")
    # ---- measured + bootstrap
    meas, boot = {}, {}
    for smp in (V, U, Vz):
        nm = smp["name"]
        meas[nm] = {sn: rbI(smp["s"], smp["vt"], m) for sn, m in subs[nm].items()}
        bp = os.path.join(WORK, f"ux2_boot_{nm}.npz")
        if os.path.exists(bp):
            boot[nm] = dict(np.load(bp))
        else:
            rng = np.random.default_rng(SEED_BOOT[nm]); bd = {}
            for sn, m in subs[nm].items():
                idx = np.flatnonzero(m); Bm = np.empty((N_BOOT, NB))
                for k in range(N_BOOT):
                    j = idx[rng.integers(0, len(idx), len(idx))]
                    Bm[k] = SR.rb_fast(smp["s"][j], smp["vt"][j], np.ones(len(j), bool), GL["modmed_I"], EI)
                bd[sn] = Bm
            np.savez(bp, **bd); boot[nm] = bd
    cnt = {nm: [int(np.sum((x["s"] >= lo) & (x["s"] < hi) & (x["vt"] < wbp.VTCAP))) for lo, hi in zip(EI[:-1], EI[1:])]
           for nm, x in (("V", V), ("U", U))}
    k5 = np.array_equal(meas["U"]["all"], np.array(json.load(open(os.path.join(SX1, "sx1_results.json")))["measured"]["all_I"]["rb"], float))
    P(f"  K5 U's measured r_b on the information edges equals DR4SX1's: {k5}")
    # ---- skies
    t1 = time.time()
    M = {"V": cached("ux2_main_V.npz", lambda: run_skies(V, subs["V"], MAIN_H, [SEED_V + k for k in range(R_MAIN)], 77)),
         "U": cached("ux2_main_U.npz", lambda: run_skies(U, subs["U"], MAIN_H, [SEED_U + k for k in range(R_MAIN)], 77)),
         "Vz": cached("ux2_main_Vz.npz", lambda: run_skies(Vz, subs["Vz"], ["H0"], [SEED_V + 500 + k for k in range(R_MAIN)], 77))}
    P(f"  main skies done ({time.time() - t1:.0f} s)")
    sxr = json.load(open(os.path.join(SX1, "sx1_results.json")))
    k1 = float(np.nanmax(np.abs(np.nanmean(M["U"]["all"]["H0"], 0) - np.array(sxr["predictions"]["all_I"]["H0"]["mean"], float))))
    P(f"  K1 U's Newton means on the information edges vs DR4SX1's all_I H0: max |diff| {k1:.1e} -> {'PASS' if k1 < 1e-12 else 'FAIL'}")
    RES["K1_maxdiff"] = k1
    if not k1 < 1e-12:
        json.dump(RES, open(os.path.join(HERE, "ux2_results.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, "ux2_results.out"), "w").write("\n".join(lines) + "\n")
        raise SystemExit("K1 FAIL: stopping before any V far number is printed")
    t1 = time.time()
    FM = {"V": cached("ux2_fam_V.npz", lambda: run_skies(V, {"all": subs["V"]["all"]}, FAM_H, [SEED_FAM + k for k in range(R_FAM)], 81)),
          "U": cached("ux2_fam_U.npz", lambda: run_skies(U, subs["U"], FAM_H, [SEED_FAM + k for k in range(R_FAM)], 81))}
    TW = {"V": cached("ux2_tw_V.npz", lambda: run_skies(V, {"all": subs["V"]["all"]}, TW_H, [SEED_TW + k for k in range(N_TW)], 83)),
          "U": cached("ux2_tw_U.npz", lambda: run_skies(U, subs["U"], TW_H, [SEED_TW + k for k in range(N_TW)], 83))}
    P(f"  family and twin skies done ({time.time() - t1:.0f} s)")
    # ---- Delta, sigma, covariances
    D, sg, C, Nm, shp, CSm, CB = {}, {}, {}, {}, {}, {}, {}
    for nm in ("V", "U"):
        Ma = M[nm]["all"]
        Nm[nm] = np.nanmean(Ma["H0"], 0); Nsd = np.nanstd(Ma["H0"], 0, ddof=1)
        D[nm] = meas[nm]["all"] - Nm[nm]
        sb = np.nanstd(boot[nm]["all"], 0, ddof=1)
        sg[nm] = np.sqrt(sb ** 2 + Nsd ** 2 / R_MAIN)
        CB[nm] = np.cov(boot[nm]["all"].T) + np.cov(Ma["H0"].T) / R_MAIN
        shp[nm] = {h: np.nanmean(Ma[h] - Ma["H0"], 0) for h in MAIN_H}
        CSm[nm] = {h: (np.cov((Ma[h] - Ma["H0"]).T) / R_MAIN if h != "H0" else np.zeros((NB, NB))) for h in MAIN_H}
        Fa = FM[nm]["all"]
        shp[nm].update({h: np.nanmean(Fa[h] - Fa["H0"], 0) for h in FAM_H if h != "H0"})
        CSm[nm].update({h: np.cov((Fa[h] - Fa["H0"]).T) / R_FAM for h in FAM_H if h != "H0"})
    RES["perspective"] = {nm: {h: np.nanmean(M[nm]["all"][h], 0)[FARI].tolist() for h in ("H0", "H0_noP", "H0_rvmod", "H0_rv5")} for nm in ("V", "U")}
    RES["perspective_sd_mean"] = {nm: (np.nanstd(M[nm]["all"]["H0"], 0, ddof=1) / math.sqrt(R_MAIN))[FARI].tolist() for nm in ("V", "U")}
    # ---- pools
    PL = {nm: dict(mid=wpool(D[nm], sg[nm], MIDI), far=wpool(D[nm], sg[nm], FARI)) for nm in ("V", "U")}
    PC = {k: comb([PL["U"][k], PL["V"][k]]) for k in ("mid", "far")}
    PB = {j: comb([(D["U"][j], sg["U"][j]), (D["V"][j], sg["V"][j])]) for j in FARI}
    # template far pools (A = 1, data weights) and growth far - mid
    TPL = {"TP6": "TP6_{f}", "THAT": "T_{f}", "BL": "H2_{f}", "COMP": "COMP"}
    tpl_far = {}
    for f in FOOTS:
        for k, pat in TPL.items():
            h = pat.format(f=f)
            x = {nm: (wpool(shp[nm][h], sg[nm], FARI)[0], wpool(shp[nm][h], sg[nm], MIDI)[0]) for nm in ("V", "U")}
            wv = PC["far"]["w"]
            tpl_far[f"{k}|{f}"] = dict(V_far=x["V"][0], U_far=x["U"][0], comb_far=wv[0] * x["U"][0] + wv[1] * x["V"][0],
                                       V_growth=x["V"][0] - x["V"][1], U_growth=x["U"][0] - x["U"][1])
    # ---- excess words
    zf = PC["far"]["z_V_minus_U"]
    XW = {}
    for f in FOOTS:
        Fbl = tpl_far[f"BL|{f}"]
        w_c = "SAMPLES DISAGREE" if abs(zf) > 2.5 else excess_word(PC["far"]["value"], PC["far"]["sigma"], Fbl["comb_far"])
        XW[f] = dict(word=w_c, V=excess_word(*PL["V"]["far"], Fbl["V_far"]), U=excess_word(*PL["U"]["far"], Fbl["U_far"]))
    # ---- section 3 template growth fits (2-100 kAU; and 0.3-100 as information)
    FT = {}
    for idx_name, idx in (("2_100", GROW), ("0p3_100", ALLI)):
        out = {}
        for f in FOOTS:
            for k, pat in list(TPL.items()) + [("N", None)]:
                h = pat.format(f=f) if pat else None
                r = {}
                for nm in ("V", "U"):
                    S = shp[nm][h] if h else np.zeros(NB)
                    Cc = CB[nm] + (CSm[nm][h] if h else 0)
                    c2, b = gls_offset(D[nm], S, Cc, idx)
                    r[nm] = dict(chi2_fixed=c2, b_fixed=b, p_fixed=float(CHI2.sf(c2, len(idx) - 1)))
                    if h:
                        c2a, ba, A, sA = gls_free(D[nm], S, Cc, idx)
                        r[nm].update(chi2_free=c2a, b_free=ba, A=A, sA=sA)
                # joint: shared A, offsets per sample (block diagonal)
                if h:
                    ys, Xs, Cs = [], [], []
                    for q, nm in enumerate(("U", "V")):
                        ys.append(D[nm][idx]); Cs.append((CB[nm] + CSm[nm][h])[np.ix_(idx, idx)])
                        Xs.append(np.array([np.ones(len(idx)) * (q == 0), np.ones(len(idx)) * (q == 1), shp[nm][h][idx]]).T)
                    y = np.concatenate(ys); X = np.vstack(Xs)
                    Cj = np.zeros((2 * len(idx), 2 * len(idx))); Cj[:len(idx), :len(idx)] = Cs[0]; Cj[len(idx):, len(idx):] = Cs[1]
                    Ci = np.linalg.inv(Cj); Cov = np.linalg.inv(X.T @ Ci @ X); p = Cov @ X.T @ Ci @ y
                    rr = y - X @ p
                    yf = y - X[:, 2]; Xf = X[:, :2]; Covf = np.linalg.inv(Xf.T @ Ci @ Xf); pf = Covf @ Xf.T @ Ci @ yf; rf = yf - Xf @ pf
                    r["joint"] = dict(chi2_free=float(rr @ Ci @ rr), A=float(p[2]), sA=float(math.sqrt(Cov[2, 2])),
                                      chi2_fixed=float(rf @ Ci @ rf), p_fixed=float(CHI2.sf(float(rf @ Ci @ rf), 2 * len(idx) - 2)))
                else:
                    c2 = sum(r[nm]["chi2_fixed"] for nm in ("U", "V"))
                    r["joint"] = dict(chi2_fixed=c2, p_fixed=float(CHI2.sf(c2, 2 * len(idx) - 2)))
                out[f"{k}|{f}"] = r
        FT[idx_name] = out
    # ---- families and the growth word
    FTS = {nm: family_tables(shp[nm], CSm[nm]) for nm in ("U", "V")}
    VK = [f"V|{fr}" for fr in FRAC]

    def gw_for(Dd, foot, which=("U", "V")):
        Ds = [Dd[nm] for nm in which]; Cb = [CB[nm] for nm in which]; fts = [FTS[nm] for nm in which]
        fL = family_fit(Ds, Cb, fts, [f"L|{foot}"], GROW)
        fV = family_fit(Ds, Cb, fts, VK, GROW)
        nb = len(GROW) * len(which)
        g = growth_word(fL, fV, nb - len(which) - 1, nb - len(which) - 2)
        g.update(L=fL, V=fV)
        return g
    GW = {f: dict(joint=gw_for(D, f), V=gw_for(D, f, ("V",)), U=gw_for(D, f, ("U",))) for f in FOOTS}
    # ---- twins
    TWR = {}
    for f in FOOTS:
        res_f = {}
        for h in ("TWL|" + f, "TWV1", "TWV2", "TWN", "TWN0"):
            words_g, words_x = [], []
            for k in range(N_TW):
                Dk = {nm: TW[nm]["all"][h][k] - Nm[nm] for nm in ("U", "V")}
                words_g.append(gw_for(Dk, f)["word"])
                pl = {nm: wpool(Dk[nm], sg[nm], FARI) for nm in ("U", "V")}
                cb = comb([pl["U"], pl["V"]])
                words_x.append("SAMPLES DISAGREE" if abs(cb["z_V_minus_U"]) > 2.5 else excess_word(cb["value"], cb["sigma"], tpl_far[f"BL|{f}"]["comb_far"]))
            res_f[h.split("|")[0]] = dict(growth=words_g, excess=words_x)
        # TWM: TWN skies with V's 40-50 kAU bin raised by 5 sqrt(C_bb); joint N fit on 2-100 kAU
        pm = []
        for k in range(N_TW):
            Dk = {nm: TW[nm]["all"]["TWN"][k] - Nm[nm] for nm in ("U", "V")}
            Dk["V"] = Dk["V"].copy(); Dk["V"][13] += 5 * math.sqrt(CB["V"][13, 13])
            c2 = sum(gls_offset(Dk[nm], np.zeros(NB), CB[nm], GROW)[0] for nm in ("U", "V"))
            pm.append(float(CHI2.sf(c2, 2 * len(GROW) - 2)))
        cntw = lambda L_, w: sum(x == w for x in L_)
        L_, V1, V2, N_, N0 = (res_f[x] for x in ("TWL", "TWV1", "TWV2", "TWN", "TWN0"))
        ok = dict(TWL=cntw(L_["growth"], "GROWTH LIKE A LAW") >= 12 and cntw(L_["growth"], "GROWTH LIKE ADDED VELOCITY") <= 2,
                  TWV1=cntw(V1["growth"], "GROWTH LIKE ADDED VELOCITY") >= 12 and cntw(V1["growth"], "GROWTH LIKE A LAW") <= 2,
                  TWV2=cntw(V2["growth"], "GROWTH LIKE ADDED VELOCITY") >= 12 and cntw(V2["growth"], "GROWTH LIKE A LAW") <= 2,
                  TWN=sum(not x.startswith("GROWTH") for x in N_["growth"]) >= 18,
                  TWN0=sum(x != "FAR EXCESS PRESENT" for x in N0["excess"]) >= 18,
                  TWM=sum(p < 0.01 for p in pm) >= 18)
        res_f["TWM_p"] = pm
        res_f["pass"] = ok
        res_f["tally"] = {h: {w: cntw(res_f[h]["growth"], w) for w in ("GROWTH LIKE A LAW", "GROWTH LIKE ADDED VELOCITY")} |
                          {"UNDECIDED": sum(x.startswith("UNDECIDED") for x in res_f[h]["growth"]),
                           "FAR EXCESS PRESENT": cntw(res_f[h]["excess"], "FAR EXCESS PRESENT"), "NO FAR EXCESS": cntw(res_f[h]["excess"], "NO FAR EXCESS")}
                          for h in ("TWL", "TWV1", "TWV2", "TWN", "TWN0")}
        TWR[f] = res_f
    FINAL = {}
    for f in FOOTS:
        ok = TWR[f]["pass"]
        g_ok = ok["TWL"] and ok["TWV1"] and ok["TWV2"] and ok["TWN"]
        x_ok = ok["TWN0"] and ok["TWM"]
        FINAL[f] = dict(excess=XW[f]["word"] if x_ok else f"NO WORD (twin failed); the rule alone gives {XW[f]['word']}",
                        growth=GW[f]["joint"]["word"] if g_ok else f"NO WORD (twin failed); the rule alone gives {GW[f]['joint']['word']}")
    # ---- information: subsets and R thresholds (far pools)
    info = {}
    for sn in ("clean", "top", "th4"):
        Dsn = meas["V"][sn] - np.nanmean(M["V"][sn]["H0"], 0)
        ssn = np.sqrt(np.nanstd(boot["V"][sn], 0, ddof=1) ** 2 + np.nanstd(M["V"][sn]["H0"], 0, ddof=1) ** 2 / R_MAIN)
        info[sn] = dict(mid=wpool(Dsn, ssn, MIDI), far=wpool(Dsn, ssn, FARI))
    for sn in ("all", "R001", "R01", "R1"):
        Dsn = meas["Vz"][sn] - np.nanmean(M["Vz"][sn]["H0"], 0)
        ssn = np.sqrt(np.nanstd(boot["Vz"][sn], 0, ddof=1) ** 2 + np.nanstd(M["Vz"][sn]["H0"], 0, ddof=1) ** 2 / R_MAIN)
        info["Vz_" + sn] = dict(mid=wpool(Dsn, ssn, MIDI), far=wpool(Dsn, ssn, FARI), far_bins=Dsn[FARI].tolist(),
                                n_far=[int(np.sum(subs["Vz"][sn] & (Vz["s"] >= lo) & (Vz["s"] < hi))) for lo, hi in zip(EI[12:-1], EI[13:])])
    RES.update(K5_U=bool(k5), KC=bool(KC), counts=cnt, modmed_I=GL["modmed_I"].tolist(),
               measured={nm: meas[nm]["all"].tolist() for nm in ("V", "U")}, Newton={nm: Nm[nm].tolist() for nm in ("V", "U")},
               Delta={nm: D[nm].tolist() for nm in ("V", "U")}, sigma={nm: sg[nm].tolist() for nm in ("V", "U")},
               shapes={nm: {h: shp[nm][h].tolist() for h in MAIN_H if h != "H0"} for nm in ("V", "U")},
               pools=PL, pools_comb=PC, far_bins_comb={str(j): PB[j] for j in FARI}, template_far=tpl_far, excess_words=XW,
               template_fits=FT, growth=GW, twins=TWR, final=FINAL, info=info)
    # ---- print
    P("")
    for f in FOOTS:
        P(f"WORDS ({f}): far excess: {FINAL[f]['excess']}; growth: {FINAL[f]['growth']}")
    P("")
    P("Per bin r_b (measured +- boot) | Newton | Delta (sigma): V (250-500 pc, R cut) and U (250 pc); combined")
    for j in range(NB):
        lo, hi = EI[j], EI[j + 1]
        cbj = comb([(D["U"][j], sg["U"][j]), (D["V"][j], sg["V"][j])])
        P(f"  {lo:6.2f}-{hi:6.2f} | V n {cnt['V'][j]:5d} {meas['V']['all'][j]:+.4f} N {Nm['V'][j]:+.4f} D {D['V'][j]:+.4f} ({D['V'][j] / sg['V'][j]:+5.2f}) "
          f"| U n {cnt['U'][j]:5d} {meas['U']['all'][j]:+.4f} N {Nm['U'][j]:+.4f} D {D['U'][j]:+.4f} ({D['U'][j] / sg['U'][j]:+5.2f}) "
          f"| comb {cbj['value']:+.4f} +- {cbj['sigma']:.4f}")
    P("")
    P("Pools (excess over Newton): U | V | combined (chi2, z V-U)")
    for k in ("mid", "far"):
        P(f"  {k:4s} U {PL['U'][k][0]:+.4f} +- {PL['U'][k][1]:.4f} | V {PL['V'][k][0]:+.4f} +- {PL['V'][k][1]:.4f} | comb "
          f"{PC[k]['value']:+.4f} +- {PC[k]['sigma']:.4f} (chi2 {PC[k]['chi2']:.2f}, p {PC[k]['p']:.3f}, z {PC[k]['z_V_minus_U']:+.2f})")
    for f in FOOTS:
        P(f"  {f}: excess word combined {XW[f]['word']} (V alone {XW[f]['V']}, U alone {XW[f]['U']})")
    P("  template far pools (A = 1, data weights) V / U / combined; growth far - mid V / U:")
    for k, v in tpl_far.items():
        P(f"    {k:16s} {v['V_far']:+.4f} / {v['U_far']:+.4f} / {v['comb_far']:+.4f}; growth {v['V_growth']:+.4f} / {v['U_growth']:+.4f}")
    P("")
    P("Perspective (Newton r_b in the far bins 30-40, 40-50, 50-70, 70-100): H0 | no perspective | RVs from the model | RVs + N(0, 5 km/s)")
    for nm in ("V", "U"):
        pz = RES["perspective"][nm]
        P(f"  {nm}: " + " | ".join(" ".join(f"{x:+.3f}" for x in pz[h]) for h in ("H0", "H0_noP", "H0_rvmod", "H0_rv5"))
          + "   (error of a 64-sky mean " + " ".join(f"{x:.3f}" for x in RES["perspective_sd_mean"][nm]) + ")")
    P("")
    P("Template growth fits, 2-100 kAU (offset b free; A = 1 and A free): V | U | joint")
    for k, r in FT["2_100"].items():
        if k.startswith("N|") and k != "N|canonical":
            continue
        s_ = [f"{nm}: chi2(A=1) {r[nm]['chi2_fixed']:.1f} (p {r[nm]['p_fixed']:.3f})" + (f", A {r[nm]['A']:+.2f} +- {r[nm]['sA']:.2f}" if "A" in r[nm] else "")
              for nm in ("V", "U")]
        j = r["joint"]
        s_.append(f"joint chi2(A=1) {j['chi2_fixed']:.1f} (p {j['p_fixed']:.3f})" + (f", A {j['A']:+.2f} +- {j['sA']:.2f}" if "A" in j else ""))
        P(f"  {k:14s} " + " | ".join(s_))
    P("")
    P("Families (2-100 kAU, offset per sample; law: declared shape gamma; velocity: sigma per axis on fraction f)")
    for f in FOOTS:
        for wh in ("joint", "V", "U"):
            g = GW[f][wh]
            P(f"  {f:9s} {wh:5s}: law best gamma {g['L']['theta']:.4f} chi2 {g['L']['chi2']:.2f} (p {g['pL']:.3f}); velocity best sigma "
              f"{g['V']['theta']:.4f} km/s ({g['V']['fam']}) chi2 {g['V']['chi2']:.2f} (p {g['pV']:.3f}); Delta {g['Delta']:+.2f} -> {g['word']}")
    P("")
    for f in FOOTS:
        t = TWR[f]
        P(f"Twins ({f}): " + "; ".join(f"{h}: {t['tally'][h]}" for h in t["tally"]))
        P(f"  pass: {t['pass']}; TWM N p < 0.01 in {sum(p < 0.01 for p in t['TWM_p'])}/20")
    P("")
    P("Information (V): " + "; ".join(f"{sn}: mid {v['mid'][0]:+.4f} +- {v['mid'][1]:.4f}, far {v['far'][0]:+.4f} +- {v['far'][1]:.4f}"
                                       + (f" (n far {v['n_far']})" if "n_far" in v else "") for sn, v in info.items()))
    RES["wall_s"] = time.time() - t0
    P(f"wall {time.time() - t0:.0f} s. " + HDR)

    def dflt(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        return float(o)
    json.dump(RES, open(os.path.join(HERE, "ux2_results.json"), "w"), indent=1, default=dflt)
    open(os.path.join(HERE, "ux2_results.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
