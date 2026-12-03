#!/usr/bin/env python3
"""DR4ML1 analysis (FROZEN_CRITERIA.md sections 4-9): mass factor f per class from close pairs (two paths, clean third,
0.3-1 kAU cross-check), its mass dependence, the calibration applied to the 2-30 kAU pairs (binned excess and rise,
gamma-hat with k free and k = 1, brightness thirds, 250 pc against shell, registered subsets), the within-class rise, the
words, and the twins. POST HOC, information only; changes no registered word.
  caffeinate -i nice -n 17 python3 -I -B ml1_analyse.py <catalogue U> <catalogue V> <scratch dir> [nproc]
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
No line here says data confirm, support, rule out or close anything."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glob, json, math, time
import multiprocessing as mp
import numpy as np
from scipy.stats import chi2 as CHI2
import ml1_common as C

E, H, FOOTS = C.E, C.H, C.FOOTS
SAMPLES = ("U", "V")
CLS = list(range(1, C.NCLS + 1))
CALB = [(C.BINS[j], C.BINS[j + 1]) for j in range(5)]
ALLB = [(C.BINS[j], C.BINS[j + 1]) for j in range(12)]
KEYS = [(c, nm) for c in CLS for nm in ("CAL", "TEST", "C01", "C12", "CALc", "TESTc", "b0", "b1", "b2", "b3", "b4")] + \
       [("all", f"B{j}") for j in range(12)]
KIX = {k: i for i, k in enumerate(KEYS)}
GLB = {}
MUTATE = os.environ.get("ML1_MUTATE") == "1"      # code-mutation check: class labels C1 <-> C6 swapped when f is applied


def rng_of(*a):
    return np.random.default_rng([int(x) for x in a])


def _rng(s, lo, hi):
    return (s >= lo) & (s < hi)


def meds(vt, s, cls, clean):
    """the 78 cell medians (vtilde < 6) of criteria sections 4 and 6."""
    out = np.full(len(KEYS), np.nan)
    ok = vt < C.VTCAP
    for c in CLS:
        mc = ok & (cls == c)
        for nm, (lo, hi) in (("CAL", C.CAL), ("TEST", C.TEST), ("C01", C.CAL01), ("C12", C.CAL12)):
            m = mc & _rng(s, lo, hi)
            if m.any():
                out[KIX[(c, nm)]] = np.median(vt[m])
        for nm, (lo, hi) in (("CALc", C.CAL), ("TESTc", C.TEST)):
            m = mc & clean & _rng(s, lo, hi)
            if m.any():
                out[KIX[(c, nm)]] = np.median(vt[m])
        for j, (lo, hi) in enumerate(CALB):
            m = mc & _rng(s, lo, hi)
            if m.any():
                out[KIX[(c, f"b{j}")]] = np.median(vt[m])
    for j, (lo, hi) in enumerate(ALLB):
        m = ok & _rng(s, lo, hi)
        if m.any():
            out[KIX[("all", f"B{j}")]] = np.median(vt[m])
    return out


def bins_after(vt, s, fpair):
    v = vt / np.sqrt(fpair)
    ok = v < C.VTCAP
    return np.array([np.median(v[ok & _rng(s, lo, hi)]) for lo, hi in ALLB])


def wmean(x, s):
    x, s = np.asarray(x, float), np.asarray(s, float)
    ok = np.isfinite(x) & np.isfinite(s) & (s > 0)
    w = 1 / s[ok] ** 2
    m = float(np.sum(w * x[ok]) / np.sum(w))
    return m, float(1 / math.sqrt(np.sum(w))), float(np.sum(w * (x[ok] - m) ** 2)), int(ok.sum() - 1)


# ---------------------------------------------------------------- one data set (the data, or a twin sky treated as data)
def analyse_set(S, vt, s, gN, brng, full, frng_seed):
    g = GLB[S]
    cls, clean = g["cls"], g["clean"]
    n = len(vt)
    ref = g["msky_mean"]; refsd_rel = g["msky_sd"] / ref / math.sqrt(C.R_MAIN)
    m0 = meds(vt, s, cls, clean)
    q0 = m0 / ref
    B = np.empty((C.N_BOOT, len(KEYS)))
    idxs = []
    for b in range(C.N_BOOT):
        ix = brng.integers(0, n, n); idxs.append(ix)
        B[b] = meds(vt[ix], s[ix], cls[ix], clean[ix]) / ref
    qs = np.sqrt(np.nanvar(B, 0, ddof=1) + (q0 * refsd_rel) ** 2)
    R = {}
    f = np.array([q0[KIX[(c, "CAL")]] ** 2 for c in CLS]); sf = np.array([2 * q0[KIX[(c, "CAL")]] * qs[KIX[(c, "CAL")]] for c in CLS])
    R["f"], R["sf"] = f.tolist(), sf.tolist()
    mu, se, c2, dof = wmean(f, sf)
    R["dep"] = dict(mean=mu, se=se, chi2=c2, dof=dof, p=float(CHI2.sf(c2, dof)),
                    maxz=float(max(abs(f[i] - f[j]) / math.hypot(sf[i], sf[j]) for i in range(6) for j in range(i + 1, 6))))
    # path 2: per CAL bin
    f2, sf2 = [], []
    for c in CLS:
        qb = [q0[KIX[(c, f"b{j}")]] for j in range(5)]; eb = [qs[KIX[(c, f"b{j}")]] for j in range(5)]
        qq, ee, _, _ = wmean(qb, eb); f2.append(qq ** 2); sf2.append(2 * qq * ee)
    R["f2"], R["sf2"] = f2, sf2
    # within-class rise (joint bootstrap) and the 0.3-1 / 1-2 kAU cross-check
    rho, srho, x12, sx12 = [], [], [], []
    for c in CLS:
        it, ic = KIX[(c, "TEST")], KIX[(c, "CAL")]
        r0 = q0[it] / q0[ic] - 1; rb = B[:, it] / B[:, ic] - 1
        rho.append(r0); srho.append(math.sqrt(np.nanvar(rb, ddof=1) + (q0[it] / q0[ic]) ** 2 * (refsd_rel[it] ** 2 + refsd_rel[ic] ** 2)))
        i1, i2 = KIX[(c, "C01")], KIX[(c, "C12")]
        x0 = q0[i2] / q0[i1] - 1; xb = B[:, i2] / B[:, i1] - 1
        x12.append(x0); sx12.append(math.sqrt(np.nanvar(xb, ddof=1) + (q0[i2] / q0[i1]) ** 2 * (refsd_rel[i1] ** 2 + refsd_rel[i2] ** 2)))
    R["rho"], R["srho"] = rho, srho
    R["rho_bar"] = wmean(rho, srho)[:2]
    R["rho_chi2"] = wmean(rho, srho)[2]
    R["f01"] = [q0[KIX[(c, "C01")]] ** 2 for c in CLS]
    R["resid12_after_f01"], R["sresid12"] = x12, sx12
    # binned excess before / after
    fpair = f[cls - 1] if not MUTATE else f[(7 - cls) - 1]
    eb0 = [q0[KIX[("all", f"B{j}")]] - 1 for j in range(12)]; seb0 = [qs[KIX[("all", f"B{j}")]] for j in range(12)]
    refB = np.array([ref[KIX[("all", f"B{j}")]] for j in range(12)]); refBs = np.array([refsd_rel[KIX[("all", f"B{j}")]] for j in range(12)])
    a0 = bins_after(vt, s, fpair) / refB
    AB = np.array([bins_after(vt[ix], s[ix], fpair[ix]) / refB for ix in idxs[:100]])
    sa = np.sqrt(np.nanvar(AB, 0, ddof=1) + (a0 * refBs) ** 2)

    def pools(e, se_):
        cl = wmean(e[:5], se_[:5])[:2]; md = wmean(e[5:], se_[5:])[:2]
        return dict(close=cl, mid=md, rise=(md[0] - cl[0], math.hypot(cl[1], md[1])))
    R["bins_before"], R["sbins_before"] = eb0, seb0
    R["bins_after"], R["sbins_after"] = (a0 - 1).tolist(), sa.tolist()
    R["pools_before"] = pools(np.array(eb0), np.array(seb0)); R["pools_after"] = pools(a0 - 1, sa)
    if full:
        fc = np.array([q0[KIX[(c, "CALc")]] ** 2 for c in CLS]); sfc = np.array([2 * q0[KIX[(c, "CALc")]] * qs[KIX[(c, "CALc")]] for c in CLS])
        R["f_clean"], R["sf_clean"] = fc.tolist(), sfc.tolist()
        mu, se, c2, dof = wmean(fc, sfc)
        R["dep_clean"] = dict(mean=mu, se=se, chi2=c2, dof=dof, p=float(CHI2.sf(c2, dof)))
        rc, src = [], []
        for c in CLS:
            it, ic = KIX[(c, "TESTc")], KIX[(c, "CALc")]
            rc.append(q0[it] / q0[ic] - 1); rb = B[:, it] / B[:, ic] - 1
            src.append(math.sqrt(np.nanvar(rb, ddof=1) + (q0[it] / q0[ic]) ** 2 * (refsd_rel[it] ** 2 + refsd_rel[ic] ** 2)))
        R["rho_clean"], R["srho_clean"] = rc, src
        R["rho_bar_clean"] = wmean(rc, src)[:2]
    # gamma-hat
    subs = g["gsubs"] if full else {"all": None}
    R["gamma"] = {}
    variants = [("before", np.ones(n), np.ones(n))]
    variants.append(("after", fpair, fpair))
    if full:
        fcp = np.array(R["f_clean"])[cls - 1]
        variants.append(("after_clean_f", fcp, fcp))
    for vn, fp, _ in variants:
        for sn in subs:
            md = g["test"] & (np.ones(n, bool) if subs[sn] is None else subs[sn])
            for ft in FOOTS:
                d = E.fit_all(gN[md] * fp[md], vt[md] / np.sqrt(fp[md]), ft, np.random.default_rng(C.SEED_FIT_DATA), ks=(1.0,))
                rg, rk = ref_gamma(S, sn, ft, fp)
                sig = max(d["s"], rg[1]); sigk = max(d["gk"]["1.0000"][1], rk[1])
                row = dict(g=d["g"], s=d["s"], kap=d["kap"], gk1=d["gk"]["1.0000"][0], sk1=d["gk"]["1.0000"][1], ref=rg[0], ref_sd=rg[1],
                           refk1=rk[0], refk1_sd=rk[1], delta=d["g"] - rg[0], sigma=sig, delta_k1=d["gk"]["1.0000"][0] - rk[0], sigma_k1=sigk)
                if vn == "after" and (sn == "all" or full):
                    dr = np.random.default_rng([C.SEED_FDRAW, frng_seed, CLS[0]])
                    dd, dk = [], []
                    for _ in range(C.N_FDRAW):
                        fdr = np.maximum(np.array(f) + dr.standard_normal(6) * np.array(sf), 0.5)
                        fpd = fdr[cls - 1] if not MUTATE else fdr[(7 - cls) - 1]
                        x = E.fit_all(gN[md] * fpd[md], vt[md] / np.sqrt(fpd[md]), ft, np.random.default_rng(C.SEED_FIT_DATA), ks=(1.0,))
                        dd.append(x["g"]); dk.append(x["gk"]["1.0000"][0])
                    row["calib_sd"], row["calib_sd_k1"] = float(np.std(dd, ddof=1)), float(np.std(dk, ddof=1))
                    row["sigma"] = math.hypot(sig, row["calib_sd"]); row["sigma_k1"] = math.hypot(sigk, row["calib_sd_k1"])
                R["gamma"][f"{vn}|{sn}|{ft}"] = row
    return R


def ref_gamma(S, sn, ft, fp):
    """mean and SD over the 64 Newton skies of the frozen fit (k free, k = 1) on the same subset, the skies' gN times the
    pairs' f (section 5); the 'before' references are cached."""
    g = GLB[S]
    before = bool(np.all(fp == 1.0))
    key = (sn, ft)
    if before and key in g["refcache"]:
        return g["refcache"][key]
    gs, gk = [], []
    for k in range(C.R_MAIN):
        sk, vt, gN = g["SK"][k], g["VT"][k], g["GN"][k]
        m = (sk >= C.TEST[0]) & (sk < C.TEST[1])
        if g["gsubs"][sn] is not None:
            m &= g["gsubs"][sn]
        d = E.fit_all(gN[m] * fp[m], vt[m], ft, np.random.default_rng(C.SEED_FIT_SKY + k), ks=(1.0,))
        gs.append(d["g"]); gk.append(d["gk"]["1.0000"][0])
    out = ((float(np.nanmean(gs)), float(np.nanstd(gs, ddof=1))), (float(np.nanmean(gk)), float(np.nanstd(gk, ddof=1))))
    if before:
        g["refcache"][key] = out
    return out


def word_boost(RU, RV, rb, ft):
    dU, dV = RU["gamma"][f"after|all|{ft}"], RV["gamma"][f"after|all|{ft}"]
    zU, zV, zr = dU["delta"] / dU["sigma"], dV["delta"] / dV["sigma"], rb[0] / rb[1]
    if abs(zU) < 2 and abs(zV) < 2 and abs(zr) < 2:
        return "BOOST REMOVED BY THE MASS CALIBRATION"
    if zU >= 3 or zV >= 3 or zr >= 3:
        return "BOOST SURVIVES THE MASS CALIBRATION"
    return "UNDECIDED"


def word_dep(RU, RV):
    return "MASS SCALE DEPENDS ON MASS" if min(RU["dep"]["p"], RV["dep"]["p"]) < 0.0027 else "NO MASS DEPENDENCE"


def rho_comb(RU, RV):
    return wmean(list(RU["rho"]) + list(RV["rho"]), list(RU["srho"]) + list(RV["srho"]))[:2]


def twin_task(a):
    S, h, k = a
    z = np.load(os.path.join(GLB["scr"], f"skies_{S}", f"tw_{h}_{k:03d}.npz"))
    vt, sk, gN = z["vt"].astype(float), z["sk"].astype(float), z["gN"].astype(float)
    R = analyse_set(S, vt, sk, gN, rng_of(C.SEED_BOOT, SAMPLES.index(S), C.TWIN_HYPS.index(h), k), False,
                    1000 * (SAMPLES.index(S) + 1) + 100 * C.TWIN_HYPS.index(h) + k)
    if h == "MERR":
        R["F_planted"] = [float(np.mean(C.F_merr(GLB[S]["m1"], GLB[S]["m2"])[(GLB[S]["cls"] == c) & GLB[S]["cal"]])) for c in CLS]
    return (S, h, k), R


def main():
    catU, catV, scr = sys.argv[1], sys.argv[2], sys.argv[3]
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    t0 = time.time()
    L = []
    P = lambda x="": (print(x, flush=True), L.append(x))
    P("DR4ML1 mass scale by mass class, self-calibrated on close pairs (POST HOC, information only; changes no registered word). "
      + C.HDR + (" [ML1_MUTATE=1: class labels C1 <-> C6 swapped when f is applied]" if MUTATE else ""))
    GLB["scr"] = scr
    data = {}
    for S, cat in (("U", catU), ("V", catV)):
        c, star, extra, gN_d, vt_d = C.load(S, cat)
        s = c["sep_kAU"]
        keep = s < 30.0
        cls = C.mass_class(c["M1_msun"], c["M2_msun"])
        clean = extra["ruwe_max"] <= C.RUWE_CLEAN
        gf = np.maximum(star["phot_g_mean_mag1"], star["phot_g_mean_mag2"])
        a1, a2 = C.A_EDGES[S]
        th = np.digitize(gf, [a1, a2])
        files = sorted(glob.glob(os.path.join(scr, f"skies_{S}", "main_H0_*.npz")))
        assert len(files) == C.R_MAIN, f"{S}: {len(files)} main skies"
        SK, VT, GN = [], [], []
        for fpath in files:
            z = np.load(fpath); SK.append(z["sk"].astype(float)); VT.append(z["vt"].astype(float)); GN.append(z["gN"].astype(float))
        top = extra["ruwe_max"] > C.RUWE_TOP
        GLB[S] = dict(cls=cls, clean=clean, SK=SK, VT=VT, GN=GN, refcache={}, m1=c["M1_msun"], m2=c["M2_msun"],
                      cal=(s >= C.CAL[0]) & (s < C.CAL[1]), test=(s >= C.TEST[0]) & (s < C.TEST[1]),
                      gsubs={"all": None, "reg": extra["in_reg"], "A_0": th == 0, "A_1": th == 1, "A_2": th == 2})
        Msky = np.array([meds(VT[k], SK[k], cls, clean) for k in range(C.R_MAIN)])
        GLB[S]["msky_mean"] = np.nanmean(Msky, 0); GLB[S]["msky_sd"] = np.nanstd(Msky, 0, ddof=1)
        data[S] = dict(s=s, vt=vt_d, gN=gN_d, top=top, keep=keep)
        P(f"[1] sample {S}: {len(s):,d} pairs (sha256 verified), {int(keep.sum()):,d} at 0.3-30 kAU; class counts CAL / TEST: " +
          ", ".join(f"C{cc} {int(((cls == cc) & GLB[S]['cal']).sum())}/{int(((cls == cc) & GLB[S]['test']).sum())}" for cc in CLS) +
          f"; registered pairs {int(extra['in_reg'].sum())}; skies {C.R_MAIN}")
    RES = {"criteria_commit": "0635966d61", "mutate": MUTATE}
    D = {}
    for S in SAMPLES:
        d = data[S]
        D[S] = analyse_set(S, d["vt"], d["s"], d["gN"], rng_of(C.SEED_BOOT, SAMPLES.index(S)), True, SAMPLES.index(S))
        D[S]["top_frac"] = [float(np.mean(d["top"][(GLB[S]["cls"] == cc) & (GLB[S]["cal"] | GLB[S]["test"])])) for cc in CLS]
        P(f"  {S} analysed ({time.time() - t0:.0f} s)")
    RES["data"] = D
    # ---------------- [2] f per class
    P("\n[2] mass factor f per class from the 0.3-2 kAU pairs (f = factor on the pair mass that brings the close pairs to the Newton skies)")
    P("  sample class | f (path 1) | f2 (path 2, per bin) | f clean third | f from 0.3-1 kAU | 1-2 kAU residual after it | top-RUWE fraction")
    sp_ok = True
    for S in SAMPLES:
        R = D[S]
        for i, cc in enumerate(CLS):
            ok2 = abs(R["f"][i] - R["f2"][i]) <= R["sf"][i]; sp_ok &= ok2
            P(f"  {S} C{cc} | {R['f'][i]:.4f} +- {R['sf'][i]:.4f} | {R['f2'][i]:.4f} +- {R['sf2'][i]:.4f} {'ok' if ok2 else 'DIFF'} | "
              f"{R['f_clean'][i]:.4f} +- {R['sf_clean'][i]:.4f} | {R['f01'][i]:.4f} | {R['resid12_after_f01'][i]:+.4f} +- {R['sresid12'][i]:.4f} | {R['top_frac'][i]:.3f}")
        P(f"  {S} dependence (all pairs): weighted mean f {R['dep']['mean']:.4f} +- {R['dep']['se']:.4f}; chi2 {R['dep']['chi2']:.2f} / {R['dep']['dof']} "
          f"(p {R['dep']['p']:.2e}); largest pairwise z {R['dep']['maxz']:.2f}")
        P(f"  {S} dependence (clean third): mean {R['dep_clean']['mean']:.4f} +- {R['dep_clean']['se']:.4f}; chi2 {R['dep_clean']['chi2']:.2f} / "
          f"{R['dep_clean']['dof']} (p {R['dep_clean']['p']:.2e})")
    wdep = word_dep(D["U"], D["V"])
    RES["word_dependence"] = wdep
    RES["second_path_f"] = "PASS" if sp_ok else "FAIL"
    P(f"  second path for f: {RES['second_path_f']} (|f - f2| <= sigma_f in every class and sample)")
    P(f"  -> word 1: **{wdep}**")
    # ---------------- [3] binned excess and rise
    P("\n[3] binned excess E = (median vtilde / Newton skies' median) - 1, all classes; pools close 0.3-2, mid 2-30 kAU; rise = mid - close")
    for S in SAMPLES:
        R = D[S]
        for vn in ("before", "after"):
            pl = R[f"pools_{vn}"]
            P(f"  {S} {vn:6s}: close {pl['close'][0]:+.4f} +- {pl['close'][1]:.4f} | mid {pl['mid'][0]:+.4f} +- {pl['mid'][1]:.4f} | "
              f"rise {pl['rise'][0]:+.4f} +- {pl['rise'][1]:.4f} ({pl['rise'][0] / pl['rise'][1]:+.2f} sigma)")
            P("        bins " + " ".join(f"{x:+.3f}" for x in R[f"bins_{vn}"]))
    # ---------------- [4] within-class rise
    P("\n[4] within-class rise rho_c = q(2-30 kAU) / q(0.3-2 kAU) - 1 (unchanged by any class-uniform mass factor)")
    for S in SAMPLES:
        R = D[S]
        P(f"  {S}: " + " | ".join(f"C{cc} {R['rho'][i]:+.4f}+-{R['srho'][i]:.4f}" for i, cc in enumerate(CLS)))
        P(f"  {S}: rho-bar {R['rho_bar'][0]:+.4f} +- {R['rho_bar'][1]:.4f} ({R['rho_bar'][0] / R['rho_bar'][1]:+.2f} sigma); homogeneity chi2 "
          f"{R['rho_chi2']:.2f} / 5; clean third rho-bar {R['rho_bar_clean'][0]:+.4f} +- {R['rho_bar_clean'][1]:.4f}")
        P(f"  {S} clean third per class: " + " | ".join(f"C{cc} {R['rho_clean'][i]:+.4f}+-{R['srho_clean'][i]:.4f}" for i, cc in enumerate(CLS)))
    rbc = rho_comb(D["U"], D["V"])
    RES["rho_bar_UV"] = rbc
    allr = list(D["U"]["rho"]) + list(D["V"]["rho"]); alls = list(D["U"]["srho"]) + list(D["V"]["srho"])
    RES["rho_hom_UV"] = wmean(allr, alls)[2]
    P(f"  U + V: rho-bar {rbc[0]:+.4f} +- {rbc[1]:.4f} ({rbc[0] / rbc[1]:+.2f} sigma); homogeneity chi2 {RES['rho_hom_UV']:.2f} / 11")
    tf = list(D["U"]["top_frac"]) + list(D["V"]["top_frac"])
    A = np.vstack([np.ones(12), tf]).T; w = 1 / np.array(alls) ** 2
    cov = np.linalg.inv(A.T @ (A * w[:, None])); bb = cov @ (A.T @ (w * np.array(allr)))
    RES["rho_vs_topfrac"] = dict(intercept=float(bb[0]), slope=float(bb[1]), slope_err=float(math.sqrt(cov[1, 1])))
    P(f"  information: rho_c against the class's top-RUWE-third fraction: slope {bb[1]:+.3f} +- {math.sqrt(cov[1, 1]):.3f}, intercept {bb[0]:+.4f}")
    # ---------------- [5] gamma-hat
    P("\n[5] gamma-hat on the 2-30 kAU pairs (frozen fit's maths; Delta = gamma-hat - mean of the 64 Newton skies' fits on the same pairs)")
    for ft in FOOTS:
        for S in SAMPLES:
            for sn in ("all", "reg", "A_0", "A_1", "A_2"):
                cells = []
                for vn in ("before", "after", "after_clean_f"):
                    r = D[S]["gamma"][f"{vn}|{sn}|{ft}"]
                    cells.append(f"{vn} {r['delta']:+.4f}+-{r['sigma']:.4f} (k {r['kap']:.3f}) k1 {r['delta_k1']:+.4f}+-{r['sigma_k1']:.4f}")
                P(f"  {ft:9s} {S} {sn:4s}: " + " | ".join(cells))
    RES["distances"] = {}
    for ft in FOOTS:
        RES["distances"][ft] = {}
        for S in SAMPLES:
            for vn in ("before", "after"):
                r = D[S]["gamma"][f"{vn}|all|{ft}"]
                for kk, (dl, sg) in (("free", (r["delta"], r["sigma"])), ("k1", (r["delta_k1"], r["sigma_k1"]))):
                    x = dict(delta=dl, sigma=sg, z_newton=dl / sg, z_slight=(dl - C.CEIL[ft]) / sg, z_reg250=(dl - C.REG250[ft]) / sg)
                    RES["distances"][ft][f"{S}|{vn}|{kk}"] = x
                    P(f"  {ft:9s} {S} {vn:6s} k {kk:4s}: Delta {dl:+.4f} +- {sg:.4f}; from Newton {x['z_newton']:+.2f}, from slight boost "
                      f"{x['z_slight']:+.2f}, from registered 250 pc {x['z_reg250']:+.2f} sigma")
            for vn in ("before", "after"):
                for kk, a_, b_ in (("free", "delta", "sigma"), ("k1", "delta_k1", "sigma_k1")):
                    u, v = D["U"]["gamma"][f"{vn}|all|{ft}"], D["V"]["gamma"][f"{vn}|all|{ft}"]
                    dd = v[a_] - u[a_]; ss = math.hypot(u[b_], v[b_])
                    RES["distances"][ft][f"VminusU|{vn}|{kk}"] = (dd, ss)
                    P(f"  {ft:9s} shell - 250 pc {vn:6s} k {kk:4s}: {dd:+.4f} +- {ss:.4f} ({dd / ss:+.2f} sigma)")
    # ---------------- [6] words
    P("\n[6] words")
    RES["words"] = {}
    for ft in FOOTS:
        wb = word_boost(D["U"], D["V"], rbc, ft)
        RES["words"][ft] = dict(dependence=wdep, boost=wb)
        P(f"  {ft}: {wdep}; after the calibration: **{wb}**")
    json.dump(RES, open(os.path.join(C.HERE, "ml1_result.json" if not MUTATE else "ml1_result_MUTATE.json"), "w"), indent=1, default=float)
    if MUTATE:
        open(os.path.join(C.HERE, "ml1_result_MUTATE.out"), "w").write("\n".join(L) + "\n")
        return
    # ---------------- [7] twins
    P(f"\n[7] twins ({C.N_TW} skies per hypothesis per sample, each treated as data)")
    tasks = [(S, h, k) for h in C.TWIN_HYPS for S in SAMPLES for k in range(C.N_TW)]
    TW = {}
    with mp.get_context("fork").Pool(nproc) as Pool:
        for i, (key, R) in enumerate(Pool.imap_unordered(twin_task, tasks)):
            TW[key] = R
            if (i + 1) % 40 == 0:
                print(f"    {i + 1}/{len(tasks)} twin skies ({time.time() - t0:.0f} s)", flush=True)
    T = {}
    for h in C.TWIN_HYPS:
        ks = range(C.N_TW)
        dep = [word_dep(TW[("U", h, k)], TW[("V", h, k)]) for k in ks]
        rbs = [rho_comb(TW[("U", h, k)], TW[("V", h, k)]) for k in ks]
        wbs = {ft: [word_boost(TW[("U", h, k)], TW[("V", h, k)], rbs[k], ft) for k in ks] for ft in FOOTS}
        t = dict(frac_depends=float(np.mean([x == "MASS SCALE DEPENDS ON MASS" for x in dep])),
                 words={ft: {w_: float(np.mean([x == w_ for x in wbs[ft]])) for w_ in set(wbs[ft])} for ft in FOOTS},
                 rho_bar_mean=float(np.mean([r[0] for r in rbs])), rho_bar_z_mean=float(np.mean([r[0] / r[1] for r in rbs])))
        for S in SAMPLES:
            t[S] = dict(f_mean=np.mean([TW[(S, h, k)]["f"] for k in ks], 0).tolist(), f_sd=np.std([TW[(S, h, k)]["f"] for k in ks], 0, ddof=1).tolist(),
                        rho_mean=np.mean([TW[(S, h, k)]["rho"] for k in ks], 0).tolist(),
                        rise_before=float(np.mean([TW[(S, h, k)]["pools_before"]["rise"][0] for k in ks])),
                        rise_after=float(np.mean([TW[(S, h, k)]["pools_after"]["rise"][0] for k in ks])))
            for ft in FOOTS:
                for vn in ("before", "after"):
                    t[S][f"delta_{vn}_{ft}"] = float(np.mean([TW[(S, h, k)]["gamma"][f"{vn}|all|{ft}"]["delta"] for k in ks]))
                    t[S][f"deltak1_{vn}_{ft}"] = float(np.mean([TW[(S, h, k)]["gamma"][f"{vn}|all|{ft}"]["delta_k1"] for k in ks]))
            if h == "MERR":
                t[S]["F_planted"] = TW[(S, h, 0)]["F_planted"]
            if h == "MUTC3":
                zs = []
                for k in ks:
                    R = TW[(S, h, k)]; o = [i for i in range(6) if i != 2]
                    mu, se, _, _ = wmean([R["f"][i] for i in o], [R["sf"][i] for i in o])
                    zs.append((R["f"][2] - mu) / math.hypot(R["sf"][2], se))
                t[S]["c3_z"] = zs; t[S]["c3_caught"] = float(np.mean(np.array(zs) >= 3))
        T[h] = t
        P(f"  {h}: DEPENDS in {t['frac_depends']:.2f}; words canonical {t['words']['canonical']}; alt {t['words']['alt']}; "
          f"rho-bar mean {t['rho_bar_mean']:+.4f} (mean z {t['rho_bar_z_mean']:+.2f})")
        for S in SAMPLES:
            x = t[S]
            P(f"     {S}: f mean " + " ".join(f"{v:.3f}" for v in x["f_mean"]) + " (SD " + " ".join(f"{v:.3f}" for v in x["f_sd"]) + ")"
              + (" planted F " + " ".join(f"{v:.3f}" for v in x["F_planted"]) if "F_planted" in x else "")
              + f"; rho per class " + " ".join(f"{v:+.3f}" for v in x["rho_mean"]))
            P(f"     {S}: Delta can before {x['delta_before_canonical']:+.4f} after {x['delta_after_canonical']:+.4f} | alt before "
              f"{x['delta_before_alt']:+.4f} after {x['delta_after_alt']:+.4f} | k1 can before {x['deltak1_before_canonical']:+.4f} after "
              f"{x['deltak1_after_canonical']:+.4f} | binned rise before {x['rise_before']:+.4f} after {x['rise_after']:+.4f}"
              + (f" | C3 caught {x['c3_caught']:.2f}" if "c3_caught" in x else ""))
    # twin verdicts
    V = {}
    m = T["MERR"]
    i_ok = m["frac_depends"] >= 0.80
    ii_ok = all(abs(m[S]["f_mean"][i] - m[S]["F_planted"][i]) <= 0.02 for S in SAMPLES for i in range(6))
    iii_ok = m["words"]["canonical"].get("BOOST REMOVED BY THE MASS CALIBRATION", 0) >= 0.75 and \
        all(abs(m[S][f"delta_after_{ft}"]) <= 0.02 for S in SAMPLES for ft in FOOTS)
    V["TW-M"] = dict(i=i_ok, ii=ii_ok, iii=iii_ok, passed=bool(i_ok and ii_ok and iii_ok))
    b = T["TP6_canonical"]
    V["TW-B"] = dict(flat=(1 - b["frac_depends"]) >= 0.80,
                     kept=all(abs(b[S]["delta_after_canonical"] - b[S]["delta_before_canonical"]) <= 0.025 and b[S]["delta_after_canonical"] >= 0.04 for S in SAMPLES))
    V["TW-B"]["passed"] = bool(V["TW-B"]["flat"] and V["TW-B"]["kept"])
    V["TW-B2"] = dict(passed=bool(T["G125"]["words"]["canonical"].get("BOOST SURVIVES THE MASS CALIBRATION", 0) >= 0.80))
    V["TW-D"] = dict(passed=bool(all(T["MUTC3"][S]["c3_caught"] >= 0.80 for S in SAMPLES)))
    V["NULL"] = dict(passed=bool((1 - T["H0"]["frac_depends"]) >= 0.90))
    V["TW-C"] = "reported, no pass or fail"
    for k_, v_ in V.items():
        P(f"  {k_}: {v_}")
    RES["twins"] = T; RES["twin_verdicts"] = V
    RES["twin_skies"] = {f"{a}|{b}|{c}": dict(f=r["f"], sf=r["sf"], rho=r["rho"], srho=r["srho"],
                                               gamma={kk: dict(delta=vv["delta"], sigma=vv["sigma"], delta_k1=vv["delta_k1"]) for kk, vv in r["gamma"].items()})
                         for (a, b, c), r in TW.items()}
    json.dump(RES, open(os.path.join(C.HERE, "ml1_result.json"), "w"), indent=1, default=float)
    P(f"\nDone ({time.time() - t0:.0f} s). " + C.HDR)
    open(os.path.join(C.HERE, "ml1_result.out"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
