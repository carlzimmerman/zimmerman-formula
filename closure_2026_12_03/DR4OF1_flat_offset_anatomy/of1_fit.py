#!/usr/bin/env python3
"""DR4OF1 fits, tables, rise, twins, second path (FROZEN_CRITERIA.md sections 3-9). POST HOC, information only.
  OF1_SCRATCH=<sky folder> python3 -I -B of1_fit.py [nproc]
Writes of1_fit.out and of1_fit.json in this folder.
kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, math, time, itertools, glob
import multiprocessing as mp
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2 as CHI2
import of1_common as C

H, wbp = C.H, C.wbp
VTCAP = C.VTCAP
NB = 3000
LG0, LG1 = math.log(1e-3), math.log(VTCAP)
TERMS = {"a": ["a"], "b": ["sb"], "c": ["dl"], "d": ["sd", "mu"], "e": ["al"], "f": ["eta"]}
START = {"a": 0.04, "sb": 0.03, "dl": 0.05, "sd": 0.2, "mu": 0.2, "al": C.ALPHA0, "eta": 0.1}
STEP = {"a": 0.01, "sb": 0.02, "dl": 0.05, "sd": 0.1, "mu": 0.1, "al": 0.1, "eta": 0.05}
BOUNDS = {"a": (-0.5, 0.5), "sb": (0.0, 0.5), "dl": (-1.0, 1.0), "sd": (0.0, 3.0), "mu": (0.0, 1.5), "al": (-0.9, 5.0), "eta": (-0.5, 3.0)}
SEP_CELLS = {"U": [0.3, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0], "S": [2.0, 5.0, 10.0, 30.0]}
RISE_EDGES = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]
L = []
D = {}


def P(s=""):
    print(s, flush=True); L.append(s)


# ---------------------------------------------------------------- data and skies
def terciles(x):
    q = np.quantile(x, [1 / 3, 2 / 3]); return np.digitize(x, q)


def overlum_rank(star):
    """primary's M_G residual below the running median M_G in bp_rp (20 colour bins) -> rank in [0, 1] (brighter = higher)."""
    return star["_ol"]


def prep(sample, kind="main"):
    c, star, vt, ex = C.load(sample)
    n = len(vt)
    files = sorted(glob.glob(os.path.join(C.SCR, sample, f"{kind}_*.npz")))
    keys = ("vE", "vN", "nE", "nN", "pE", "pN", "dist", "sk", "Mt", "e", "zb0", "zb1", "u", "cx0", "cx1")
    Sk = {k: np.empty((len(files), n)) for k in keys}
    for i, f in enumerate(files):
        z = np.load(f)
        for k in keys:
            Sk[k][i] = z[k]
    Sk["dcat"] = c["d_pc"][None, :]
    ruwe = ex["ruwe_max"]
    pr = (np.argsort(np.argsort(ruwe)) + 0.5) / n
    bright = np.where(star["phot_g_mean_mag1"] <= star["phot_g_mean_mag2"], "1", "2")
    G1 = np.where(bright == "1", star["phot_g_mean_mag1"], star["phot_g_mean_mag2"])
    col = np.where(bright == "1", star["bp_rp1"], star["bp_rp2"])
    MG = G1 - 5 * np.log10(c["d_pc"] / 10)
    ok = np.isfinite(col)
    cb = np.full(n, -1); cb[ok] = np.digitize(col[ok], np.quantile(col[ok], np.linspace(0, 1, 21)[1:-1]))
    res = np.zeros(n)
    for b in range(20):
        m = cb == b
        if m.sum() > 5:
            res[m] = np.median(MG[m]) - MG[m]
    po = (np.argsort(np.argsort(res)) + 0.5) / n
    sid = C.H.wbp  # noqa
    Mtot = c["M1_msun"] + c["M2_msun"]
    sigv = 4.74047 * c["d_pc"] / 1000 * np.sqrt((star["pmra_error1"] ** 2 + star["pmra_error2"] ** 2 + star["pmdec_error1"] ** 2 +
                                                 star["pmdec_error2"] ** 2) / 2)
    vc = np.sqrt(C.G * Mtot * C.MSUN / (c["sep_kAU"] * C.KAU)) / 1e3
    var = dict(distance=c["d_pc"], separation=c["sep_kAU"], ang_sep=ex["theta"], G_faint=np.fmax(star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]),
               bp_rp=col, ruwe_max=ruwe, M_tot=Mtot, sigv_over_vc=sigv / vc, overlum=res)
    se = SEP_CELLS[sample]
    sb = np.digitize(c["sep_kAU"], se[1:-1])
    cell = sb * 9 + terciles(c["d_pc"]) * 3 + terciles(ruwe)
    return dict(c=c, star=star, vt=vt, ex=ex, n=n, Sk=Sk, R=len(files), p_ruwe=pr, p_ol=po, cell=cell, ncell=(len(se) - 1) * 9, var=var,
                lnM=np.log(Mtot / np.median(Mtot)), colc=np.nan_to_num(col - np.nanmedian(col)))


def wmed_groups(vals, w, grp, ng):
    """weighted median of vals (< VTCAP) per group via a fine log-histogram (NB bins, linear interpolation)."""
    ok = (vals < VTCAP) & (vals > 1e-3) & (grp >= 0)
    x = (np.log(vals[ok]) - LG0) / (LG1 - LG0) * NB
    b = np.clip(x.astype(int), 0, NB - 1)
    h = np.bincount(grp[ok] * NB + b, weights=w[ok], minlength=ng * NB).reshape(ng, NB)
    cs = np.cumsum(h, 1)
    tot = cs[:, -1:]
    half = 0.5 * tot
    j = np.argmax(cs >= half, 1)
    prev = np.where(j > 0, cs[np.arange(ng), j - 1], 0.0)
    frac = (half[:, 0] - prev) / np.maximum(h[np.arange(ng), j], 1e-300)
    lv = LG0 + (j + frac) / NB * (LG1 - LG0)
    out = np.exp(lv); out[tot[:, 0] <= 0] = np.nan
    return out


def model_vt(Dd, th, Sk=None):
    Sk = Dd["Sk"] if Sk is None else Sk
    a = th.get("a", 0.0)
    if "aM" in th:
        ms = 1.0 + th["aM"] * Dd["lnM"][None, :]
    else:
        ms = None
    comp = None
    if "sd" in th:
        comp = (th["sd"], th["mu"], Sk["u"] < Dd["p_link"][None, :])
    cf = C.cfac_of(Dd["c"], Dd["star"], th["dl"])[None, :] if "dl" in th else None
    return C.vt_of(Sk, a=a, sig_b=th.get("sb", 0.0), cfac=cf, comp=comp, eta=th.get("eta", 0.0), mscale=ms)


def weights(Dd, al, Sk=None, al_pool=0.0):
    Sk = Dd["Sk"] if Sk is None else Sk
    e = np.clip(Sk["e"], 1e-6, 1)
    return np.exp((al - al_pool) * np.log(e))


def model_med(Dd, th, grp=None, ng=None, Sk=None, al_pool=0.0):
    grp = Dd["cell"] if grp is None else grp; ng = Dd["ncell"] if ng is None else ng
    vt = model_vt(Dd, th, Sk)
    w = weights(Dd, th.get("al", C.ALPHA0 if al_pool == 0.0 else al_pool), Sk, al_pool)
    R = vt.shape[0]
    return wmed_groups(vt.ravel(), w.ravel(), np.tile(grp, R), ng)


def data_med(vt, grp, ng, nboot=200, seed=20261206900):
    rng = np.random.default_rng(seed)
    med = np.full(ng, np.nan); err = np.full(ng, np.nan); cnt = np.zeros(ng, int)
    for g in range(ng):
        x = vt[(grp == g) & (vt < VTCAP)]
        cnt[g] = len(x)
        if len(x) >= 10:
            med[g] = np.median(x)
            err[g] = np.std(np.median(x[rng.integers(0, len(x), (nboot, len(x)))], 1), ddof=1)
    return med, err, cnt


# ---------------------------------------------------------------- fitting
def setup_sample(Dd, link="ruwe"):
    Dd["p_link"] = Dd["p_ruwe"] if link == "ruwe" else Dd["p_ol"]
    Dd["dmed"], Dd["derr"], Dd["dcnt"] = data_med(Dd["vt"], Dd["cell"], Dd["ncell"])
    base = model_med(Dd, {})
    # mock error per cell: SD of per-sky medians / sqrt(R) at the baseline
    per = []
    vt0 = model_vt(Dd, {}); w0 = weights(Dd, C.ALPHA0)
    for r in range(Dd["R"]):
        per.append(wmed_groups(vt0[r], w0[r], Dd["cell"], Dd["ncell"]))
    merr = np.nanstd(np.array(per), 0, ddof=1) / math.sqrt(Dd["R"])
    Dd["base"] = base
    Dd["sig"] = np.hypot(Dd["derr"] / base, merr / base)
    Dd["rdat"] = Dd["dmed"] / base - 1


def chi2_of(th, samples):
    tot = 0.0
    for Dd in samples:
        m = model_med(Dd, th) / Dd["base"] - 1
        ok = np.isfinite(Dd["rdat"]) & np.isfinite(m)
        tot += float(np.sum(((Dd["rdat"][ok] - m[ok]) / Dd["sig"][ok]) ** 2))
    return tot


def fit(params, samples, fixed=None, start=None):
    fixed = fixed or {}
    if not params:
        return dict(th=dict(fixed), chi2=chi2_of(dict(fixed), samples), k=0, err={})
    x0 = np.array([(start or {}).get(p, START[p]) / STEP[p] for p in params])

    def f(x):
        th = dict(fixed)
        for p, v in zip(params, x):
            lo, hi = BOUNDS[p]; th[p] = v * STEP[p]
            if th[p] < lo or th[p] > hi:
                return 1e12
        return chi2_of(th, samples)
    best = None
    for s0 in ([x0] + ([x0 * 0.3] if len(params) <= 2 else [])):
        r = minimize(f, s0, method="Nelder-Mead", options=dict(xatol=0.02, fatol=0.02, maxiter=150 * len(params) + 60))
        if best is None or r.fun < best.fun:
            best = r
    th = dict(fixed); th.update({p: float(v * STEP[p]) for p, v in zip(params, best.x)})
    # errors: numerical Hessian (step 1 STEP unit; one-sided at a bound)
    k = len(params); Hm = np.zeros((k, k)); f0 = best.fun; x = best.x
    h = 1.0
    for i in range(k):
        for j in range(i, k):
            if i == j:
                ei = np.zeros(k); ei[i] = h
                Hm[i, i] = (f(x + ei) - 2 * f0 + f(x - ei)) / h ** 2
                if Hm[i, i] > 1e10 or not np.isfinite(Hm[i, i]):
                    Hm[i, i] = (f(x + 2 * ei) - 2 * f(x + ei) + f0) / h ** 2
            else:
                ei = np.zeros(k); ei[i] = h; ej = np.zeros(k); ej[j] = h
                Hm[i, j] = Hm[j, i] = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * h * h)
    try:
        cov = np.linalg.inv(0.5 * Hm)
        err = {p: float(math.sqrt(max(cov[i, i], 0)) * STEP[p]) for i, p in enumerate(params)}
    except np.linalg.LinAlgError:
        err = {p: float("nan") for p in params}
    return dict(th=th, chi2=float(best.fun), k=k, err=err)


def params_of(terms):
    return [p for t in terms for p in TERMS[t]]


def run_model(job):
    terms, which, fixed = job
    smp = [D[w] for w in which]
    r = fit(params_of(terms), smp, fixed=fixed)
    r["terms"] = "".join(terms); r["which"] = "+".join(which); r["aic"] = r["chi2"] + 2 * r["k"]
    r["ncell"] = int(sum(np.isfinite(D[w]["rdat"]).sum() for w in which))
    return r


def rho_of(job):
    """residual flat offset: term (a) added on top of the fitted model (its other parameters refitted)."""
    terms, which, fixed = job
    t2 = ["a"] + [t for t in terms if t != "a"]
    r = run_model((t2, which, fixed))
    return dict(terms="".join(terms), which="+".join(which), rho=r["th"]["a"], rho_err=r["err"]["a"], chi2=r["chi2"], th=r["th"], err=r["err"])


# ---------------------------------------------------------------- group tables
def group_table(Dd, th, varname, nq=5):
    x = Dd["var"][varname]
    ok = np.isfinite(x)
    q = np.quantile(x[ok], np.linspace(0, 1, nq + 1)[1:-1])
    g = np.where(ok, np.digitize(x, q), -1)
    dm, de, cnt = data_med(Dd["vt"], g, nq)
    b0 = model_med(Dd, {}, g, nq)
    bm = model_med(Dd, th, g, nq)
    edges = [float(np.nanmin(x))] + [float(v) for v in q] + [float(np.nanmax(x))]
    return [dict(lo=edges[i], hi=edges[i + 1], n=int(cnt[i]), ex_newton=float(dm[i] / b0[i] - 1), ex_best=float(dm[i] / bm[i] - 1),
                 err=float(de[i] / b0[i])) for i in range(nq)]


def rise(Dd, th):
    e = RISE_EDGES
    g = np.digitize(Dd["c"]["sep_kAU"], e) - 1
    g[(Dd["c"]["sep_kAU"] < e[0]) | (Dd["c"]["sep_kAU"] >= e[-1])] = -1
    nb = len(e) - 1
    dm, de, cnt = data_med(Dd["vt"], g, nb)
    m = model_med(Dd, th, g, nb)
    r = dm / m - 1; s = de / m
    out = {}
    for nm, idx in (("close", range(0, 5)), ("mid", range(5, nb))):
        idx = [i for i in idx if np.isfinite(r[i])]
        w = 1 / s[idx] ** 2
        out[nm] = (float(np.sum(r[idx] * w) / np.sum(w)), float(1 / math.sqrt(np.sum(w))))
    out["rise"] = (out["mid"][0] - out["close"][0], math.hypot(out["mid"][1], out["close"][1]))
    out["bins"] = [(e[i], e[i + 1], int(cnt[i]), float(r[i]), float(s[i])) for i in range(nb)]
    return out


def fmt_th(th, err):
    return ", ".join(f"{p} {th[p]:+.4f} +- {err.get(p, float('nan')):.4f}" for p in th if p in err)


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    t0 = time.time()
    RES = {"criteria_commit": "8c9eede9b9"}
    P("DR4OF1 anatomy of the flat DR4 wide-binary velocity offset (POST HOC, information only; changes no registered word). " + C.HDR)
    for s in ("U", "S"):
        D[s] = prep(s)
        setup_sample(D[s])
        P(f"  sample {s}: {D[s]['n']:,d} pairs, {D[s]['R']} skies, {int(np.isfinite(D[s]['rdat']).sum())} cells with data")
    sky_log = {s: json.load(open(os.path.join(C.HERE, f"of1_skies_{s}.json"))) for s in ("U", "S")}
    P("  sky checks: " + "; ".join(f"{s} P0 {sky_log[s]['P0_uniform_pool_identity']}, max recomposition dev {sky_log[s]['max_recompose_dev']:.1e}, "
                                      f"unresolved max {max(v['unresolved'] for v in sky_log[s]['skies'].values())}" for s in ("U", "S")))
    WH = {"U": ["U"], "S": ["S"], "J": ["U", "S"]}
    single = ["a", "b", "c", "d", "e", "f"]
    jobs = []
    for w in WH:
        jobs.append(([], WH[w], {}))
        for t in single:
            jobs.append(([t], WH[w], {}))
        for t1, t2 in itertools.combinations(single, 2):
            jobs.append(([t1, t2], WH[w], {}))
    with mp.get_context("fork").Pool(nproc) as Pp:
        res = Pp.map(run_model, jobs)
    P(f"\n[stage 1] {len(res)} fits ({time.time() - t0:.0f} s)")
    RES["fits"] = res
    byw = {w: {r["terms"]: r for r in res if r["which"] == "+".join(WH[w])} for w in WH}
    # forward selection beyond pairs (no constant a), joint and per sample
    best_na = {}
    for w in WH:
        cur = min((r for k, r in byw[w].items() if "a" not in k and len(k) <= 2), key=lambda r: r["aic"])
        while True:
            cand = [t for t in "bcdef" if t not in cur["terms"]]
            if not cand:
                break
            with mp.get_context("fork").Pool(nproc) as Pp:
                rr = Pp.map(run_model, [(list(cur["terms"]) + [t], WH[w], {}) for t in cand])
            nb = min(rr, key=lambda r: r["aic"])
            for r in rr:
                byw[w][r["terms"]] = r
            if nb["aic"] < cur["aic"] - 2:
                cur = nb
            else:
                break
        best_na[w] = cur
    P(f"[stage 2] forward selection done ({time.time() - t0:.0f} s): " + "; ".join(f"{w} best without a: {best_na[w]['terms']} (AIC {best_na[w]['aic']:.1f})" for w in WH))
    # rho for Newton, every single term, the best pair and the best model without a
    rjobs = []
    for w in WH:
        for t in ["", "b", "c", "d", "e", "f"]:
            rjobs.append((list(t), WH[w], {}))
        if len(best_na[w]["terms"]) > 1:
            rjobs.append((list(best_na[w]["terms"]), WH[w], {}))
    with mp.get_context("fork").Pool(nproc) as Pp:
        rr = Pp.map(rho_of, rjobs)
    RHO = {(r["which"], r["terms"]): r for r in rr}
    RES["rho"] = rr
    # alpha = 1 variant (information): Newton, singles, joint
    with mp.get_context("fork").Pool(nproc) as Pp:
        rv = Pp.map(run_model, [(list(t), ["U", "S"], {"al": 1.0}) for t in ["", "a", "b", "c", "d", "f"]])
        rvr = Pp.map(rho_of, [(list(t), ["U", "S"], {"al": 1.0}) for t in ["", "b", "c", "d", "f"]])
    RES["thermal_variant"] = dict(fits=rv, rho=rvr)
    P(f"[stage 3] rho and thermal variant ({time.time() - t0:.0f} s)")

    # ---------------- print fit tables
    for w in WH:
        P(f"\n=== fits on {w} ({'+'.join(WH[w])}), alpha = 1.39 baseline; chi2 over {byw[w]['']['ncell']} cells ===")
        P("| model | k | chi2 | Delta chi2 vs Newton | AIC | parameters | rho (flat offset left) |")
        P("|---|---|---|---|---|---|---|")
        c0 = byw[w][""]["chi2"]
        rows = sorted(byw[w].values(), key=lambda r: r["aic"])
        for r in rows:
            rh = RHO.get(("+".join(WH[w]), r["terms"]))
            rs = f"{rh['rho']:+.4f} +- {rh['rho_err']:.4f}" if rh else ""
            if r["terms"] == "a":
                rs = f"(a itself) {r['th']['a']:+.4f} +- {r['err']['a']:.4f}"
            P(f"| {r['terms'] or 'Newton'} | {r['k']} | {r['chi2']:.1f} | {c0 - r['chi2']:+.1f} | {r['aic']:.1f} | {fmt_th(r['th'], r['err'])} | {rs} |")
    P("\n=== thermal variant (alpha = 1 fixed), joint ===")
    for r in rv:
        P(f"  {r['terms'] or 'Newton'}: chi2 {r['chi2']:.1f}, {fmt_th(r['th'], r['err'])}")
    for r in rvr:
        P(f"  rho({r['terms'] or 'Newton'}) = {r['rho']:+.4f} +- {r['rho_err']:.4f}")

    # ---------------- words (joint)
    J = byw["J"]
    rho0 = RHO[("U+S", "")]
    singles = {t: J[t] for t in single}
    best_single = min(singles.values(), key=lambda r: r["aic"])
    cands = [J[t] for t in "bcdef"] + [best_na["J"]]
    word, why = "OFFSET NOT IDENTIFIED", ""
    for cnd in cands:
        rh = RHO.get(("U+S", cnd["terms"]))
        if rh is None:
            continue
        others = [r for t, r in singles.items() if t not in cnd["terms"]]
        margin = min(o["aic"] for o in others) - cnd["aic"]
        if abs(rh["rho"]) < 2 * rh["rho_err"] and margin >= 9:
            word, why = "OFFSET IDENTIFIED", f"{cnd['terms']}: rho {rh['rho']:+.4f} +- {rh['rho_err']:.4f}, AIC margin {margin:.1f}"
            break
    if word != "OFFSET IDENTIFIED":
        rb = RHO.get(("U+S", best_na["J"]["terms"]))
        if rb and abs(rb["rho"]) <= abs(rho0["rho"]) / 2:
            word, why = "OFFSET PARTLY IDENTIFIED", f"best without a = {best_na['J']['terms']}: rho {rb['rho']:+.4f} vs rho0 {rho0['rho']:+.4f}"
        else:
            why = (f"best without a = {best_na['J']['terms']}: rho {rb['rho']:+.4f} +- {rb['rho_err']:.4f} vs rho0 {rho0['rho']:+.4f} +- {rho0['rho_err']:.4f}"
                   if rb else "")
    P(f"\n*** WORD (joint U + S, alpha 1.39): {word} *** ({why}); best single term by AIC: {best_single['terms']}")
    RES["word"] = dict(word=word, why=why, best_single=best_single["terms"], best_no_a=best_na["J"]["terms"], rho0=rho0)
    for w in ("U", "S"):
        bs = min((byw[w][t] for t in single), key=lambda r: r["aic"])
        P(f"  (information) {w}: best single {bs['terms']}, best without a {best_na[w]['terms']}, rho0 {RHO[(w, '')]['rho']:+.4f} +- {RHO[(w, '')]['rho_err']:.4f}")

    # ---------------- variants a_M, a_C, d_L (information)
    info = {}
    for nm, extra in (("a_M", "aM"),):
        STEP["aM"] = 0.01; START["aM"] = 0.0; BOUNDS["aM"] = (-0.5, 0.5); TERMS["aM"] = ["a", "aM"]
        info[nm] = fit(["a", "aM"], [D["U"], D["S"]])
    for s in ("U", "S"):
        D[s]["p_link"] = D[s]["p_ol"]
    info["d_L"] = fit(["sd", "mu"], [D["U"], D["S"]])
    info["d_L_rho"] = fit(["a", "sd", "mu"], [D["U"], D["S"]])
    for s in ("U", "S"):
        D[s]["p_link"] = D[s]["p_ruwe"]
    P("\n=== information variants (joint) ===")
    P(f"  a_M (mass dependence): {fmt_th(info['a_M']['th'], info['a_M']['err'])}, chi2 {info['a_M']['chi2']:.1f}")
    P(f"  d_L (over-luminosity-linked companions): {fmt_th(info['d_L']['th'], info['d_L']['err'])}, chi2 {info['d_L']['chi2']:.1f}; "
      f"with a: a {info['d_L_rho']['th']['a']:+.4f} +- {info['d_L_rho']['err']['a']:.4f}")
    RES["variants"] = info

    # ---------------- tables
    bestJ = best_na["J"]["th"]
    bestJa = RHO.get(("U+S", best_na["J"]["terms"]), rho0)["th"]
    RES["tables"] = {}
    for s in ("U", "S"):
        P(f"\n=== excess by variable, sample {s} (quintiles; data median / mock median - 1; 'best' = joint best without a: {best_na['J']['terms']}) ===")
        RES["tables"][s] = {}
        for v in ("distance", "separation", "ang_sep", "G_faint", "bp_rp", "ruwe_max", "M_tot", "sigv_over_vc", "overlum"):
            t = group_table(D[s], bestJ, v)
            RES["tables"][s][v] = t
            P(f"  {v:13s} " + " | ".join(f"[{x['lo']:.3g},{x['hi']:.3g}) n{x['n']} {x['ex_newton']:+.3f}/{x['ex_best']:+.3f}+-{x['err']:.3f}" for x in t))
    # ---------------- rise (U)
    P("\n=== rise with separation on U (mid 2-30 minus close 0.3-2 kAU) ===")
    RES["rise"] = {}
    for nm, th in (("Newton a1.39", {}), ("Newton thermal", {"al": 1.0}), (f"best without a ({best_na['J']['terms']})", bestJ),
                   (f"best + a", bestJa)):
        r = rise(D["U"], th)
        RES["rise"][nm] = r
        P(f"  {nm:28s} close {r['close'][0]:+.4f} +- {r['close'][1]:.4f}  mid {r['mid'][0]:+.4f} +- {r['mid'][1]:.4f}  rise {r['rise'][0]:+.4f} +- {r['rise'][1]:.4f}")
    # ---------------- per footing gamma (information)
    RES["gamma_info"] = {}
    fl = 1.0 + bestJa.get("a", rho0["rho"])
    for s in ("S", "U"):
        Dd = D[s]; c = Dd["c"]
        Mt = (c["M1_msun"] + c["M2_msun"]) * C.MSUN; gN = C.G * Mt / (c["sep_kAU"] * C.KAU) ** 2
        m = (c["sep_kAU"] >= 2.0) & (c["sep_kAU"] < 30.0)
        for f in C.FOOTS:
            g0 = H.gamma_fit(gN, Dd["vt"], f, np.random.default_rng(20261203), m)
            g1 = H.gamma_fit(gN, Dd["vt"] / fl, f, np.random.default_rng(20261203), m)
            RES["gamma_info"][f"{s}_{f}"] = dict(raw=[g0[0], g0[1]], deflated=[g1[0], g1[1]], factor=fl)
            P(f"  (information) gamma-hat {s} 2-30 kAU {f}: raw {g0[0]:.4f} +- {g0[1]:.4f}; data / {fl:.4f}: {g1[0]:.4f} +- {g1[1]:.4f}")
    P(f"[stage 4] tables, rise, gamma ({time.time() - t0:.0f} s)")
    json.dump(RES, open(os.path.join(C.HERE, "of1_fit.json"), "w"), indent=1, default=float)
    open(os.path.join(C.HERE, "of1_fit.out"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
