#!/usr/bin/env python3
"""SYN5 fits (CANDIDATES.md, 5ea559d71a). python3 -B syn5_fit.py [--mutate] -> syn5_fit.json / .out (or _MUTATE). Needs syn5_rows.json.
Adopts nothing. kappa = 1/2 FITTED. Footings never pooled."""
import os, sys, json, math
sys.dont_write_bytecode = True
import numpy as np
from scipy.stats import chi2 as X2
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); MUT = "--mutate" in sys.argv; TAG = "syn5_fit_MUTATE" if MUT else "syn5_fit"
J = json.load(open(os.path.join(HERE, "syn5_rows.json"))); OUT, RES = [], {}; CH = {}
def P(s): print(s, flush=True); OUT.append(str(s))
def ok(n, c, m): CH[n] = bool(c); P(f"[{'PASS' if c else 'FAIL'}] {n}: {m}")
def gls(D, C, X):
    Li = np.linalg.inv(np.linalg.cholesky(C)); b, *_ = np.linalg.lstsq(Li @ X, Li @ D, rcond=None); r = Li @ (D - X @ b); return float(r @ r), b, np.sqrt(np.diag(np.linalg.pinv((Li @ X).T @ (Li @ X))))
# ---- K1: CAG6's rows through this code
C6 = json.load(open(os.path.join(REPO, "closure_2026_11_19", "CAG6_cross_scale_lensing_deficit", "cag6_results.json")))["footings"]["canonical"]["rows"]
D6 = np.array([r["D"] for r in C6]); S6 = np.diag([r["sig"] ** 2 for r in C6]); o6 = np.ones(19); p6 = np.array([r["cls"] == "P" for r in C6])
k1 = [gls(D6[p6], S6[np.ix_(p6, p6)], o6[p6][:, None])[0], gls(D6, S6, np.c_[o6, [r["fh"][0] for r in C6]])[0], gls(D6, S6, np.c_[o6, [r["logM"] for r in C6]])[0]]
ok("K1", abs(k1[0] - 57.1) < .06 and abs(k1[1] - 47.66) < .01 and abs(k1[2] - 53.35) < .01, "CAG6 within-P constant / H2b / H3m: " + " / ".join(f"{x:.2f}" for x in k1) + " (57.1 / 47.66 / 53.35)")
SE2 = {"lg_field", "mw_classical", "m31_bright", "mw_ufd", "coma_udg"}
def cov(R, kind="full", floor=.07):
    n = len(R); id_ = [r["id"] for r in R]; e = np.array([r["e"] for r in R]); st = np.array([r["st"] for r in R]); f = np.array([r["f"] for r in R]); q = np.array([r["q"] for r in R]); cl = np.array([r["cls"] for r in R])
    on = lambda *k: np.array([1. if i in k else 0. for i in id_]); C = np.diag([r["s"] ** 2 + floor ** 2 for r in R])
    if kind == "cag6": return C
    m = [-.10 * e * st * (1 - on("rc100", "hud", "agc114905", *SE2)), -.10 * e * st * q, .04 * on("lov2500", "lov500", "xcop_core", "xcop_02", "xcop_500", "xray_ell"),
         .025 * on("kids_late", "kids_early", "li_200", "li_1M", "slacs", "efeds5", "efeds20", "xxl", "hsc", "kidscl", "pointed", "clash", "bullet"), -.03 * e * f * np.isin(cl, ["group", "cluster"])]
    for s, k in ((.03, ("sparc_in", "sparc_out")), (.02, ("mw_kz", "mw_out")), (.07, ("hud", "agc114905")), (.03, ("kids_late", "kids_early")), (.03, ("li_200", "li_1M")), (.03, ("sluggs_low", "sluggs_massive")), (.04, ("lov2500", "lov500")), (.05, ("efeds5", "efeds20")), (.03, ("xcop_core", "xcop_02", "xcop_500")), (.03, ("hsc", "kidscl")), (.10, SE2)): m.append(s * on(*k))
    C = C + sum(np.outer(v, v) for v in m); return np.diag(np.diag(C)) if kind == "independent" else C
VAR = {"law speed": "V", "g_bar": "gN", "hot-gas fraction": "f", "baryon mass": "M", "dynamical time / age": "tau"}
lx = lambda R, k: np.log10([max(r[k], .003) if k == "f" else r[k] for r in R])
def ten(R, D, C, keys=VAR):
    n = len(R); o = np.ones(n); T = {}; c0 = gls(D, C, o[:, None]); T["constant"] = dict(chi2=c0[0], dof=n - 1, p=float(X2.sf(c0[0], n - 1)), b=list(c0[1]))
    for nm, k in keys.items():
        x = lx(R, k); c, b, s = gls(D, C, np.c_[o, x]); T[nm + ", line"] = dict(chi2=c, dof=n - 2, p=float(X2.sf(c, n - 2)), b=list(b), se=list(s))
        u = np.unique(x); best = min(((*gls(D, C, np.c_[x <= t, x > t].astype(float))[:2], t) for t in .5 * (u[1:] + u[:-1])), key=lambda z: z[0]); T[nm + ", step"] = dict(chi2=best[0], dof=n - 3, p=float(X2.sf(best[0], n - 3)), b=list(best[1]), at=float(10 ** best[2]))
    return T
def best(T): k = max((x for x in T if x != "constant"), key=lambda x: T[x]["p"]); return k, T[k]
def word(T): return "ONE VARIABLE ORDERS THEM" if best(T)[1]["p"] >= .05 else "NONE DOES"
def line(T): k, b = best(T); return f"{k}: chi2 {b['chi2']:.0f} / {b['dof']}, p {b['p']:.2g} -> {word(T)}"
for f, R in J["rows"].items():
    D = np.array([r["D"] for r in R]); C = cov(R); N = len(R); lab = f"[{f}]"; r_ = RES[f] = {}
    x = lx(R, "tau"); t = gls(.1 + .2 * x, C, np.c_[np.ones(N), x])[1]; ok(f"K3 {f}", abs(t[0] - .1) < 1e-9 and abs(t[1] - .2) < 1e-9 and N == 42, f"planted line returned, {N} rows")
    if MUT: D = .1 + .2 * x + .03 * np.random.default_rng(7).standard_normal(N)
    T = ten(R, D, C); r_["frozen"] = T; r_["word"] = word(T)
    P(f"\n================ {lab} all {N} rows, shared errors in. Constant: chi2 {T['constant']['chi2']:.1f} / {N - 1}")
    for k, v in T.items():
        if k != "constant": P(f"  {k:28s} chi2 {v['chi2']:7.1f} / {v['dof']}  p {v['p']:.2g}  " + (f"slope {v['b'][1]:+.3f} +- {v['se'][1]:.3f} per dex" if "se" in v else f"{v['b'][0]:+.2f} below, {v['b'][1]:+.2f} above {v['at']:.3g}"))
    P(f"{lab} WORD: {r_['word']} (best of ten p {best(T)[1]['p']:.2g}; chance that noise alone lifts one of ten false ones over 0.05: at most 0.40)")
    if MUT: continue
    for kd in ("independent", "cag6"): T1 = ten(R, D, cov(R, kd)); r_[kd] = [word(T1), best(T1)[0], best(T1)[1]]; P(f"{lab} errors {kd}: {line(T1)}")
    def sub(name, keep, DD=None, show=False):
        RR = [r for r in R if keep(r)]; d = np.array([(DD or (lambda r: r["D"]))(r) for r in RR]); T_ = ten(RR, d, cov(RR)); r_[name] = dict(n=len(RR), word=word(T_), best=best(T_)[0], **{k: v for k, v in best(T_)[1].items() if k != "se"}); P(f"{lab} {name} ({len(RR)} rows): {line(T_)}")
        if show:
            for k, v in T_.items(): P(f"      {k:28s} chi2 {v['chi2']:6.1f} / {v['dof']}  p {v['p']:.2g} " + (f" slope {v['b'][1]:+.3f}" if "se" in v else f" {v['b'][0]:+.2f} / {v['b'][1]:+.2f} at {v['at']:.3g}" if "at" in v else ""))
        return T_, RR, d
    al = lambda r: True; nh = lambda r: r["cls"] != "hosted"; nd = lambda r: r["cls"] not in ("hosted", "diffuse")
    sub("variant S, early stars +0.15 dex", al, lambda r: r["DS"]); sub("diffuse discs at the central chain", al, lambda r: {"canonical": -.647, "alt": -.686}[f] if r["id"] == "hud" else r["D"])
    T_, RR, d = sub("without hosted dwarfs and globulars", nh, show=True); r_["no hosted table"] = T_
    sub("the same, variant S", nh, lambda r: r["DS"]); T_, RR, d = sub("without hosted systems and diffuse discs", nd, show=True); r_["no hosted, no diffuse table"] = T_
    sub("the same, variant S ", nd, lambda r: r["DS"])
    for c_ in ("disc", "diffuse", "lens", "early", "group", "cluster", "hosted"): sub(f"without class {c_}", lambda r: r["cls"] != c_)
    cg = {"kids_late", "diskmass", "mw_kz", "kids_early", "atlas3d", "pne", "sluggs_low", "sluggs_massive", "slacs", "xray_ell", "pairs", "kt_groups", "erass1_groups", "lov2500", "lov500", "xcop_core", "xcop_02", "xcop_500", "hsc", "kidscl", "clash", "bullet"}; sub("CAG6's kinds of row, today's values", lambda r: r["id"] in cg)
    for nm, kp in (("all rows", al), ("without hosted", nh), ("without hosted and diffuse", nd)):
        RR = [r for r in R if kp(r)]; d = np.array([r["D"] for r in RR]); g = next((x for x in np.arange(.07, .8, .005) if best(ten(RR, d, cov(RR, floor=x)))[1]["p"] >= .05), None); r_["floor " + nm] = [float(g), best(ten(RR, d, cov(RR, floor=g)))[0]]; P(f"{lab} floor at which one of the ten first reaches p 0.05, {nm}: {g:.3f} dex ({r_['floor ' + nm][1]})")
    for nm, kp in (("all rows", al), ("without hosted", nh)):
        RR = [r for r in R if kp(r)]; d = np.array([r["D"] for r in RR]); a = ten(RR, d, cov(RR), {"tau from g_obs": "tau_obs"}); P(f"{lab} dynamical time from g_obs instead ({nm}): " + "; ".join(f"{k} chi2 {v['chi2']:.0f} / {v['dof']}, p {v['p']:.2g}" for k, v in a.items() if k != "constant"))
    # tau at fixed sign: same tau, opposite misfit
    I = {r["id"]: r for r in R}; P(f"{lab} pairs of rows at the same place in a variable: " + "; ".join(f"{a} {I[a]['D']:+.2f} against {b} {I[b]['D']:+.2f} at {nm} {I[a][k]:.2g} / {I[b][k]:.2g}" for a, b, nm, k in (("hud", "xcop_core", "tau", "tau"), ("tdg", "coma_udg", "tau", "tau"), ("hud", "efeds20", "g_bar", "gN"), ("sparc_out", "hsc", "g_bar", "gN"), ("hud", "sparc_out", "speed", "V"), ("kids_late", "kids_early", "mass", "M"))))
    # post hoc: two descriptions of two variables
    def two(nm, X, RR, d): c, b, s = gls(d, cov(RR), X); n = len(RR) - X.shape[1]; p = float(X2.sf(c, n)); r_["POST HOC " + nm] = dict(chi2=c, dof=n, p=p, b=list(b), se=list(s)); P(f"{lab} POST HOC {nm}: chi2 {c:.0f} / {n}, p {p:.2g}; " + " ".join(f"{u:+.3f}+-{w:.3f}" for u, w in zip(b, s)))
    for nm, kp in (("all rows", al), ("without hosted", nh)):
        RR = [r for r in R if kp(r)]; d = np.array([r["D"] for r in RR]); o = np.ones(len(RR)); two(f"hot gas and tau, {nm}", np.c_[o, lx(RR, "f"), lx(RR, "tau")], RR, d); two(f"hot gas and g_bar, {nm}", np.c_[o, lx(RR, "f"), lx(RR, "gN")], RR, d)
    # second currency
    fb = {r["id"]: r["D"] for r in R}; li = {"canonical": (1.53, 1.454), "alt": (1.47, 1.443)}[f]; sh = math.log10(li[0]) - fb["li_200"]; fb["li_200"] = math.log10(li[0]); fb["li_1M"] = math.log10(li[1]); fb["kids_late"] += sh; fb["kids_early"] += sh
    fb.update(J["floor_resid"]); fb["xcop_500"] = -.063; one = {"lov500", "erass1_groups", "kt_groups", "pairs"} | set(J["floor_resid"]) | {"xcop_core", "xcop_02", "clash", "bullet"}
    keep = lambda r: r["id"] not in one; T_, RR, d = sub("SECOND CURRENCY, form B (rule 6 as worded, rule 5 as written), two-sided rows only", keep, lambda r: fb[r["id"]]); r_["form B D"] = fb; sub("the same without hosted systems", lambda r: keep(r) and nh(r), lambda r: fb[r["id"]])
    P(f"{lab} form B rows that differ from the law's: " + ", ".join(f"{k} {fb[k]:+.3f}" for k in ("kids_late", "kids_early", "li_200", "li_1M", "xcop_500", *J["floor_resid"])))
    P(f"{lab} largest misses in units of the row's own full error, law: " + ", ".join(f"{i} {z:+.1f}" for z, i in sorted(((r["D"] / math.sqrt(C[j, j]), r["id"]) for j, r in enumerate(R)), key=lambda t: -abs(t[0]))[:14]))
json.dump(dict(checks=CH, res=RES), open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float); 
bad = MUT and all(RES[f]["word"] == "ONE VARIABLE ORDERS THEM" for f in RES)
if MUT: P("MUTATE: the word changed on both footings, exit 1" if bad else "MUTATE DID NOT BITE")
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED.\n"); sys.exit(1 if bad else 0 if all(CH.values()) else 2)
