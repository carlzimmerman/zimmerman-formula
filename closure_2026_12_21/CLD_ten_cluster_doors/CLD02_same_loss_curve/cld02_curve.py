#!/usr/bin/env python3
"""CLD02 step 1 (input only, reads no lensing row): the retained gas fraction against M500 from pointed HYDROSTATIC masses on disk.
Samples: Lovisari+20 (120, XMM), Lovisari+15 (20 groups, XMM), Sun+09 (23 groups measured at r500, Chandra), Landry+13 (34, Chandra). Left out: Eckert+16 and
Mahdavi+13 (lensing in the mass or the radius), Croston+08, Maughan+08 (no hydrostatic mass per cluster), Vikhlinin+09 and Pratt+09 (relations only: compared), X-COP (it is a graded row).
Model: lg Mgas = a + d_k + b lg(M500 / 1e14), intrinsic scatter s, one normal population per sample, errors in both axes (gas is read inside R500, so an error in M500 moves it by
0.40 of itself), offsets d_k of the four samples ~ N(0, sd). Three frames: the papers' (h 0.7), and this framework's distances at h 0.672 and 0.686.
    python3 -I cld02_curve.py -> cld02_curve.json, cld02_curve.out       kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import csv, importlib.util, json, math, os, re, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); X = os.path.join(REPO, "_external_data", "gs4"); OUT = []; LN = math.log(10)
def P(s=""): print(s, flush=True); OUT.append(s)
IN = list(csv.DictReader(open(os.path.join(REPO, "rebuild_2026_10_22", "GS4_pointed_gas_offset", "gs4_inputs.csv")))); ER = {}
def tsv(p):
    L = [l.rstrip("\n") for l in open(p, errors="replace") if not l.startswith("#") and l.strip()]; H = [h.strip() for h in L[0].split("\t")]; return [dict(zip(H, [t.strip() for t in l.split("\t")])) for l in L[3:]]
fl = lambda s: float(s) if s not in ("", None) else 0.0
for r in tsv(os.path.join(X, "lovisari20", "table3.tsv")): ER["L20", r["PLCKESZ"]] = ((fl(r["E_M500"]) + fl(r["e_M500"])) / 2 / float(r["M500"]), (fl(r["E_Mg500"]) + fl(r["e_Mg500"])) / 2 / float(r["Mg500"]))
for l in open(os.path.join(REPO, "real_research", "data", "lovisari2015_groups.tsv")):
    if not l.startswith(("#", "name")) and l.strip(): c = l.rstrip("\n").split("\t"); ER["L15", c[0]] = (float(c[7]) / float(c[6]), float(c[9]) / float(c[8]))
def val(s):
    """value and mean error of a LaTeX cell a^{+b}_{-c} or a \\pm b"""
    n = [float(x) for x in re.findall(r"\d+\.?\d*", s.replace("\\pm^", "^"))]; return n[0], float(np.mean(n[1:3])) if len(n) > 1 else 0.0
T = open(os.path.join(X, "sun09", "x", "ms.tex")).read().split("\n"); i0 = next(i for i, l in enumerate(T) if "Derived properties of groups (I:" in l); i1 = next(i for i, l in enumerate(T) if "Derived properties of groups (II:" in l)
for l in T[i0:i1]:
    c = [t.strip() for t in l.split("&")]
    if len(c) < 9 or c[3].startswith("(") or not c[5] or not c[6]: continue
    try: m, em = val(c[5]); f, ef = val(c[6]); ER["S09", re.sub(r"\s*\(.*\)", "", c[0])] = (em / m, .4 * em / m)
    except Exception: pass
for fn in ("vikh_poly_masses_1.tex", "vikh_poly_masses_2.tex"):
    cur = None
    for l in open(os.path.join(X, "landry13", "x", fn)):
        m = re.match(r"\\underline\{(.+?)\}", l)
        if m: cur = m[1]; continue
        if l.startswith("& Vikh") and cur: q = [val(t) for t in l.split("&")[2:]]; ER["L13", cur] = (q[6][1] / q[6][0], q[5][1] / q[5][0])
sp = importlib.util.spec_from_file_location("ocs1_formb", os.path.join(REPO, "closure_2026_11_19", "OCS1_independent_outer_cluster_shear", "ocs1_formb.py")); F = importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
CATS = ("L20", "L15", "S09", "L13"); D = {c: [] for c in CATS}; miss = 0
for r in IN:
    if r["cat"] not in CATS: continue
    e = ER.get((r["cat"], r["name"])); miss += e is None; e = e or (.15, .05); h = float(r["h"]) / .7; D[r["cat"]].append((float(r["z"]), math.log10(float(r["M500"]) * h / 1e14), math.log10(float(r["Mgas"]) * h ** 2.5), max(e[0], .02) / LN, max(e[1], .01) / LN))
D = {c: np.array(v) for c, v in D.items()}; P("CLD02 curve: gas fraction from pointed hydrostatic masses; no lensing number is read. kappa = 1/2, 5.41 and L* FITTED; adopts nothing")
P("clusters: " + ", ".join(f"{c} {len(v)}" for c, v in D.items()) + f"; without a parsed error {miss}; median error of M500 " + ", ".join(f"{c} {np.median(v[:, 3]) * LN:.2f}" for c, v in D.items()))
def fit(D, sd=.04, only=None):
    """maximum of the joint density; returns a, b, s, offsets and the covariance of (a, b) with the sample offsets in it"""
    C = [c for c in D if only is None or c in only]; n = len(C)
    def nll(p):
        a, b, ls = p[:3]; s2 = math.exp(2 * ls); v = .5 * sum((p[3 + i] / sd) ** 2 for i in range(n))
        for i, c in enumerate(C):
            _, x, y, ex, ey = D[c].T; mu, t2 = p[3 + n + i], math.exp(2 * p[3 + 2 * n + i]); A = t2 + ex ** 2; B = b * t2 + .4 * ex ** 2; G = b * b * t2 + s2 + ey ** 2; det = A * G - B * B; u, w = x - mu, y - a - p[3 + i] - b * mu; v += .5 * np.sum(np.log(det) + (G * u * u - 2 * B * u * w + A * w * w) / det)
        return v
    p0 = np.r_[13.0, 1.2, math.log(.05), np.zeros(n), [D[c][:, 1].mean() for c in C], [math.log(D[c][:, 1].std() + 1e-3) for c in C]]; r = minimize(nll, p0, method="BFGS"); r = minimize(nll, r.x, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-7, fatol=1e-9)); r = minimize(nll, r.x, method="BFGS"); p, H, e = r.x, np.zeros((len(r.x),) * 2), 1e-3
    I = np.eye(len(p)) * e
    for i in range(len(p)):
        for j in range(i, len(p)): H[i, j] = H[j, i] = (nll(p + I[i] + I[j]) - nll(p + I[i] - I[j]) - nll(p - I[i] + I[j]) + nll(p - I[i] - I[j])) / 4 / e / e
    V = np.linalg.inv(H); return dict(a=p[0], b=p[1], s=math.exp(p[2]), off={c: p[3 + i] for i, c in enumerate(C)}, cov=V[:2, :2].tolist(), nll=float(r.fun))
def frame(h):
    o = {}
    for c, v in D.items(): q = np.array([math.log10(F.qd(z, h)) for z in v[:, 0]]); w = v.copy(); w[:, 1] += q; w[:, 2] += 2.5 * q; o[c] = w
    return o
fg = lambda f, M: 10 ** (f["a"] + f["b"] * math.log10(M / 1e14)) / M; ef = lambda f, M: math.sqrt(np.array([1, math.log10(M / 1e14)]) @ np.array(f["cov"]) @ np.array([1, math.log10(M / 1e14)]))
R = {"h70": fit(D)}; f0 = R["h70"]; P(f"\npapers' frame (h 0.7): lg Mgas = {f0['a']:.4f} + {f0['b']:.4f} lg(M500 / 1e14); errors {math.sqrt(f0['cov'][0][0]):.4f}, {math.sqrt(f0['cov'][1][1]):.4f}; intrinsic scatter {f0['s']:.3f} dex in gas at fixed mass; sample offsets " + ", ".join(f"{c} {v:+.3f}" for c, v in f0["off"].items()))
for lab, kw in (("offsets' size 0.02", dict(sd=.02)), ("offsets' size 0.08", dict(sd=.08)), ("without Landry+13", dict(only=("L20", "L15", "S09"))), ("without Lovisari+20", dict(only=("L15", "S09", "L13"))), ("XMM only", dict(only=("L20", "L15"))), ("Chandra only", dict(only=("S09", "L13")))): R[lab] = fit(D, **kw)
for h in (.672, .686): R[f"rec|{h}"] = fit(frame(h))
MG = (3e13, 5e13, 1e14, 2e14, 4e14, 7e14, 1.2e15); P("\ngas fraction at M500 =            " + "  ".join(f"{m:7.1e}" for m in MG))
for k, f in R.items(): P(f"  {k:28s} " + "  ".join(f"{fg(f, m):7.4f}" for m in MG) + f"   (b {f['b']:.3f}, s {f['s']:.3f})")
P("  error of the first line, dex  " + "  ".join(f"{ef(f0, m):7.3f}" for m in MG)); Eh = lambda z: math.sqrt(.3 * (1 + z) ** 3 + .7)
lit = {"Pratt+09, 41 hydrostatic": lambda m: math.exp(-2.37 + .21 * math.log(m / 2e14)), "Vikhlinin+09 f_g(M)": lambda m: (.125 + .037 * math.log10(m * .7 / 1e15)) * (.72 / .7) ** 1.5, "Sun+09 groups + clusters": lambda m: .0616 * (.73 / .7) ** 1.5 * (m * .7 / .73 / 1e13) ** .135, "Lovisari+20 M-Mgas, z 0.2": lambda m: 1e14 * 10 ** ((math.log10(m / 6e14) - .073 + .317 * math.log10(Eh(.2) / Eh(.2))) / .802) / m, "Popesso+24 optical stacks": lambda m: 2.23e-7 * m ** .39}
for k, g in lit.items(): P(f"  {k:28s} " + "  ".join(f"{g(m):7.4f}" for m in MG) + "   (published)")
M = np.concatenate([v[:, 1] for v in D.values()]) + 14; G = np.concatenate([v[:, 2] for v in D.values()]); P("\nmedian per mass bin (no model): " + "; ".join(f"{lo}-{hi} {10 ** np.median((G - M)[(M >= lo) & (M < hi)]):.4f} (n {int(((M >= lo) & (M < hi)).sum())})" for lo, hi in ((13.1, 13.6), (13.6, 13.9), (13.9, 14.2), (14.2, 14.5), (14.5, 14.7), (14.7, 14.85), (14.85, 15.0), (15.0, 15.3))))
# ---------------- the adopted curve: slope and scatter from the four samples, level = plain mean over the six hydrostatic sources on disk, one vote each
V = dict(f0["off"]); L_ = lambda g, lo, hi: float(np.mean([math.log10(g(m) / fg(f0, m)) for m in np.logspace(math.log10(lo), math.log10(hi), 21)])); V["V09"] = L_(lit["Vikhlinin+09 f_g(M)"], 1e14 / .7, 1e15 / .7); V["P09"] = L_(lit["Pratt+09, 41 hydrostatic"], 1e13, 1e15)
sh = float(np.mean(list(V.values()))); se = float(np.std(list(V.values()), ddof=1) / math.sqrt(len(V))); P(f"\nlevel, one vote per source (dex from the fitted line): " + ", ".join(f"{k} {v:+.3f}" for k, v in V.items()) + f"; mean {sh:+.4f} +- {se:.4f}")
A = {k: dict(a=R[k]["a"] + sh, b=R[k]["b"], s=R[k]["s"]) for k in ("h70", "rec|0.672", "rec|0.686")}; R["adopted"] = dict(A, votes=V, shift=sh, e_level=se, e_slope=math.sqrt(f0["cov"][1][1]))
sg = importlib.util.spec_from_file_location("sbc1_ro", os.path.join(REPO, "closure_2026_11_19", "SBC1_cluster_stellar_budget", "sbc1_stars.py")); ST = importlib.util.module_from_spec(sg); sg.loader.exec_module(ST); fs = lambda m, z=.1: ST.mstar_a22(m, z, .07, 1.) / m
P("adopted, h 0.7: gas fraction  " + "  ".join(f"{fg(A['h70'], m):7.4f}" for m in MG)); P("  stars (SBC1: Akino+22 x 1.07)" + "  ".join(f"{fs(m):7.4f}" for m in MG))
for h in (.7, .672, .686): q = .7 / h; P(f"  retained fraction d, h {h}    " + "  ".join(f"{q ** 1.5 * (fg(A['h70'], m / q) + fs(m / q)) / .157:7.3f}" for m in MG))
P("  Magneticum d = 0.821 w^-0.051  " + "  ".join(f"{.821 * (m / (5e14 / .704)) ** -.051:7.3f}" for m in MG) + "   (Angelinelli+23, arXiv 2305.09733, table A.2, w = M500 / 5e14 h^-1, their h 0.704)")
json.dump(R, open(os.path.join(HERE, "cld02_curve.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cld02_curve.out"), "w").write("\n".join(OUT) + "\n")
