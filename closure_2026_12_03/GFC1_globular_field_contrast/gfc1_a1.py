#!/usr/bin/env python3
"""GFC1 Amendment A1 (AMENDMENT_A1_MIXTURE.md, committed alone before any A1 number). POST HOC, information only.
Cluster + field mixture membership; everything else as frozen (FROZEN_CRITERIA.md, b2ec9fa111; gfc1_run.py with D1-D6).
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.   python3 -B gfc1_a1.py <cone dir>"""
import os, sys, json, math, re
import numpy as np
from astropy.io import fits
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DRX = os.path.join(ROOT, "closure_2026_12_02", "DRX1_dr4_reframing_search")
CONES = sys.argv[1]
exec(open(os.path.join(DRX, "survey_newton_model_spread.py")).read().split("for Re,rt,lab")[0])   # model(), unedited
SAMPLE = ["NGC 104", "NGC 3201", "NGC 4372", "BH 140", "NGC 4833", "NGC 5139", "NGC 6121", "NGC 6171", "NGC 6218",
          "NGC 6254", "NGC 6266", "NGC 6304", "NGC 6352", "HP 1", "Ter 1", "NGC 6397", "Ter 5", "Ter 9", "NGC 6540",
          "VVV-CL160", "NGC 6544", "NGC 6553", "IC 1276", "NGC 6626", "NGC 6656", "NGC 6752", "NGC 6809"]
NMIN, STATMAX, FLOOR, ERRINF, BOOT, DM = 40, 0.10, 0.02, 1.1, 100, 0.05
lines = []
def P(s=""): print(s, flush=True); lines.append(s)
def num(x): return float(x.split("+-")[0].strip())
par = {}
for l in open(os.path.join(ROOT, "real_research/data/globular_clusters/baumgardt_gc_parameters.tsv")):
    if l.startswith("#") or l.startswith("ClusterName"): continue
    c = l.rstrip("\n").split("\t"); nm = c[0].strip()
    for s in SAMPLE:
        if nm == s or nm.startswith(s + " "):
            par[s] = dict(ra=float(c[1]), dec=float(c[2]), Rsun=num(c[3]), RGC=num(c[4]), rhl=float(c[11]),
                          rhm=float(c[12]), rt=float(c[13]), sig0=float(c[21]))
xpred = {}
for l in open(os.path.join(DRX, "survey_gc_forecast.out")):
    if "| can " not in l: continue
    nm = l[:15].strip(); t = l.split("| can ")[1]
    xpred[nm] = dict(can=math.log(min(float(v) for v in t.split(" L0")[0].split("/"))),
                     alt=math.log(min(float(v) for v in t.split("; alt ")[1].split(" L0")[0].split("/"))))
frozen = json.load(open(os.path.join(HERE, "gfc1_results.json")))["clusters"]

def load(s):
    p = par[s]; t = fits.getdata(os.path.join(CONES, "gfc1_" + s.replace(" ", "_") + ".fits"))
    ra0, de0 = math.radians(p["ra"]), math.radians(p["dec"]); ra, de = np.radians(t["ra"]), np.radians(t["dec"])
    cosc = np.sin(de0) * np.sin(de) + np.cos(de0) * np.cos(de) * np.cos(ra - ra0)
    xi = np.cos(de) * np.sin(ra - ra0) / cosc; eta = (np.cos(de0) * np.sin(de) - np.sin(de0) * np.cos(de) * np.cos(ra - ra0)) / cosc
    R = np.hypot(xi, eta) * p["Rsun"] * 1000.; k = 4.74047 * p["Rsun"]
    v = np.stack([t["pmra"], t["pmdec"]], 1) * k; e = np.stack([t["pmra_error"], t["pmdec_error"]], 1) * k * ERRINF
    ok = np.isfinite(v).all(1) & np.isfinite(e).all(1) & (np.abs(t["parallax"] - 1.0 / p["Rsun"]) < 3 * t["parallax_error"])
    out_hi = min(4 * p["rhl"], 0.3 * p["rt"])
    bi = (R >= 0.5 * p["rhl"]) & (R <= 1.5 * p["rhl"]); bo = (R >= 2 * p["rhl"]) & (R <= out_hi)
    sel = ok & (bi | bo)
    return R[sel], v[sel], e[sel], bo[sel].astype(int), k

def nll_terms(th, v, e, b):
    mc = th[0:2]; sb = np.exp(th[2:4])[b]; fb = 1 / (1 + np.exp(-th[4:6]))[b]; mf = th[6:8]; sf = np.exp(th[8:10])
    vc = sb[:, None] ** 2 + e ** 2; lc = -0.5 * np.sum(np.log(2 * np.pi * vc) + (v - mc) ** 2 / vc, 1)
    vf = sf ** 2 + e ** 2; lf = -0.5 * np.sum(np.log(2 * np.pi * vf) + (v - mf) ** 2 / vf, 1)
    a = np.log(fb) + lc; c = np.log1p(-fb) + lf; m = np.maximum(a, c)
    return a, c, m + np.log(np.exp(a - m) + np.exp(c - m))

def fit(v, e, b, th0):
    f = lambda th: -np.sum(nll_terms(th, v, e, b)[2])
    bnd = [(None, None)] * 2 + [(math.log(0.05), math.log(300.))] * 2 + [(-9, 9)] * 2 + [(None, None)] * 2 + [(math.log(0.05), math.log(1000.))] * 2
    r = minimize(f, th0, method="L-BFGS-B", bounds=bnd, options=dict(maxiter=500))
    return r.x

def start(s, v, e, b, k):
    vi = v[b == 0] / k; h, xe, ye = np.histogram2d(vi[:, 0], vi[:, 1], bins=[np.arange(vi[:, 0].min(), vi[:, 0].max() + 0.2, 0.2),
                                                                         np.arange(vi[:, 1].min(), vi[:, 1].max() + 0.2, 0.2)])
    i, j = np.unravel_index(np.argmax(h), h.shape); mc = np.array([xe[i] + 0.1, ye[j] + 0.1]) * k
    mf = np.median(v, 0); sf = 1.48 * np.median(np.abs(v - mf), 0)
    s0 = math.log(par[s]["sig0"])
    return np.r_[mc, s0, s0, 0.0, 0.0, mf, np.log(np.maximum(sf, 0.1))]

def QN(s, R, w, b, shift=0.0):
    p = par[s]; m = model(gam=4, Re=p["rhl"], am_stretch=p["rhm"] / (1.305 * p["rhl"]) + shift)
    grid = np.geomspace(0.45 * p["rhl"], 1.01 * R.max(), 80); pg = np.interp(R, grid, np.array([m(x) for x in grid])) ** 2
    return math.sqrt(np.sum((w * pg)[b == 1]) / np.sum(w[b == 1]) / (np.sum((w * pg)[b == 0]) / np.sum(w[b == 0])))

rows = {}
P("GFC1 A1 (POST HOC). Mixture membership: cluster + field, joint over both bins; drop if sigma_in outside [0.4, 1.5] sigma0")
for s in SAMPLE:
    R, v, e, b, k = load(s); Nb = np.bincount(b, minlength=2)
    if Nb.min() < NMIN: P(f"{s:10s} DROPPED: stars inner {Nb[0]}, outer {Nb[1]} (< {NMIN})"); continue
    th = fit(v, e, b, start(s, v, e, b, k)); si, so = np.exp(th[2:4]); fi, fo = 1 / (1 + np.exp(-th[4:6]))
    a_, c_, t_ = nll_terms(th, v, e, b); w = np.exp(a_ - t_)          # membership probability
    nci, nco = fi * Nb[0], fo * Nb[1]; ratio = si / par[s]["sig0"]
    tag = f"{s:10s} N {Nb[0]:5d}/{Nb[1]:5d} f {fi:.2f}/{fo:.2f} sig_in {si:6.2f} (x{ratio:.2f} sigma0) sig_out {so:6.2f}"
    if not (0.4 <= ratio <= 1.5): P(tag + "  DROPPED: MEMBERSHIP FAILED (sigma_in / sigma0)"); continue
    if min(nci, nco) < NMIN: P(tag + f"  DROPPED: expected members {nci:.0f}/{nco:.0f} (< {NMIN})"); continue
    rng = np.random.default_rng(SAMPLE.index(s) + 1); lq, ls = [], []
    for _ in range(BOOT):
        ii = rng.integers(0, len(R), len(R)); tb = fit(v[ii], e[ii], b[ii], th)
        lq.append(tb[3] - tb[2]); ls.append(tb[3])
    stat, so_err = float(np.std(lq, ddof=1)), float(np.std(ls, ddof=1))
    q0 = QN(s, R, w, b); mass = abs(math.log(QN(s, R, w, b, DM / 1.305) / QN(s, R, w, b, -DM / 1.305))) / 2
    Q = so / si; y = math.log(Q / q0)
    if so_err > STATMAX: P(tag + f"  DROPPED: outer-dispersion stat {so_err:.3f} > {STATMAX}"); continue
    rows[s] = dict(N=Nb.tolist(), f=[fi, fo], sig_in=si, sig_out=so, ratio=ratio, Qobs=Q, QN=q0, y=y, stat=stat, mass=mass,
                   err=math.sqrt(stat ** 2 + mass ** 2 + FLOOR ** 2), xcan=xpred[s]["can"], xalt=xpred[s]["alt"],
                   RGC=par[s]["RGC"], dQ_frozen=abs(Q / frozen[s]["Qobs"] - 1) if s in frozen else None,
                   _d=(R, v, e, b, th, w))
    P(tag + f"  Q {Q:.3f} Q_N {q0:.3f} y {y:+.3f} +- {rows[s]['err']:.3f}  x can {xpred[s]['can']*100:.1f}% alt {xpred[s]['alt']*100:.1f}%")

def wls(names, xk, yv=None):
    x = np.array([rows[n][xk] if isinstance(xk, str) else xk[n] for n in names])
    y = np.array([rows[n]["y"] for n in names]) if yv is None else np.asarray(yv); w = 1 / np.array([rows[n]["err"] for n in names]) ** 2
    X = np.stack([np.ones_like(x), x], 1); C = np.linalg.inv(X.T @ (w[:, None] * X)); a, b = C @ (X.T @ (w * y))
    return a, math.sqrt(C[0, 0]), b, math.sqrt(C[1, 1]), float(np.sum(w * (y - a - b * x) ** 2)), len(x) - 2
def word(b, sb):
    if b > 0 and b >= 2 * sb and abs(b - 1) < 2 * sb: return "REST FOLLOWED"
    if abs(b) < 2 * sb and (1 - b) >= 2 * sb: return "NEWTON FOLLOWED"
    if (b - 1) >= 2 * sb or b <= -2 * sb: return "NEITHER"
    return "UNDECIDED"

names = list(rows); P(); P(f"clusters in the fit: {len(names)}: {', '.join(names)}")
lo = sum(rows[n]["xcan"] < math.log(1.02) for n in names); hi = sum(rows[n]["xcan"] > math.log(1.04) for n in names)
ev = len(names) >= 12 and lo >= 4 and hi >= 4
P(f"evaluability: N {len(names)} (>= 12), < 2 %: {lo} (>= 4), > 4 %: {hi} (>= 4) -> {'EVALUABLE' if ev else 'NOT EVALUABLE'}")
out = dict(evaluable=ev, clusters={n: {k_: v_ for k_, v_ in rows[n].items() if k_ != "_d"} for n in names})
if len(names) >= 3:                                   # information even when not evaluable
    for ft in ("can", "alt"):
        a, sa, b, sb, chi2, dof = wls(names, "x" + ft); out[ft] = dict(a=a, sa=sa, b=b, sb=sb, chi2=chi2, dof=dof, word=word(b, sb))
        P(f"[{ft}] slope b {b:+.3f} +- {sb:.3f}, intercept a {a:+.4f} +- {sa:.4f}, chi2 {chi2:.1f}/{dof}  rule word: {word(b, sb)}"
          + ("" if ev else "  (NOT EVALUABLE: information only)"))
    yy = np.array([rows[n]["y"] for n in names]); ww = 1 / np.array([rows[n]["err"] for n in names]) ** 2
    P(f"weighted mean y {np.sum(ww*yy)/ww.sum():+.4f} +- {ww.sum()**-0.5:.4f} (Newton 0; form B REST mean x "
      f"{np.average([rows[n]['xcan'] for n in names], weights=ww)*100:.2f} % / {np.average([rows[n]['xalt'] for n in names], weights=ww)*100:.2f} %)")
if ev:
    rngm = np.random.default_rng(20261204)
    for ft in ("can", "alt"):
        cnt = 0; xs = {n: rows[n]["x" + ft] for n in names}
        for _ in range(10):
            perm = rngm.permutation(names); a, sa, b, sb, *_ = wls(names, {n: xs[p] for n, p in zip(names, perm)}); cnt += word(b, sb) == "REST FOLLOWED"
        out["M1_" + ft] = cnt; P(f"M1 [{ft}] shuffled x: REST FOLLOWED {cnt}/10 (<= 2) -> {'PASS' if cnt <= 2 else 'FAIL'}")
    m2 = max(rows[n]["dQ_frozen"] or 0 for n in names); out["M2"] = m2
    P(f"M2 frozen single-Gaussian membership vs mixture: largest Q change {m2*100:.1f} % (> 1 %) -> {'PASS' if m2 > 0.01 else 'FAIL'}")
    for tw, planted in (("T1", True), ("T2", False)):
        for ft in ("can", "alt"):
            cnt = 0
            for seed in range(10):
                rng = np.random.default_rng(7000 + seed); yv = []
                for n in names:
                    R, v, e, b, th, w = rows[n]["_d"]; p = par[n]
                    m = model(gam=4, Re=p["rhl"], am_stretch=p["rhm"] / (1.305 * p["rhl"]))
                    grid = np.geomspace(0.45 * p["rhl"], 1.01 * R.max(), 60); sp = np.interp(R, grid, np.array([m(x) for x in grid]))
                    isc = rng.random(len(R)) < w                                    # cluster label from the posterior
                    sp *= rows[n]["sig_in"] / math.sqrt(np.mean(sp[isc & (b == 0)] ** 2))
                    if planted: sp = np.where(b == 1, sp * math.exp(rows[n]["x" + ft]), sp)
                    vc = th[0:2] + rng.standard_normal(e.shape) * np.sqrt(sp[:, None] ** 2 + e ** 2)
                    vf = th[6:8] + rng.standard_normal(e.shape) * np.sqrt(np.exp(th[8:10]) ** 2 + e ** 2)
                    vm = np.where(isc[:, None], vc, vf); tm = fit(vm, e, b, th)
                    yv.append(tm[3] - tm[2] - math.log(rows[n]["QN"]))
                a, sa, b_, sb, *_ = wls(names, "x" + ft, yv); wd = word(b_, sb)
                cnt += (wd == "REST FOLLOWED") if planted else (wd != "REST FOLLOWED")
            need = 6 if planted else 9; out[f"{tw}_{ft}"] = cnt
            P(f"{tw} [{ft}] {'planted REST' if planted else 'planted Newton'} (with field stars): {cnt}/10 (>= {need}) -> {'PASS' if cnt >= need else 'FAIL'}")
    k1 = re.findall(r"1e-06 (?:can|alt): combined ([\d.]+) sigma", open(os.path.join(HERE, "forecast", "gfc1_forecast.out")).read())
    k1ok = k1 == ["2.25", "2.68"]; P(f"K1 {'PASS' if k1ok else 'FAIL'}")
    for ft in ("can", "alt"):
        ok = k1ok and out[f"T1_{ft}"] >= 6 and out[f"T2_{ft}"] >= 9 and out["M1_" + ft] <= 2 and out["M2"] > 0.01
        out[ft]["final"] = out[ft]["word"] if ok else "NO WORD"
        P(f"A1 WORD (post hoc) [{ft}]: {out[ft]['final']}" + ("" if ok else f" (rule alone: {out[ft]['word']})"))
else: P("A1 WORD (post hoc): NOT EVALUABLE (both footings)")
json.dump(out, open(os.path.join(HERE, "gfc1_a1.json"), "w"), indent=1, default=float)
P("kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 and P9 stay ADOPTED; adopts nothing.")
P("No line here says the data confirm, support or rule out a theory.")
