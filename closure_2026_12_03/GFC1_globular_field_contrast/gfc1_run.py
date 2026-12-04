#!/usr/bin/env python3
"""GFC1 run (FROZEN_CRITERIA.md, origin b2ec9fa111). Reads the DR4 cones fetched by fetch/gfc1_fetch.py, Baumgardt's
structural columns, DRX1's committed forecast (x_i) and DRX1's Newton model() (imported unedited). Prints the slope word
per footing, variants V1-V4, twins T1/T2, mutants M1/M2. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts
nothing.   python3 -B gfc1_run.py <cone dir>"""
import os, sys, json, math
import numpy as np
from astropy.io import fits
from scipy.optimize import minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DRX = os.path.join(ROOT, "closure_2026_12_02", "DRX1_dr4_reframing_search")
CONES = sys.argv[1]
exec(open(os.path.join(DRX, "survey_newton_model_spread.py")).read().split("for Re,rt,lab")[0])   # model(), unedited
A0 = {"can": 9.36e-11, "alt": 1.13e-10}
SAMPLE = ["NGC 104", "NGC 3201", "NGC 4372", "BH 140", "NGC 4833", "NGC 5139", "NGC 6121", "NGC 6171", "NGC 6218",
          "NGC 6254", "NGC 6266", "NGC 6304", "NGC 6352", "HP 1", "Ter 1", "NGC 6397", "Ter 5", "Ter 9", "NGC 6540",
          "VVV-CL160", "NGC 6544", "NGC 6553", "IC 1276", "NGC 6626", "NGC 6656", "NGC 6752", "NGC 6809"]
NMIN, STATMAX, FLOOR, ERRINF, BOOT, DM = 40, 0.10, 0.02, 1.1, 400, 0.05
lines = []
def P(s=""): print(s, flush=True); lines.append(s)

# ---------- inputs ----------
def num(x): return float(x.split("+-")[0].strip())
par = {}
for l in open(os.path.join(ROOT, "real_research/data/globular_clusters/baumgardt_gc_parameters.tsv")):
    if l.startswith("#") or l.startswith("ClusterName"): continue
    c = l.rstrip("\n").split("\t"); nm = c[0].strip()
    for s in SAMPLE:
        if nm == s or nm.startswith(s + " "):
            par[s] = dict(ra=float(c[1]), dec=float(c[2]), Rsun=num(c[3]), RGC=num(c[4]), rhl=float(c[11]),
                          rhm=float(c[12]), rt=float(c[13]))
xpred = {}
for l in open(os.path.join(DRX, "survey_gc_forecast.out")):
    if "| can " not in l: continue
    nm = l[:15].strip(); t = l.split("| can ")[1]
    can = min(float(v) for v in t.split(" L0")[0].split("/")); alt = min(float(v) for v in t.split("; alt ")[1].split(" L0")[0].split("/"))
    xpred[nm] = dict(can=math.log(can), alt=math.log(alt))
assert set(xpred) == set(SAMPLE) == set(par)

# ---------- dispersion ----------
def ml_sigma(v, e, mu, cut2=None):
    """intrinsic sigma common to both components; v, e, mu shape (N, k). cut2 (N,): the membership cut |v - mu|^2 < cut2;
    if given, the likelihood is truncated (isotropic 2-D acceptance 1 - exp(-cut2 / (2 S^2)), S^2 = sigma^2 + mean e^2)
    so the cut does not bias sigma (departure D1, from the pre-data review)."""
    d2 = (v - mu) ** 2; e2 = e ** 2; em = e2.mean(1)
    def f(ls):
        s2 = np.exp(2 * ls); nll = 0.5 * np.sum(np.log(s2 + e2) + d2 / (s2 + e2))
        if cut2 is not None: nll += np.sum(np.log(-np.expm1(-cut2 / (2 * (s2 + em)))))
        return nll
    r = minimize_scalar(f, bounds=(math.log(0.01), math.log(100.)), method="bounded", options=dict(xatol=1e-6))
    return math.exp(r.x)

def load(s):
    p = par[s]; t = fits.getdata(os.path.join(CONES, "gfc1_" + s.replace(" ", "_") + ".fits"))
    ra0, de0 = math.radians(p["ra"]), math.radians(p["dec"]); ra, de = np.radians(t["ra"]), np.radians(t["dec"])
    cosc = np.sin(de0) * np.sin(de) + np.cos(de0) * np.cos(de) * np.cos(ra - ra0)
    xi = np.cos(de) * np.sin(ra - ra0) / cosc; eta = (np.cos(de0) * np.sin(de) - np.sin(de0) * np.cos(de) * np.cos(ra - ra0)) / cosc
    R = np.hypot(xi, eta) * p["Rsun"] * 1000.                       # pc
    k = 4.74047 * p["Rsun"]                                           # (mas/yr) -> km/s
    v = np.stack([t["pmra"], t["pmdec"]], 1) * k; e = np.stack([t["pmra_error"], t["pmdec_error"]], 1) * k * ERRINF
    plx0 = 1.0 / p["Rsun"]
    ok = np.isfinite(v).all(1) & np.isfinite(e).all(1) & (np.abs(t["parallax"] - plx0) < 3 * t["parallax_error"]) & (R >= 0.5 * p["rhl"])
    R, v, e = R[ok], v[ok], e[ok]; U = np.stack([xi[ok], eta[ok]], 1); U = U / np.linalg.norm(U, axis=1)[:, None]
    mu = np.median(v, 0); sig = ml_sigma(v, e, mu); keep = np.ones(len(R), bool); cut2 = None
    for _ in range(2):                                                # membership: 3 sigma_tot of the mean, iterated twice
        cut2 = 9 * (sig ** 2 + (e ** 2).mean(1)); keep = np.sum((v - mu) ** 2, 1) < cut2   # 2-D radius 3 sigma_tot
        mu = np.average(v[keep], 0, weights=1 / (sig ** 2 + e[keep] ** 2)); sig = ml_sigma(v[keep], e[keep], mu, cut2[keep])
    return R[keep], v[keep], e[keep], mu, U[keep], cut2[keep]

def bins(s, R):
    p = par[s]; out_hi = min(4 * p["rhl"], 0.3 * p["rt"])
    return (R >= 0.5 * p["rhl"]) & (R <= 1.5 * p["rhl"]), (R >= 2 * p["rhl"]) & (R <= out_hi)

def QN(s, Rin, Rout, stretch_shift=0.0):
    p = par[s]; m = model(gam=4, Re=p["rhl"], am_stretch=p["rhm"] / (1.305 * p["rhl"]) + stretch_shift)
    grid = np.geomspace(0.45 * p["rhl"], 1.01 * max(Rout.max(), Rin.max()), 80); pg = np.array([m(x) for x in grid])
    gr = lambda RR: np.interp(RR, grid, pg)        # every member radius; RMS, as the common-sigma ML estimates (D4)
    return math.sqrt(np.mean(gr(Rout) ** 2) / np.mean(gr(Rin) ** 2))

def measure(s, R, v, e, mu, cut2, noerr=False):
    bi, bo = bins(s, R); ee = np.zeros_like(e) if noerr else e
    si = ml_sigma(v[bi], ee[bi], mu, cut2[bi]); so = ml_sigma(v[bo], ee[bo], mu, cut2[bo])
    return so / si, si, so

# ---------- per cluster ----------
rows = {}
import re as _re
P("K1 (forecast reproduces DRX1a ceiling 2.25 / 2.68): " + " / ".join(_re.findall(r"1e-06 (?:can|alt): combined ([\d.]+) sigma", open(os.path.join(HERE, "forecast", "gfc1_forecast.out")).read())))
P("GFC1 run. Cuts frozen: G < 19.5, RUWE < 1.4 (server); parallax 3 sigma; R >= 0.5 rh_l; PM 3 sigma_tot x2; errors x1.1")
for s in SAMPLE:
    f = os.path.join(CONES, "gfc1_" + s.replace(" ", "_") + ".fits")
    if not os.path.exists(f): P(f"{s:10s} DROPPED: no cone on disk"); continue
    R, v, e, mu, U, c2 = load(s); bi, bo = bins(s, R); ni, no = int(bi.sum()), int(bo.sum())
    if ni < NMIN or no < NMIN: P(f"{s:10s} DROPPED: members inner {ni}, outer {no} (< {NMIN})"); continue
    Q, si, so = measure(s, R, v, e, mu, c2); rng = np.random.default_rng(SAMPLE.index(s) + 1)
    iI, iO = np.where(bi)[0], np.where(bo)[0]; yb = []; lso = []
    for _ in range(BOOT):
        a = rng.choice(iI, len(iI)); b = rng.choice(iO, len(iO))
        so_b = ml_sigma(v[b], e[b], mu, c2[b]); lso.append(math.log(so_b)); yb.append(math.log(so_b / ml_sigma(v[a], e[a], mu, c2[a])))
    stat = float(np.std(yb, ddof=1)); so_err = float(np.std(lso, ddof=1))   # stat on ln Q; drop rule on ln sigma_out (D2)
    q0 = QN(s, R[bi], R[bo]); qp = QN(s, R[bi], R[bo], DM / 1.305); qm = QN(s, R[bi], R[bo], -DM / 1.305)
    mass = abs(math.log(qp / qm)) / 2
    Q1 = Q / measure(s, R, v, e, mu, c2, noerr=True)[0]
    rows[s] = dict(ni=ni, no=no, sig_in=si, sig_out=so, Qobs=Q, QN=q0, y=math.log(Q / q0), stat=stat, mass=mass,
                   err=math.sqrt(stat ** 2 + mass ** 2 + FLOOR ** 2), xcan=xpred[s]["can"], xalt=xpred[s]["alt"],
                   RGC=par[s]["RGC"], m2shift=abs(1 - 1 / Q1), so_err=so_err, R=R, v=v, e=e, mu=mu, U=U, c2=c2)
    r = rows[s]
    if so_err > STATMAX: P(f"{s:10s} DROPPED: outer-dispersion stat {so_err:.3f} > {STATMAX}"); rows.pop(s); continue
    P(f"{s:10s} N {ni:5d}/{no:5d} sig_in {si:5.2f} sig_out {so:5.2f} km/s  Q_obs {Q:.3f} Q_N {q0:.3f}  y {r['y']:+.3f} +- {r['err']:.3f}"
      f" (stat {stat:.3f}, mass {mass:.3f})  x can {r['xcan']*100:.1f}% alt {r['xalt']*100:.1f}%  R_GC {r['RGC']:.1f}")

def fit(names, xkey, yv=None):
    x = np.array([rows[n][xkey] if isinstance(xkey, str) else xkey[n] for n in names])
    y = np.array([rows[n]["y"] for n in names]) if yv is None else np.asarray(yv); w = 1 / np.array([rows[n]["err"] for n in names]) ** 2
    X = np.stack([np.ones_like(x), x], 1); C = np.linalg.inv(X.T @ (w[:, None] * X)); a, b = C @ (X.T @ (w * y))
    chi2 = float(np.sum(w * (y - a - b * x) ** 2))
    return a, math.sqrt(C[0, 0]), b, math.sqrt(C[1, 1]), chi2, len(x) - 2

def word(b, sb):
    if b > 0 and b >= 2 * sb and abs(b - 1) < 2 * sb: return "REST FOLLOWED"
    if abs(b) < 2 * sb and (1 - b) >= 2 * sb: return "NEWTON FOLLOWED"
    if (b - 1) >= 2 * sb or b <= -2 * sb: return "NEITHER"
    return "UNDECIDED"

names = list(rows); P(); P(f"clusters in the fit: {len(names)}")
lo = sum(rows[n]["xcan"] < math.log(1.02) for n in names); hi = sum(rows[n]["xcan"] > math.log(1.04) for n in names)
evaluable = len(names) >= 12 and lo >= 4 and hi >= 4
P(f"evaluability: N {len(names)} (>= 12), predicted < 2 %: {lo} (>= 4), > 4 %: {hi} (>= 4) -> {'EVALUABLE' if evaluable else 'NOT EVALUABLE'}")
out = dict(evaluable=evaluable, clusters={n: {k: v for k, v in rows[n].items() if k not in ("R", "v", "e", "mu", "U", "c2")} for n in names})
if evaluable:
    for ft in ("can", "alt"):
        a, sa, b, sb, chi2, dof = fit(names, "x" + ft)
        w_ = word(b, sb); out[ft] = dict(a=a, sa=sa, b=b, sb=sb, chi2=chi2, dof=dof, word=w_)
        P(f"[{ft}] slope b {b:+.3f} +- {sb:.3f}, intercept a {a:+.4f} +- {sa:.4f}, chi2 {chi2:.1f}/{dof}"
          f" (sigma_b x sqrt(chi2/dof) = {sb*math.sqrt(max(chi2/dof,1)):.3f}, information)  RULE WORD: {w_}")

    # ---------- variants (information) ----------
    P(); P("Variants (information only)")
    rat = []
    for l in open(os.path.join(ROOT, "real_research/data/globular_clusters/baumgardt_gc_parameters.tsv")):
        if l.startswith("#") or l.startswith("ClusterName"): continue
        c = l.rstrip("\n").split("\t")
        try: rat.append(float(c[12]) / float(c[11]))
        except (ValueError, ZeroDivisionError, IndexError): pass
    med = float(np.median(rat))                      # whole catalogue (D5)
    for ft in ("can", "alt"):
        yv = []
        for n in names:
            r = rows[n]; bi, bo = bins(n, r["R"]); sh = (med - par[n]["rhm"] / par[n]["rhl"]) / 1.305
            yv.append(math.log(r["Qobs"] / QN(n, r["R"][bi], r["R"][bo], sh)))
        a, sa, b, sb, *_ = fit(names, "x" + ft, yv); P(f"V1 [{ft}] rh_m/rh_l = median {med:.3f} for all: b {b:+.3f} +- {sb:.3f} -> {word(b, sb)}")
    for lab in ("radial", "tangential"):
        for ft in ("can", "alt"):
            yv = []
            for n in names:
                r = rows[n]; bi, bo = bins(n, r["R"]); U = r["U"]; Tn = np.stack([-U[:, 1], U[:, 0]], 1); D = U if lab == "radial" else Tn
                vc = np.sum((r["v"] - r["mu"]) * D, 1)[:, None]; ec = np.sqrt(np.sum((r["e"] * D) ** 2, 1))[:, None]
                yv.append(math.log(ml_sigma(vc[bo], ec[bo], 0.0) / ml_sigma(vc[bi], ec[bi], 0.0) / r["QN"]))
            a, sa, b, sb, *_ = fit(names, "x" + ft, yv); P(f"V2 {lab} [{ft}]: b {b:+.3f} +- {sb:.3f} -> {word(b, sb)}")
    for ft in ("can", "alt"):
        near = [n for n in names if n in ("NGC 104", "NGC 3201", "NGC 4372", "NGC 4833", "NGC 5139", "NGC 6121", "NGC 6397", "NGC 6656", "NGC 6752")]
        y = np.array([rows[n]["y"] for n in near]); w = 1 / np.array([rows[n]["err"] for n in near]) ** 2
        x = np.array([rows[n]["x" + ft] for n in near]); m = (w * y).sum() / w.sum(); em = w.sum() ** -0.5
        P(f"V3 [{ft}] nine nearby ({len(near)}): mean y {m*100:+.2f} +- {em*100:.2f} %, form B mean x {np.average(x, weights=w)*100:.2f} %")
    for ft in ("can", "alt"):
        g = {n: math.log((230e3) ** 2 / (rows[n]["RGC"] * 3.0857e19) / A0[ft]) for n in names}
        a, sa, b, sb, *_ = fit(names, g); P(f"V4 [{ft}] y vs ln(g_ext/a0): slope {b:+.4f} +- {sb:.4f} ({b/sb:+.1f} sigma); form B REST expects negative")

    # ---------- mutants ----------
    P(); rngm = np.random.default_rng(20261204)
    for ft in ("can", "alt"):
        cnt = 0; xs = {n: rows[n]["x" + ft] for n in names}
        for k in range(10):
            perm = rngm.permutation(names); xp = {n: xs[p] for n, p in zip(names, perm)}
            a, sa, b, sb, *_ = fit(names, xp); cnt += word(b, sb) == "REST FOLLOWED"
        out["M1_" + ft] = cnt; P(f"M1 [{ft}] shuffled x: REST FOLLOWED in {cnt}/10 (must be <= 2) -> {'PASS' if cnt <= 2 else 'FAIL'}")
    m2 = max(rows[n]["m2shift"] for n in names); out["M2"] = m2
    P(f"M2 no per-star errors: largest change of Q {m2*100:.1f} % (must exceed 1 %) -> {'PASS' if m2 > 0.01 else 'FAIL'}")

    # ---------- twins ----------
    P()
    for tw, planted in (("T1", True), ("T2", False)):
        for ft in ("can", "alt"):
            cnt = 0
            for seed in range(10):
                rng = np.random.default_rng(5000 + seed); yv = []
                for n in names:
                    r = rows[n]; R, e = r["R"], r["e"]; bi, bo = bins(n, R)
                    m = model(gam=4, Re=par[n]["rhl"], am_stretch=par[n]["rhm"] / (1.305 * par[n]["rhl"]))
                    grid = np.geomspace(0.4 * par[n]["rhl"], max(R.max(), 0.5 * par[n]["rhl"]) * 1.01, 60); pg = np.array([m(x) for x in grid])
                    sp = np.interp(R, grid, pg); sp *= r["sig_in"] / math.sqrt(np.mean(sp[bi] ** 2))
                    if planted: sp = np.where(bo, sp * math.exp(r["x" + ft]), sp)
                    vm = r["mu"] + rng.standard_normal(e.shape) * np.sqrt(sp[:, None] ** 2 + e ** 2)
                    kk = np.sum((vm - r["mu"]) ** 2, 1) < r["c2"]          # the same membership cut as the data
                    Qm = measure(n, R[kk], vm[kk], e[kk], r["mu"], r["c2"][kk])[0]; yv.append(math.log(Qm / r["QN"]))
                a, sa, b, sb, *_ = fit(names, "x" + ft, yv); wd = word(b, sb)
                cnt += (wd == "REST FOLLOWED") if planted else (wd != "REST FOLLOWED")
            need = 6 if planted else 9; out[f"{tw}_{ft}"] = cnt
            P(f"{tw} [{ft}] {'planted REST' if planted else 'planted Newton'}: {cnt}/10 {'REST FOLLOWED' if planted else 'not REST FOLLOWED'} (needs >= {need}) -> {'PASS' if cnt >= need else 'FAIL'}")
if evaluable:                                        # the NO WORD gate (D3)
    k1 = _re.findall(r"1e-06 (?:can|alt): combined ([\d.]+) sigma", open(os.path.join(HERE, "forecast", "gfc1_forecast.out")).read())
    k1ok = k1 == ["2.25", "2.68"]; P(); P(f"K1 {'PASS' if k1ok else 'FAIL'}")
    for ft in ("can", "alt"):
        ok = k1ok and out[f"T1_{ft}"] >= 6 and out[f"T2_{ft}"] >= 9 and out["M1_" + ft] <= 2 and out["M2"] > 0.01
        out[ft]["final"] = out[ft]["word"] if ok else "NO WORD"
        P(f"WORD [{ft}]: {out[ft]['final']}" + ("" if ok else f" (rule alone: {out[ft]['word']}; a check failed)"))
else: P("WORD: NOT EVALUABLE (both footings)")
json.dump(out, open(os.path.join(HERE, "gfc1_results.json"), "w"), indent=1, default=float)
P("kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 and P9 stay ADOPTED; adopts nothing.")
P("No line here says the data confirm, support or rule out a theory.")
