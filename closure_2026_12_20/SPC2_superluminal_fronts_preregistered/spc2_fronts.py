#!/usr/bin/env python3
"""SPC2: pre-registered fronts of SPC1's superluminal branch (charter FROZEN_CRITERIA.md, addendum CHARTER_ADDENDUM_A1.md).

F1 = principal symbol (spc2_symbol.py, exact), F2 = large-k limit of SPC1's modes_ladder (kL* = 1e12 .. 1e24) with the
convergence rule. P0 control, P1 hyperbolicity, P2 agreement on SPC1's 168 candidate points; P3 window, P4, P5 reports.
SPC1's spc1_branch.py is executed without main() (CHER1 and C5 inside it, unedited). Information only; frozen v3s
kappa = 1/2 FITTED; footings never pooled.

  OMP_NUM_THREADS=1 nice -n 10 python3 -B spc2_fronts.py [--mutate M1|M2|M3]
"""
import os, sys, io, json, time, contextlib
import multiprocessing as mpr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SPC1 = os.path.join(ROOT, "closure_2026_12_19", "SPC1_superluminal_branch_cherenkov", "spc1_branch.py")
MUT2 = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
TAG2 = f"_MUTATE_{MUT2}" if MUT2 else ""
OUT2 = os.path.join(HERE, f"spc2_fronts{TAG2}.out")
JSON2 = os.path.join(HERE, f"spc2_results{TAG2}.json")
T0 = time.time()

_argv = sys.argv
sys.argv = [SPC1]
G = {"__name__": "spc1lib", "__file__": SPC1}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(open(SPC1).read(), SPC1, "exec"), G)
sys.argv = _argv
mp = G["mp"]
bg, a0L, modes_ladder, S_of, vp, EN = G["bg"], G["a0L"], G["modes_ladder"], G["S_of"], G["vp"], G["EN"]
U_FULL, U_RED, ys_of, TH_FULL, TH_RED, ETAS_SCAN = (G[n] for n in ("U_FULL", "U_RED", "ys_of", "TH_FULL", "TH_RED",
                                                                    "ETAS_SCAN"))
C5 = G["gc"]["g"]
sp, Mloc, omega = C5["sp"], C5["Mloc"], C5["w"]
modes = G["modes"]
sys.path.insert(0, HERE)
from spc2_symbol import make_F1
F1 = make_F1(sp, mp, Mloc, omega)

FOOTS = ["canonical", "alt"]
ETA_C = mp.mpf("0.99")
KF2 = [mp.mpf(10) ** e for e in (12, 15, 18, 21, 24)]
NPROC = 8
lines, checks, res = [], [], {"mutate": MUT2}
def log(s):
    print(s, flush=True); lines.append(s)
def check(cid, ok, val, thr):
    checks.append({"id": cid, "pass": bool(ok), "value": str(val), "threshold": thr})
    log(f"{cid} {'PASS' if ok else 'FAIL'}  {val}  [{thr}]")
def ns(x, n=6): return mp.nstr(x, n)
log(f"SPC2  mutate={MUT2}  candidate eta/gamma_L = 0.99, beta = 1e-3; F2 kL* = 1e12..1e24")

def params(foot, y, etaf, th):
    with mp.workdps(120):
        return bg(a0L(foot), y=y, beta_v=mp.mpf("1e-3"), etaf=etaf, gFf=1, mu=0, theta=th)
def closed_form(par):
    et, gl, gf = mp.mpf(par["eta"]), mp.mpf(par["gamma_L"]), mp.mpf(par["gamma_F"])
    return sorted([gl * (1 + 4 * et * mp.mpf(par["P0"]) ** 2) / et, gf / et, gf / et, mp.mpf(1), mp.mpf(1)])

def F2(par):
    """sorted X = w^2/k^2 at each kL* of KF2; converged flag; front = last row. None row if the ladder fails."""
    rows = []
    for kk in KF2:
        mo, sm, k_, d0 = modes_ladder(par, kk)
        if mo is None: return {"rows": rows, "converged": False, "why": f"ladder failed at kL*={ns(kk, 3)}: {d0}"}
        with mp.workdps(120):
            X = sorted(mp.re(x) for x in sm["w2_over_k2"])            # as spc1_front_info.py
        rows.append(X)
    if any(len(r_) != 5 for r_ in rows):
        return {"rows": rows, "converged": False, "why": f"mode counts {[len(r_) for r_ in rows]}"}
    ch = [[abs(rows[i + 1][j] - rows[i][j]) / abs(rows[i + 1][j]) for j in range(5)] for i in range(len(rows) - 1)]
    fl = mp.mpf("1e-30")                                                         # A2: round-off floor counts as zero
    z = [[(mp.mpf(0) if c_ <= fl else c_) for c_ in r_] for r_ in ch]
    conv = all(ch[-1][j] <= mp.mpf("1e-12") and z[-1][j] <= z[-2][j] <= z[-3][j] for j in range(5))
    return {"rows": rows, "changes": ch, "converged": conv, "front": rows[-1]}

def F2_recipe(par):
    """M2: SPC1's original recipe from kL* = 1e5, 1e6"""
    out = []
    for kk in (mp.mpf("1e5"), mp.mpf("1e6")):
        mo, sm, k_, d0 = modes_ladder(par, kk)
        if mo is None: return None
        with mp.workdps(120):
            out.append((k_, sorted(mp.re(x) for x in sm["w2_over_k2"])))
    (k1, y1), (k2, y2) = out
    if len(y1) != 5 or len(y2) != 5: return None
    with mp.workdps(120):
        return [(y2[j] * k2 ** 2 - y1[j] * k1 ** 2) / (k2 ** 2 - k1 ** 2) for j in range(5)]

def point(task):
    foot, y, etaf, th, which = task
    par = params(foot, y, etaf, th)
    out = {"foot": foot, "y": ns(y, 6), "etaf": ns(etaf, 13), "theta": ns(th, 6)}
    try:
        f1 = F1(par, eta_scale=(mp.mpf(1) / 2 if MUT2 == "M3" else 1))
        with mp.workdps(300):
            X1 = f1["X"]
            p1 = f1["well_formed"] and len(X1) == 5 and all(abs(mp.im(x)) <= mp.mpf("1e-40") * abs(x) and mp.re(x) > 0
                                                            for x in X1)
        out.update({"F1_well_formed": f1["well_formed"], "F1_deg": (f1["deg_k"], f1["deg_c"], f1["even"]),
                    "F1_X": [ns(mp.re(x), 25) for x in X1], "F1_maxImRel": ns(max([abs(mp.im(x)) / abs(x) for x in X1]
                                                                                  or [0]), 3), "P1": p1})
        if which == "P1only":
            return out
        if MUT2 == "M2":
            fr = F2_recipe(par)
            f2 = {"converged": fr is not None, "front": fr, "why": "recipe failed" if fr is None else ""}
        else:
            f2 = F2(par)
        out["F2_converged"] = f2["converged"]
        if not f2["converged"]:
            out["F2_why"] = f2.get("why", "convergence rule not met")
            out["F2_changes"] = [[ns(c_, 3) for c_ in r_] for r_ in f2.get("changes", [])]
            out["P2"] = None
            return out
        with mp.workdps(120):
            fr = f2["front"]
            out["F2_X"] = [ns(x, 25) for x in fr]
            if MUT2 != "M2": out["F2_last_change"] = ns(max(f2["changes"][-1]), 3)
            rel = max(abs(mp.re(X1[j]) - fr[j]) / abs(fr[j]) for j in range(5)) if p1 else None
            out["F1_F2_rel"] = ns(rel, 3) if rel is not None else None
            out["P2"] = (rel is not None and rel <= mp.mpf("1e-10"))
            cf = closed_form(par)
            out["F1_vs_closed_rel"] = ns(max(abs(mp.re(X1[j]) - cf[j]) / cf[j] for j in range(5)), 3) if p1 else None
            out["F2_vs_closed_rel"] = ns(max(abs(fr[j] - cf[j]) / cf[j] for j in range(5)), 3)
    except Exception as e:                                                      # noqa
        out["error"] = f"{type(e).__name__}: {str(e)[:200]}"
        out["P1"] = out.get("P1", False) if "F1_X" in out else None
        out["P2"] = None
    return out

def pool_map(tasks):
    with mpr.get_context("fork").Pool(NPROC) as pool:
        return pool.map(point, tasks, chunksize=1)

CAND = [(foot, y, ETA_C, th) for foot in FOOTS for y in ys_of(U_FULL) for th in TH_FULL]

# ------------------------------------------------------------------ mutation runs
if MUT2 == "M1":
    pts = pool_map([(f, y, -ETA_C, th, "P1only") for f, y, e, th in CAND])
    nf = sum(1 for p in pts if not p.get("P1"))
    bite = nf > 0
    check("P1", not bite, f"eta -> -eta: {nf} of {len(pts)} points fail P1", "registered bite: must FAIL")
    res.update({"points": pts, "checks": checks, "bite": bite})
    json.dump(res, open(JSON2, "w"), indent=1, default=str)
    log(f"done in {time.time() - T0:.0f} s; exit {1 if bite else 0}"); open(OUT2, "w").write("\n".join(lines) + "\n")
    sys.exit(1 if bite else 0)

# ------------------------------------------------------------------ P0 control
p0 = point(("canonical", mp.mpf(0), ETA_C, mp.mpf(0), "full"))
P0_ok = (p0.get("P1") and p0.get("F2_converged") and mp.mpf(p0["F1_vs_closed_rel"]) <= mp.mpf("1e-12")
         and mp.mpf(p0["F2_vs_closed_rel"]) <= mp.mpf("1e-12")) if MUT2 is None else True
if MUT2 is None:
    check("P0", P0_ok, f"y = 0, canonical, theta = 0: F1 vs closed form {p0.get('F1_vs_closed_rel')}, F2 vs closed "
          f"form {p0.get('F2_vs_closed_rel')}; F1 roots {p0.get('F1_X')}", "both <= 1e-12, all five modes")
res["P0"] = p0

# ------------------------------------------------------------------ candidate grid
log(f"candidate grid: {len(CAND)} points  [{time.time() - T0:.0f} s]")
pts = pool_map([t + ("full",) for t in CAND])
res["candidate_points"] = pts
n1f = [p for p in pts if not p.get("P1")]
unres = [p for p in pts if p.get("P1") and not p.get("F2_converged")]
n2f = [p for p in pts if p.get("P2") is False]
errs = [p for p in pts if "error" in p]
worst = max((mp.mpf(p["F1_F2_rel"]) for p in pts if p.get("F1_F2_rel")), default=None)
if MUT2 in ("M2", "M3"):
    bite = len(n2f) > 0
    check("P2", not bite, f"{MUT2}: {len(n2f)} of {len(pts)} points fail P2; worst F1/F2 relative "
          f"{ns(worst, 3) if worst is not None else '-'}; {len(errs)} errors", "registered bite: must FAIL")
    res.update({"checks": checks, "bite": bite})
    json.dump(res, open(JSON2, "w"), indent=1, default=str)
    log(f"done in {time.time() - T0:.0f} s; exit {1 if bite else 0}"); open(OUT2, "w").write("\n".join(lines) + "\n")
    sys.exit(1 if bite else 0)
P1_ok = not n1f
P2_ok = not n2f and not unres and not errs
check("P1", P1_ok, f"{len(pts) - len(n1f)} of {len(pts)} points: five real, finite, positive c^2 (well-formed principal "
      f"symbol); failing {[(p['foot'], p['y'], p['theta']) for p in n1f][:6]}", "all 168 points")
check("P2", P2_ok, f"F2 converged at {len(pts) - len(unres) - len(n1f)} points, UNRESOLVED {len(unres)}, errors "
      f"{len(errs)}; worst F1/F2 relative {ns(worst, 3) if worst is not None else '-'}; failing "
      f"{[(p['foot'], p['y'], p['theta'], p.get('F1_F2_rel')) for p in n2f][:6]}", "all agree to 1e-10")
# P5
p5 = {}
for p in pts:
    if p.get("F1_vs_closed_rel"):
        p5[p["y"]] = max(p5.get(p["y"], mp.mpf(0)), mp.mpf(p["F1_vs_closed_rel"]))
res["P5"] = {k_: ns(v_, 3) for k_, v_ in p5.items()}
log(f"P5 (report) max F1 vs CONE1 closed form per y: {res['P5']}")
lastch = max((mp.mpf(p["F2_last_change"]) for p in pts if p.get("F2_last_change")), default=None)
log(f"  largest F2 last-step change: {ns(lastch, 3) if lastch is not None else '-'}")

# ------------------------------------------------------------------ P3 window
log(f"P3 window  [{time.time() - T0:.0f} s]")
YW = [mp.mpf(0), mp.mpf(999), mp.mpf("1e8")]
wt = [(f, y, e, th, "full") for e in ETAS_SCAN for f in FOOTS for y in YW for th in TH_RED]
wpts = pool_map(wt)
res["P3_points"] = wpts
p3 = {}
for p in wpts:
    d_ = p3.setdefault(p["etaf"], {"P1": 0, "P2": 0, "n": 0, "unres": 0, "worst": mp.mpf(0)})
    d_["n"] += 1; d_["P1"] += bool(p.get("P1")); d_["P2"] += bool(p.get("P2"))
    d_["unres"] += bool(p.get("P1") and not p.get("F2_converged"))
    if p.get("F1_F2_rel"): d_["worst"] = max(d_["worst"], mp.mpf(p["F1_F2_rel"]))
res["P3"] = {e_: {k_: (ns(v_, 3) if k_ == "worst" else v_) for k_, v_ in d_.items()} for e_, d_ in p3.items()}
for e_, d_ in res["P3"].items():
    log(f"  P3 eta/gamma_L={e_}: P1 {d_['P1']}/{d_['n']}, P2 {d_['P2']}/{d_['n']}, UNRESOLVED {d_['unres']}, "
        f"worst F1/F2 {d_['worst']}")

# ------------------------------------------------------------------ P4 (information)
log(f"P4  [{time.time() - T0:.0f} s]")
def o3_task(task):
    foot, y, etaf, th = task
    par = params(foot, y, etaf, th)
    out = {"foot": foot, "y": ns(y, 4), "etaf": ns(etaf, 13), "theta": ns(th, 4)}
    tdev, vdev = mp.mpf(0), []
    for kk in (mp.mpf("1e5"), mp.mpf("1e6")):
        mo, sm, k_, d0 = modes_ladder(par, kk)
        if mo is None: out["error"] = str(d0); return out
        with mp.workdps(120):
            for x in sm["w2_over_k2"]:
                dv = abs(mp.sqrt(mp.re(x)) - 1)
                if dv < mp.mpf("1e-15"): tdev = max(tdev, dv)
                else: vdev.append(dv)
    out["tensor_dev_max"] = ns(tdev, 3)
    out["nontensor_dev_min"] = ns(min(vdev), 6) if vdev else None
    out["nontensor_inside_PFT1_window"] = bool(vdev and min(vdev) < mp.mpf("1e-3"))
    return out
def s08_task(dps):
    par = params("alt", mp.mpf(1), mp.mpf("0.8"), mp.mpf(0))
    kk = mp.mpf("2.4e-9")
    mp.mp.dps = dps
    mo = None
    for k_try in (kk, kk * (1 + mp.mpf("1e-6"))):          # fix after the first graded run: CHER1 A3's nudge, then report
        try:
            mo = modes(par, k_try); kk = k_try; break
        except Exception:                                   # second fix: any solver failure (mpmath NoConvergence)
            continue
    if mo is None:
        return dps, [("NoConvergence", "NoConvergence")]
    vals = []
    for r in mo["roots"]:
        v = mp.re(r["w"]) / kk
        if v < vp(EN["1e20 eV"]):
            try:
                vals.append((v, S_of(mo["Ms"], r["w"], kk, "alt")))
            except Exception as ex:                          # second fix: a strength failure is reported, not fatal
                vals.append((v, f"failed {type(ex).__name__}"))
    vals.sort(key=lambda a: a[0])
    return dps, [(ns(v, 12), (ns(s, 12) if not isinstance(s, str) else s)) for v, s in vals]
o3t = [(f, y, e, th) for e in ETAS_SCAN[:3] for f in FOOTS for y in YW for th in TH_RED]
with mpr.get_context("fork").Pool(NPROC) as pool:
    o3 = pool.map(o3_task, o3t, chunksize=1)
    s08 = pool.map(s08_task, [1600, 3200], chunksize=1)
res["P4_O3"] = o3
tmax = max((mp.mpf(o["tensor_dev_max"]) for o in o3 if "tensor_dev_max" in o), default=None)
inside = sum(1 for o in o3 if o.get("nontensor_inside_PFT1_window"))
log(f"  P4 O3 (eta/gamma_L >= 0.999, SPC1's tensor identification): max |c_T - 1| = {ns(tmax, 3) if tmax is not None else '-'}; "
    f"points where a non-tensor mode lies inside PFT1's 1e-3 window: {inside} of {len(o3)}")
res["P4_eta08"] = s08
try:
    a_, b_ = dict(s08)[1600], dict(s08)[3200]
    agree = len(a_) == len(b_) and all(abs(mp.mpf(x[1]) - mp.mpf(y_[1])) <= mp.mpf("1e-6") * max(abs(mp.mpf(y_[1])), mp.mpf("1e-300"))
                                       for x, y_ in zip(a_, b_))
except Exception as e:                                                          # noqa
    agree = False
res["P4_eta08_resolved"] = agree
log(f"  P4 eta/gamma_L = 0.8 strength (alt, y = 1, theta = 0, kL* = 2.4e-9): dps 1600 {dict(s08)[1600]}; dps 3200 "
    f"{dict(s08)[3200]}; resolved (1e-6): {agree}")

# ------------------------------------------------------------------ word
if not P0_ok or errs or unres:
    word = "NOT EVALUABLE (" + ("P0 failed" if not P0_ok else f"{len(unres)} UNRESOLVED, {len(errs)} errors") + ")"
elif P1_ok and P2_ok:
    word = "SPC2-FRONTS-CONFIRMED"
else:
    word = "SPC2-FRONTS-FAIL"
log(f"WORD: {word}")
res.update({"word": word, "checks": checks, "runtime_s": time.time() - T0})
json.dump(res, open(JSON2, "w"), indent=1, default=str)
log(f"done in {time.time() - T0:.0f} s; exit 0")
open(OUT2, "w").write("\n".join(lines) + "\n")
