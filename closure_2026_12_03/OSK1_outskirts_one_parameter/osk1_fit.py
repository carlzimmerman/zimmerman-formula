#!/usr/bin/env python3
"""OSK1 step 1 (FROZEN_CRITERIA.md, 518643e0df): fit the outskirts multiplier m on KiDS galaxy lensing only (G11a).
Harness: ISO1's regrade (iso1_g11a.py's definitions exec'd read-only up to its run section; build() on the isolated W10
lenses and iso1_nb_iso.npz; rule 6's layout; FBR1 A2's counted-once fix; variant c). The one change: M3_formB returns
C_m = C(R_3) + m [C - C(R_3)] beyond R_3 (TA: settled nodes only; TB: also reference nodes, R_3 = 0.0728 r_ta).
m and the transfer ride in the sup label ("R6c|A<m>|X"), so KRR1's cache keys separate every m.
  nice -n 17 python3 -I -B osk1_fit.py canonical | alt   -> osk1_fit_<footing>.json / .out (osk1_fit_merge.py joins them)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.stats import chi2 as CH2
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
T0 = time.time(); OUT = []
def P(s=""):
    OUT.append(s); print(s, flush=True)
SEL = sys.argv[1] if len(sys.argv) > 1 else None; STEM = f"osk1_fit_{SEL}" if SEL else "osk1_fit"
RES = dict(lane="OSK1", step="1 fit on G11a", criteria="518643e0df", footing=SEL, checks={}, scan={}, fit={}, words={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)

# ---------------- ISO1's definitions, read-only (the run section starts at OLD_NB)
src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}
_a = sys.argv; sys.argv = [ISO]
exec(compile(src[:cut], ISO, "exec"), G)
sys.argv = _a
E, node = G["E"], G["node"]
NS = G["build"](os.path.join(ISOD, "iso1_nb_iso.npz"), np.ones(181477, bool))
P(f"OSK1 step 1. ISO1 harness built (isolated W10 lenses, iso1_nb_iso.npz); KRR1 KA1-KA5 pass: {NS['KA_OK']}  [{time.time() - T0:.0f} s]")
if not NS["KA_OK"]:
    P("KRR1's known answers failed: NO VERDICT."); finish(1)
GROUPS = list(NS["GROUPS"]); FOOTS = [f for f in NS["FOOTS"] if SEL in (None, f)]
RHO3 = 0.0728
M3_r6 = NS["M3_formB"]
def parse(sup):
    s = str(sup).split("|")
    if len(s) == 3 and s[1][:1] in ("A", "B"):
        return s[1][0], float(s[1][1:])
    return None, 1.0
def M3_m(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    """C_m beyond R_3 (criteria section 1); everything else as rule 6's M3_rule6."""
    base = M3_r6(f, Mb, z, k, sup, mult, t1)
    tr, M = parse(sup)
    if tr is None or not str(sup).startswith("R6"):
        return base
    p = node(f, sup[2], math.log10(Mb)); rM = NS["rM_Mpc"](Mb, NS["A0"][f]); mode = int(round(p["mode"]))
    if mode == 1:
        x3 = p["xset"]
    elif mode == 0 and tr == "B":
        x3 = RHO3 * p["xta"]
    else:                                    # mode 2 (R_3 at r_ta: nothing beyond) or a reference node under TA
        return base
    C3 = float(E.M3(p, np.array(x3)))
    def fm(r):
        x = np.asarray(r, float) / rM; C = E.M3(p, x)
        return Mb * (1.0 + np.where(x <= x3, C, C3 + M * (C - C3)))
    fm.x3 = x3; fm.rM = rM
    return fm
NS["M3_formB"] = M3_m
def sup_of(tr, m): return f"R6c|{tr}{m:.10g}|X"
def central(f, tr, m):
    outs, _ = NS["corner_set"]("B", f, 3, sup_of(tr, m)); return outs
def chi2_of(f, tr, m):
    return NS["grade"](central(f, tr, m)["CENTRAL"])["chi2"]

# ---------------- KA2: C_m equals C inside R_3 at every m (a node in the KiDS range), and the patch is live beyond it
ka2 = True
for f in FOOTS:
    for lg in (10.4, 10.8, 11.2):
        Mb = 10 ** lg; b = M3_r6(f, Mb, 0.3, 3, "R6cX"); fm = M3_m(f, Mb, 0.3, 3, sup_of("A", 3.0))
        r_in = np.geomspace(1e-4, fm.x3 * fm.rM, 50); r_out = np.geomspace(fm.x3 * fm.rM * 1.5, 5.0, 20)
        ka2 &= bool(np.array_equal(fm(r_in), b(r_in))) and bool(np.all(fm(r_out) > b(r_out)))
RES["checks"]["KA2_inside_unchanged_outside_raised"] = ka2
P(f"KA2 C_m = C inside R_3 exactly, and C_m > C beyond it at m = 3 (nodes log M 10.4 / 10.8 / 11.2, both footings): {'PASS' if ka2 else 'FAIL'}")

# ---------------- KA1: m = 1 reproduces ISO1's CENTRAL chi^2
IJ = json.load(open(os.path.join(ISOD, "iso1_g11a.json"))); ka1 = True; RES["checks"]["KA1"] = {}
for f in FOOTS:
    t = time.time(); c = chi2_of(f, "A", 1.0); ref = IJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]; rel = abs(c / ref - 1)
    ok = rel <= 1e-9; ka1 &= ok; RES["checks"]["KA1"][f] = dict(chi2=c, iso1=ref, rel=rel, pass_=ok)
    P(f"KA1 [{f}] m = 1: CENTRAL chi2 {c:.10f} vs ISO1 {ref:.10f} (rel {rel:.1e}) -> {'PASS' if ok else 'FAIL'}  [{time.time() - t:.0f} s per m]")
if not (ka1 and ka2):
    P("A known answer failed: NO VERDICT."); RES["words"] = {f: "NO VERDICT" for f in FOOTS}; finish(1)

# ---------------- bite: m = 2 moves the 1.3-2.7 Mpc group by more than 0.03 dex
bite = {}
for f in FOOTS:
    g1 = NS["grade"](central(f, "A", 1.0)["CENTRAL"]); g2 = NS["grade"](central(f, "A", 2.0)["CENTRAL"])
    d = abs(g2[GROUPS[-1]]["logA"] - g1[GROUPS[-1]]["logA"]); bite[f] = dict(dlogA=d, pass_=bool(d > 0.03))
RES["checks"]["bite"] = bite
P(f"Bite: m = 2 moves the {GROUPS[-1]} group by " + ", ".join(f"{f} {bite[f]['dlogA']:.3f} dex" for f in FOOTS) + f" -> {'PASS' if all(b['pass_'] for b in bite.values()) else 'FAIL'}")
if not all(b["pass_"] for b in bite.values()):
    P("The patch does not reach the data: NO VERDICT."); finish(1)

# ---------------- scan and fit
GRID = np.geomspace(0.25, 8.0, 31)
def golden(fun, a, b, tol=1e-4):
    gr = (math.sqrt(5) - 1) / 2; c = b - gr * (b - a); d = a + gr * (b - a); fc, fd = fun(c), fun(d); n = 0
    while b - a > tol and n < 200:
        if fc < fd: b, d, fd = d, c, fc; c = b - gr * (b - a); fc = fun(c)
        else: a, c, fc = c, d, fd; d = a + gr * (b - a); fd = fun(d)
        n += 1
    return (a + b) / 2
for tr in ("A", "B"):
    for f in FOOTS:
        t = time.time(); vals = [chi2_of(f, tr, float(m)) for m in GRID]; i = int(np.argmin(vals))
        RES["scan"][f"{tr}|{f}"] = dict(m=GRID.tolist(), chi2=vals)
        P(f"[T{tr} {f}] scan: chi2 min {vals[i]:.2f} at grid m {GRID[i]:.3f} (grid {GRID[0]}-{GRID[-1]}, 31 points)  [{time.time() - t:.0f} s]")
        edge = i in (0, len(GRID) - 1)
        lo, hi = GRID[max(i - 1, 0)], GRID[min(i + 1, len(GRID) - 1)]
        mh = golden(lambda m: chi2_of(f, tr, m), lo, hi) if not edge else float(GRID[i])
        outs = central(f, tr, mh); g = NS["grade"](outs["CENTRAL"]); c2 = g["chi2"]; n = g["n"]; pv = float(CH2.sf(c2, n - 1))
        def dch(m): return chi2_of(f, tr, m) - c2 - 1.0
        try: m_lo = brentq(dch, GRID[0], mh, xtol=1e-4) if dch(GRID[0]) > 0 else None
        except ValueError: m_lo = None
        try: m_hi = brentq(dch, mh, GRID[-1], xtol=1e-4) if dch(GRID[-1]) > 0 else None
        except ValueError: m_hi = None
        groups_ok = all(g[gg]["pass_"] for gg in GROUPS)
        word = "FIT AT EDGE" if edge else ("FIT ADEQUATE" if (groups_ok and pv >= 0.01) else "FIT INADEQUATE")
        gu = NS["grade"](outs["UNCORRECTED"]); gf = NS["grade"](outs["FAVOURABLE"])
        second = abs(mh - GRID[i]) <= max(GRID[min(i + 1, len(GRID) - 1)] - GRID[i], GRID[i] - GRID[max(i - 1, 0)])
        RES["fit"][f"{tr}|{f}"] = dict(m_hat=mh, m_lo=m_lo, m_hi=m_hi, chi2=c2, n=n, p_nminus1=pv, groups={gg: g[gg] for gg in GROUPS},
                                       word=word, second_route_grid_agrees=bool(second), UNCORRECTED=dict(chi2=gu["chi2"], groups={gg: gu[gg]["logA"] for gg in GROUPS}),
                                       FAVOURABLE=dict(chi2=gf["chi2"], groups={gg: gf[gg]["logA"] for gg in GROUPS}, choice=outs["_fav_choice"]))
        RES["words"][f"T{tr}|{f}"] = word
        P(f"[T{tr} {f}] m-hat {mh:.4f} (1 sigma {m_lo if m_lo is None else round(m_lo, 4)} - {m_hi if m_hi is None else round(m_hi, 4)}); "
          f"CENTRAL chi2 {c2:.2f} / {n}, p (n-1 dof) {pv:.2g}; groups " + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS)
          + f" -> {word}; second route (grid within one step) {'PASS' if second else 'FAIL'}")
        P(f"    at m-hat: UNCORRECTED chi2 {gu['chi2']:.1f}; FAVOURABLE chi2 {gf['chi2']:.1f} ({outs['_fav_choice']})")
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
