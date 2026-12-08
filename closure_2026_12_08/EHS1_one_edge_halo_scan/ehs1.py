#!/usr/bin/env python3
"""EHS1 (EHS1_CRITERIA.md + EHS1_ADDENDUM_A1.md, each committed alone first): one common halo edge r_e = f x r_ta for the
lens, every neighbour and the host, the law's halo unscaled inside, on EFG1's G11a harness (KRR1, A2's a1 patch, variant
c, CENTRAL). Variants N (nothing beyond) and D (remaining supply as rule 6's reference dust to r_ta). g_ext 0 primary;
g_ext 0.01 and 0.014 a0 beside it (EFE on lens, neighbours, host as EFG1's Reading 2).
  nice -n 15 python3 -I -B ehs1.py     -> ehs1.json / ehs1.out   (resumes from ehs1_partial.json)
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. kappa = 1/2 and 5.41
FITTED. Information only; adopts nothing; changes no gate word."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import contextlib, importlib.util, io, json, math, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
EFG = os.path.join(REPO, "closure_2026_12_08", "EFG1_external_field_on_g11a"); sys.path.insert(0, EFG); import efg1_core as C
KRR = os.path.join(REPO, "closure_2026_11_24", "KRR1_kids_large_radius_reread", "krr1.py")
RGK = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule")
TAS = os.path.join(REPO, "closure_2026_12_08", "TAS1_turnaround_shell")
PART = os.path.join(HERE, "ehs1_partial.json")
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
RES = dict(lane="EHS1", controls={}, charges={}, runs={}, words={}, stage2={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1); RES["log"] = LOG
    json.dump(RES, open(os.path.join(HERE, "ehs1.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    open(os.path.join(HERE, "ehs1.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)

FGRID = [0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 0.9, 1.1, 1.3, 1.5]
GRADE_G = [0.0, 0.01, 0.014]; CHARGE_G = [0.0, 0.01, 0.014, 0.02]; VARS_ = ["N", "D"]
TAB = {g: (None if g == 0 else C.PhantomTable(C.eN_of_g(g))) for g in CHARGE_G}
def MphG(x, g):
    return C.Mph_iso(x) if TAB[g] is None else TAB[g].Mph(x)

# ---------------- EFG1's harness, as efg1.py builds it (KRR1 definitions, A2's a1 line patched, rule 6's layout)
spec = importlib.util.spec_from_file_location("rgk1_layout_eval", os.path.join(RGK, "rgk1_layout_eval.py"))
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
Lz = np.load(os.path.join(RGK, "rgk1_layout.npz")); FOOTL = list(Lz["foots"]); VARS = list(Lz["variants"]); LMG = Lz["LMG"]; ZG = Lz["ZG"]
ZI = int(np.argmin(np.abs(ZG - 0.3)))
def node(f, v, lg):
    i = int(np.argmin(np.abs(LMG - lg))); fi, vi = FOOTL.index(f), VARS.index(v)
    return {k: float(Lz[k][fi, vi, i, ZI]) for k in E.KEYS}
src = open(KRR).read(); cut = src.index('for f in FOOTS:\n    for k in (2, 3): run("B", f, k)')
A1_OLD = 'a1 = nb_esd(NCNT[BINS.index(b)], nb_M3list(model, f, k, b["z"], dnb, sup, mult))'
A1_NEW = 'a1 = nb_esd_ex(NCNT[BINS.index(b)], model, f, k, b, dall, dimf, dnb, sup, mult)'
assert src.count(A1_OLD) == 1, "a1 line"
src_p = src[:cut].replace(A1_OLD, A1_NEW)
NS = {"__file__": KRR, "__name__": "krr1_lib"}; _a = sys.argv; sys.argv = [KRR]
def nb_esd_ex(n, model, f, k, b, dall, dimf, dnb, sup, mult):
    full = NS["nb_M3list"](model, f, k, b["z"], dnb, sup, mult)
    if not (model == "B" and str(sup).startswith("R6") and str(sup).endswith("X")):
        return NS["nb_esd"](n, full)
    rta = r_ta(f, b["lmG_med"] + dall + b["fe"] * dimf, sup[2])
    inside = (NS["SC"] < rta).astype(float)[:, None]
    pts_ = [(lambda r, m=m * 10 ** dnb: m * np.ones_like(np.asarray(r, float))) for m in NS["MJ"]]
    return NS["nb_esd"](n * (1 - inside), full) + NS["nb_esd"](n * inside, pts_)
NS["nb_esd_ex"] = nb_esd_ex
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src_p, KRR, "exec"), NS)
sys.argv = _a
G, MS, A0, FOOTS, rM_Mpc = NS["G"], NS["MS"], NS["A0"], NS["FOOTS"], NS["rM_Mpc"]
def r_ta(f, lg, v="c"):
    p = node(f, v, lg); return p["xta"] * rM_Mpc(10 ** lg, A0[f])
P(f"EHS1. KRR1 harness loaded (A2's a1 line patched); KA1-KA5 pass: {NS['KA_OK']}  [{time.time() - T0:.0f} s]")
if not NS["KA_OK"]:
    P("KRR1's known answers failed: NOT EVALUABLE."); finish(1)

# rule 6 (isolated, as EFG1's Reading 1 at g_ext 0) for K0
def cold_rule6(p, x):
    x = np.asarray(x, float); X, xs, xta, mt, xset, t, mode = (p[k] for k in ("X", "xs", "xta", "mt", "xset", "t", "mode"))
    CR = lambda xx: X * E.m_nfw(np.minimum(xx, xta) / xs) / mt
    if mode == 0: return CR(x)
    law = np.minimum(C.Mph_iso(x), X); Cin = float(min(C.Mph_iso(xset), X))
    if mode == 1:
        CRs = float(CR(xset)); den = float(CR(xta)) - CRs; tE = (X - Cin) / den
        return np.where(x <= xset, law, Cin + tE * (CR(x) - CRs))
    return law + (X - Cin) * np.minimum(x, xta) / xta
M3_orig = NS["M3_formB"]
def M3_rule6(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if not str(sup).startswith("R6"): return M3_orig(f, Mb, z, k, sup, mult, t1)
    p = node(f, sup[2], math.log10(Mb)); rM = rM_Mpc(Mb, A0[f])
    return lambda r: Mb * (1.0 + cold_rule6(p, np.asarray(r, float) / rM))
NS["M3_formB"] = M3_rule6

# ---------------- the edge layout (form A carrier)
ST = dict(fe=None, var="N", g=0.0, suppress=False)
def cold_edge(f, lg, x):
    """cold enclosed mass / M_b: the law's halo (field g) inside x_e = fe x_ta; beyond, N nothing / D remaining supply as
    rule 6's reference dust, all placed by x_ta."""
    x = np.asarray(x, float); g = ST["g"]
    if ST["fe"] is None or ST["suppress"]: return MphG(x, g)
    p = node(f, "c", lg); xta, xs, X = p["xta"], p["xs"], p["X"]; xe = ST["fe"] * xta; Me = float(MphG(xe, g))
    inner = MphG(np.minimum(x, xe), g)
    if ST["var"] == "N" or xe >= xta: return inner
    rem = max(X - Me, 0.0); Cf = lambda xx: E.m_nfw(np.minimum(xx, xta) / xs)
    Ce, Ct = float(Cf(xe)), float(Cf(xta))
    return inner + np.where(x > xe, rem * (Cf(x) - Ce) / (Ct - Ce), 0.0)
def M3_formA_edge(f, Mb):
    rM = rM_Mpc(Mb, A0[f]); lg = math.log10(Mb); snap = dict(ST)
    def M3(r):
        s0 = dict(ST); ST.update(snap)
        try: return Mb * (1 + cold_edge(f, lg, np.asarray(r, float) / rM))
        finally: ST.update(s0)
    return M3
NS["M3_formA"] = M3_formA_edge
_nb0, _host0 = NS["nb_M3list"], NS["host_M3"]
def _wrap(fn):
    def w(*a, **k):
        if not ST.get("lens_only"): return fn(*a, **k)
        ST["suppress"] = True
        try: return fn(*a, **k)
        finally: ST["suppress"] = False
    return w
NS["nb_M3list"] = _wrap(_nb0); NS["host_M3"] = _wrap(_host0)

GROUPS = NS["GROUPS"]
def central(model, f, k, sup):
    NS["_cache"].clear(); comp = NS["components"](model, f, k, "central", sup, 1.0)
    return NS["grade"](NS["assemble"](comp, a="a1", cF=0.013))
def summ(g):
    return dict(chi2=g["chi2"], n=g["n"], p=g["p"],
                groups={gg: dict(logA=g[gg]["logA"], nsig=g[gg]["nsig"], A=g[gg]["A"], sigma=g[gg]["sigma"], inside=bool(g[gg]["pass_"])) for gg in GROUPS})
def la(v): return "n/a" if v is None else f"{v:+.3f}"
def show(tag, s):
    P(f"  {tag}: " + " ".join(f"{gg} {la(s['groups'][gg]['logA'])}({s['groups'][gg]['nsig']:+.1f}s){'' if s['groups'][gg]['inside'] else '*'}" for gg in GROUPS)
      + f" | chi2 {s['chi2']:.1f}/{s['n']} p {s['p']:.2g}")
if os.path.exists(PART):
    RES["runs"] = json.load(open(PART)); P(f"resuming: {len(RES['runs'])} runs from ehs1_partial.json")
def do(key, model, f, k, sup, fe=None, var="N", g=0.0, lens_only=False):
    if key in RES["runs"]:
        show(key, RES["runs"][key]); return RES["runs"][key]
    ST.update(fe=fe, var=var, g=g, suppress=False, lens_only=lens_only)
    s = summ(central(model, f, k, sup)); s.update(fe=fe, var=var, g_ext=g, lens_only=lens_only)
    ST.update(fe=None, lens_only=False)
    RES["runs"][key] = s; json.dump(RES["runs"], open(PART, "w"), indent=0); show(key, s); return s

# ---------------- K0 / K0b
EJ = json.load(open(os.path.join(EFG, "efg1.json"))); ok0 = True
for f in FOOTS:
    s1 = do(f"K0r6|{f}", "B", f, 3, "R6cX"); s2 = do(f"K0A|{f}", "A", f, 2, "S1"); s3 = do(f"K0b|{f}", "A", f, 2, "S1", fe=1e6)
    c1, c2 = EJ["runs"][f"R1|{f}|g0"]["chi2"], EJ["runs"][f"R2|{f}|g0"]["chi2"]
    r1, r2, r3 = abs(s1["chi2"] / c1 - 1), abs(s2["chi2"] / c2 - 1), abs(s3["chi2"] / c2 - 1)
    # field rows of EFG1's Reading 2 reproduced by the uncut carrier (part of K0: the field path is EFG1's)
    rf = {}
    for g in (0.01,):
        sg = do(f"K0Ag|{f}|{g:g}", "A", f, 2, "S1", g=g); rf[f"{g:g}"] = abs(sg["chi2"] / EJ["runs"][f"R2|{f}|g{g:g}"]["chi2"] - 1)
    okf = max(r1, r2, r3, *rf.values()) <= 1e-6; ok0 &= okf
    RES["controls"][f"K0|{f}"] = dict(rule6=s1["chi2"], efg1_R1=c1, rel_r6=r1, formA=s2["chi2"], efg1_R2=c2, rel_A=r2, rel_K0b=r3, rel_field=rf, pass_=okf)
    P(f"K0 [{f}] rule 6 chi2 {s1['chi2']:.4f} vs EFG1 {c1:.4f} (rel {r1:.1e}); form A {s2['chi2']:.4f} vs {c2:.4f} (rel {r2:.1e}); "
      f"K0b f=1e6 rel {r3:.1e}; form A at g 0.01 rel {rf['0.01']:.1e} -> {'PASS' if okf else 'FAIL'}")

# ---------------- charges inside r_e per lens bin (CENTRAL masses)
dall, dimf = 0.095, NS["FIMF"]["central"]
for f in FOOTS:
    rows = []
    for ib, b in enumerate(NS["BINS"]):
        lg = b["lmG_med"] + dall + b["fe"] * dimf; p = node(f, "c", lg); rM = rM_Mpc(10 ** lg, A0[f])
        rows.append(dict(bin=ib + 1, log_Mb=lg, r_ta_Mpc=p["xta"] * rM, X=p["X"],
                         q={f"{fe:g}": {f"{g:g}": float(MphG(fe * p["xta"], g)) for g in CHARGE_G} for fe in FGRID}))
    RES["charges"][f] = rows
    P(f"charges [{f}] supply X {rows[0]['X']:.2f} M_b; r_ta " + ", ".join(f"{r['r_ta_Mpc']:.3f}" for r in rows) + " Mpc")
    for fe in FGRID:
        P(f"   f {fe:<4g} r_e " + ", ".join(f"{fe * r['r_ta_Mpc']:.2f}" for r in rows) + " Mpc; M_ph(<r_e) by bin, g 0 / 0.01 / 0.014 / 0.02: "
          + "; ".join("/".join(f"{r['q'][f'{fe:g}'][f'{g:g}']:.1f}" for g in CHARGE_G) for r in rows))

# ---------------- the scan
for f in FOOTS:
    for g in GRADE_G:
        for var in VARS_:
            P(f"[{f} | g_ext {g:g} | variant {var}]")
            for fe in FGRID: do(f"S|{f}|{g:g}|{var}|{fe:g}", "A", f, 2, "S1", fe=fe, var=var, g=g)
    P(f"  [{time.time() - T0:.0f} s]")

# ---------------- words
def wordof(f, g, var):
    rows = {fe: RES["runs"][f"S|{f}|{g:g}|{var}|{fe:g}"] for fe in FGRID}
    five = [fe for fe in FGRID if all(rows[fe]["groups"][gg]["inside"] for gg in GROUPS)]
    four = [fe for fe in FGRID if all(rows[fe]["groups"][gg]["inside"] for gg in ("G100", "G200", "G300", "G1M"))]
    if five: w, pool = "ONE EDGE FITS ALL FIVE GROUPS", five
    elif four: w, pool = "FITS INSIDE 1.1 MPC ONLY", four
    else: w, pool = "NO EDGE FITS", FGRID
    best = min(pool, key=lambda fe: rows[fe]["chi2"])
    sup = {}
    for gq in CHARGE_G:
        qs = [r["q"][f"{best:g}"][f"{gq:g}"] for r in RES["charges"][f]]; X = RES["charges"][f][0]["X"]
        sup[f"{gq:g}"] = "WITHIN SUPPLY" if all(q <= X for q in qs) else "EXCEEDS SUPPLY"
    return w, best, sup, five, four

# ---------------- MUTATE: lens alone cut at the best f (g 0, N); neighbours and host unbounded
mut_ok = True; best0 = {}
for f in FOOTS:
    w, best, sup, _, _ = wordof(f, 0.0, "N"); best0[f] = best
    sm = do(f"MUT|{f}|{best:g}", "A", f, 2, "S1", fe=best, var="N", g=0.0, lens_only=True)
    lm, l0 = sm["groups"]["G3M"]["logA"], RES["runs"][f"S|{f}|0|N|{best:g}"]["groups"]["G3M"]["logA"]
    d = (lm - l0) if (lm is not None and l0 is not None) else None
    b = (d <= -0.30) if d is not None else (lm is None and l0 is not None); mut_ok &= b      # D1
    RES["controls"][f"MUTATE|{f}"] = dict(best_f=best, dlogA_G3M=d, bites=b)
    P(f"MUTATE [{f}] lens-only cut at f {best:g}: G3M dlogA {la(d)} (mutant A {sm['groups']['G3M']['A']:.4f}) -> {'BITES' if b else 'DOES NOT BITE'}")
controls_ok = ok0 and mut_ok
RES["controls"]["all_pass"] = controls_ok

for f in FOOTS:
    for g in GRADE_G:
        for var in VARS_:
            w, best, sup, five, four = wordof(f, g, var)
            if not controls_ok: w = "NOT EVALUABLE"
            sp = sup[f"{g:g}"]
            RES["words"][f"{f}|{g:g}|{var}"] = dict(word=w, best_f=best, supply_at_field=sp, supply_all=sup, f_five=five, f_four=four,
                                                   primary=(g == 0))
            r = RES["runs"][f"S|{f}|{g:g}|{var}|{best:g}"]
            P(f"WORD [{f} | g_ext {g:g}{' PRIMARY' if g == 0 else ''} | {var}]: {w}, {sp}  (best f {best:g}; f with five inside {five}; four inner {four}; "
              f"at best: G1M {la(r['groups']['G1M']['logA'])} ({r['groups']['G1M']['nsig']:+.1f}s), G3M {la(r['groups']['G3M']['logA'])} "
              f"({r['groups']['G3M']['nsig']:+.1f}s), chi2 {r['chi2']:.1f}/48; supply at 0 / 0.01 / 0.014 / 0.02: " + " / ".join(sup.values()) + ")")

# ---------------- information stage 2: best f (g 0, N) to G13a's outer band, TAS1's analytic route
sys.path.insert(0, TAS); import tas1_shell as TSH
EDG = np.logspace(np.log10(0.15), np.log10(3.0), 9); RC = np.sqrt(EDG[1:] * EDG[:-1])
MPC = 3.0857e22; MSUN = 1.98892e30
def dsig_law(Mb, a0, re_mpc, rmax=50.0):
    rM = math.sqrt(6.674e-11 * Mb * MSUN / a0) / MPC
    r = np.geomspace(1e-4, rmax, 6001); x = r / rM; M = Mb * C.Mph_iso(np.minimum(x, re_mpc / rM)); dM = np.diff(M)
    out = Mb / (math.pi * RC ** 2)                                            # baryons (point mass)
    for i in np.where(dM > 0)[0]:
        r1, r2 = r[i], r[i + 1]; rho = dM[i] / ((4 / 3) * math.pi * (r2 ** 3 - r1 ** 3))
        a2, s2 = TSH._sph(RC, r2, rho); a1, s1 = TSH._sph(RC, r1, rho); out = out + (a2 - a1) / (math.pi * RC ** 2) - (s2 - s1)
    return out
RTA, MTA = 7.85, 9.6e14; MB = MTA / 6.41
for f in FOOTS:
    fb = best0[f]; cutd = dsig_law(MB, A0[f], fb * RTA); unc = dsig_law(MB, A0[f], 1e9)
    ratio = cutd / unc; outer = RC >= 1.42 * 0.999
    RES["stage2"][f] = dict(best_f=fb, r_e_Mpc=fb * RTA, RC_Mpc=RC.tolist(), ratio=ratio.tolist(), outer_mean_ratio=float(ratio[outer].mean()))
    P(f"STAGE 2 (information) [{f}] M3 median cluster r_ta {RTA} Mpc, M_b {MB:.2e}: law halo cut at f {fb:g} (r_e {fb * RTA:.2f} Mpc) / uncut (to 50 Mpc), "
      f"DeltaSigma ratio at R " + ", ".join(f"{a:.2f}: {b:.3f}" for a, b in zip(RC, ratio)) + f"; outer band (>= 1.42 Mpc) mean {ratio[outer].mean():.3f}")
P(f"controls all pass: {controls_ok}. done [{time.time() - T0:.0f} s]. Information only; adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
