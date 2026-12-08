#!/usr/bin/env python3
"""EFG1 (EFG1_CRITERIA.md, committed alone first): QUMOND's external field effect on G11a, through FBR1 AMENDMENT A2's
harness (KRR1 with rule 6's layout at P9, R6cX, variant c, CENTRAL corner). Reading 1 (graded): EFE on the law's own
halo inside x_set, rule 6's charge budget. Reading 2 (information): the core law alone (KRR1 form A). LCDM beside.
  nice -n 15 python3 -I -B efg1.py     -> efg1.json / efg1.out   (resumes from efg1_partial.json)
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. kappa = 1/2 and 5.41
FITTED. Adopts nothing; changes no gate word."""
import contextlib, importlib.util, io, json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE); import efg1_core as C
KRR = os.path.join(REPO, "closure_2026_11_24", "KRR1_kids_large_radius_reread", "krr1.py")
RGK = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule")
FBR = os.path.join(REPO, "closure_2026_12_03", "FBR1_form_b_rows_at_p9")
PART = os.path.join(HERE, "efg1_partial.json")
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
RES = dict(lane="EFG1", controls={}, info={}, runs={}, words={})
def save_partial(): json.dump(RES["runs"], open(PART, "w"), indent=0)
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1); RES["log"] = LOG
    json.dump(RES, open(os.path.join(HERE, "efg1.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    open(os.path.join(HERE, "efg1.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)

BRACKET = [0.005, 0.01, 0.02, 0.03, 0.05]

# ---------------- controls on the solver (before any harness number)
x = np.geomspace(1e-2, 1e6, 400)
k1a = float(np.max(np.abs(C.Meff(x, 0.0) / C.nu(1 / x ** 2) - 1)))
k1b = {f"{e:g}": C.slab_1d_test(e) for e in (1e-4, 4e-4, 2.5e-3, 0.1)}
pts = [(xx, C.eN_of_g(g)) for g in (0.005, 0.02, 0.05, 0.3) for xx in np.geomspace(0.5, 3e3, 5)]
k1c = max(abs(C.Meff(xx, e)[0] / C.Meff_quad(xx, e) - 1) for xx, e in pts)
k2n = float(np.max(np.abs(C.Meff(np.geomspace(1e-2, 1e6, 200), C.eN_of_g(1e3)) - 1)))
k2f = {}
for g in BRACKET:
    e = C.eN_of_g(g); ne = float(C.nu(e)); h = 1e-6 * e; L = float((math.log(C.nu(e + h)) - math.log(C.nu(e - h))) / (math.log(e + h) - math.log(e - h)))
    xf = 1e4 / g; k2f[f"{g:g}"] = abs(float(C.Meff(xf, e)[0]) / (ne * (1 + L / 3)) - 1)
ok_k1 = k1a <= 1e-10 and max(k1b.values()) <= 1e-6 and k1c <= 1e-8
ok_k2 = k2n <= 2e-3 and max(k2f.values()) <= 1e-3
RES["controls"].update(K1a=k1a, K1b=k1b, K1c=k1c, K2_newton=k2n, K2_farfield=k2f, K1_pass=ok_k1, K2_pass=ok_k2)
P(f"EFG1. K1a e=0 vs the law: {k1a:.1e}; K1b slab 1D QUMOND (max |diff|/max): " + ", ".join(f"e {k} {v:.1e}" for k, v in k1b.items())
  + f"; K1c GL vs adaptive at {len(pts)} points: {k1c:.1e} -> {'PASS' if ok_k1 else 'FAIL'}")
P(f"K2 Newtonian (g_ext 1e3 a0) max |M_eff/M_b - 1| {k2n:.1e}; far field nu_e(1+L_e/3) at x = 1e4/g: " + ", ".join(f"{k} {v:.1e}" for k, v in k2f.items())
  + f" -> {'PASS' if ok_k2 else 'FAIL'}")

# ---------------- FBR1 A2's harness (as fbr1_g11a_audit.py: KRR1 definitions, a1 line patched, rule 6's layout)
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
P(f"KRR1 harness loaded (A2's a1 line patched); KA1-KA5 pass: {NS['KA_OK']}  [{time.time() - T0:.0f} s]")
if not NS["KA_OK"]:
    P("KRR1's known answers failed: NOT EVALUABLE."); RES["words"] = {f: "NOT EVALUABLE" for f in FOOTS}; finish(1)

# ---------------- the EFE state and the patched models
ST = dict(tab=None, conserve=True)          # tab: PhantomTable or None (isolated)
def MphE(x):
    return C.Mph_iso(x) if ST["tab"] is None else ST["tab"].Mph(x)
def cold_rule6_E(p, x):
    """rule 6's cold enclosed mass (units M_b) with the law's own halo replaced by the EFE phantom."""
    x = np.asarray(x, float); X, xs, xta, mt, xset, t, mode = (p[k] for k in ("X", "xs", "xta", "mt", "xset", "t", "mode"))
    CR = lambda xx: X * E.m_nfw(np.minimum(xx, xta) / xs) / mt
    if mode == 0: return CR(x)
    law = np.minimum(MphE(x), X); CinE = float(min(MphE(xset), X))
    if mode == 1:
        CRs = float(CR(xset)); den = float(CR(xta)) - CRs
        tE = (X - CinE) / den if ST["conserve"] else t
        return np.where(x <= xset, law, CinE + tE * (CR(x) - CRs))
    return law + (X - CinE) * np.minimum(x, xta) / xta
M3_orig = NS["M3_formB"]
def M3_rule6(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if not str(sup).startswith("R6"):
        return M3_orig(f, Mb, z, k, sup, mult, t1)
    p = node(f, sup[2], math.log10(Mb)); rM = rM_Mpc(Mb, A0[f])
    return lambda r: Mb * (1.0 + cold_rule6_E(p, np.asarray(r, float) / rM))
NS["M3_formB"] = M3_rule6
def M3_formA_E(f, Mb):
    rM = rM_Mpc(Mb, A0[f]); return lambda r: Mb * (1 + MphE(np.asarray(r, float) / rM))
NS["M3_formA"] = M3_formA_E

GROUPS = NS["GROUPS"]
def central(model, f, k, sup):
    NS["_cache"].clear(); comp = NS["components"](model, f, k, "central", sup, 1.0)
    return NS["grade"](NS["assemble"](comp, a="a1", cF=0.013))
def summ(g):
    return dict(chi2=g["chi2"], n=g["n"], p=g["p"], row_pass=bool(g["pass_"]),
                groups={gg: dict(logA=g[gg]["logA"], nsig=g[gg]["nsig"], A=g[gg]["A"], sigma=g[gg]["sigma"], inside=bool(g[gg]["pass_"])) for gg in GROUPS})
def show(tag, s):
    P(f"  {tag}: " + " ".join(f"{gg} {s['groups'][gg]['logA']:+.3f}({s['groups'][gg]['nsig']:+.1f}s){'' if s['groups'][gg]['inside'] else '*'}" for gg in GROUPS)
      + f" | chi2 {s['chi2']:.1f}/{s['n']} p {s['p']:.2g}{' ROW PASSES' if s['row_pass'] else ''}")
if os.path.exists(PART):
    RES["runs"] = json.load(open(PART)); P(f"resuming: {len(RES['runs'])} runs from efg1_partial.json")
def do(key, model, f, k, sup, g, sign=+1, conserve=True):
    if key in RES["runs"]:
        show(key, RES["runs"][key]); return RES["runs"][key]
    ST["tab"] = None if g == 0 else C.PhantomTable(C.eN_of_g(g), sign=sign); ST["conserve"] = conserve
    s = summ(central(model, f, k, sup)); s.update(g_ext=g, sign=sign, conserve=conserve)
    RES["runs"][key] = s; save_partial(); show(key, s); return s

# ---------------- K0: g_ext = 0 reproduces FBR1 A2 (R6cX) and KRR1's form A
FA = json.load(open(os.path.join(FBR, "fbr1_g11a_audit.json"))); KJ = json.load(open(os.path.join(os.path.dirname(KRR), "krr1.json")))
ok0 = True; RES["controls"]["K0"] = {}
for f in FOOTS:
    s1 = do(f"R1|{f}|g0", "B", f, 3, "R6cX", 0.0); c1 = FA["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]
    s2 = do(f"R2|{f}|g0", "A", f, 2, "S1", 0.0); c2 = KJ["runs"][f"A|{f}"]["CENTRAL"]["grade"]["chi2"]
    r1, r2 = abs(s1["chi2"] / c1 - 1), abs(s2["chi2"] / c2 - 1); okf = r1 <= 1e-6 and r2 <= 1e-6; ok0 &= okf
    RES["controls"]["K0"][f] = dict(R1=s1["chi2"], A2=c1, rel1=r1, R2=s2["chi2"], KRR1_A=c2, rel2=r2, pass_=okf)
    P(f"K0 [{f}] g_ext 0: Reading 1 chi2 {s1['chi2']:.4f} vs A2 R6cX {c1:.4f} (rel {r1:.1e}); Reading 2 {s2['chi2']:.4f} vs KRR1 A {c2:.4f} (rel {r2:.1e}) -> {'PASS' if okf else 'FAIL'}")

# ---------------- K1d: the 2D axisymmetric check at one point
lg2 = 10.5; rM2 = rM_Mpc(10 ** lg2, A0["canonical"]); XR = 0.76 / rM2
c2d = C.check_2d(XR, C.eN_of_g(0.02)); ok_2d = c2d["a"]["rel"] <= 1e-3 and c2d["b"]["rel"] <= 0.02
RES["controls"]["K1d_2D"] = dict(c2d, log_Mb=lg2, R_Mpc=0.76, x_R=XR, pass_=ok_2d)
P(f"K1d 2D check (log M_b 10.5, canonical, g_ext 0.02, R 0.76 Mpc = {XR:.1f} r_M): (a) volume+flux {c2d['a']['volume_plus_flux']:.5f} vs Gauss 1D "
  f"{c2d['a']['gauss_1d']:.5f} M_b (rel {c2d['a']['rel']:.1e}); (b) Sigma orientation-averaged {c2d['b']['sigma_2d_orientation_avg']:.4e} vs 1D route "
  f"{c2d['b']['sigma_1d']:.4e} (rel {c2d['b']['rel']:.1e}); parallel {c2d['b']['sigma_parallel']:.3e}, perpendicular {c2d['b']['sigma_perpendicular']:.3e} -> {'PASS' if ok_2d else 'FAIL'}")
controls_ok = ok_k1 and ok_k2 and ok0 and ok_2d

# ---------------- information: reach of the EFE per B21 bin (CENTRAL inputs)
dall, dimf = 0.095, NS["FIMF"]["central"]; info = {}
for f in FOOTS:
    rows = []
    for ib, b in enumerate(NS["BINS"]):
        lg = b["lmG_med"] + dall + b["fe"] * dimf; p = node(f, "c", lg); rM = rM_Mpc(10 ** lg, A0[f])
        row = dict(bin=ib + 1, log_Mb=lg, rM_kpc=rM * 1e3, mode=p["mode"], xset=p["xset"], R_set_kpc=p["xset"] * rM * 1e3,
                   g_int_at_xset=(1 / p["xset"]) if p["xset"] > 0 else None, x_cap=math.sqrt(p["X"] * (p["X"] + 1)), r_ta_Mpc=p["xta"] * rM,
                   r_e_Mpc={f"{g:g}": rM / g for g in BRACKET},
                   phantom_kept_at_xset={f"{g:g}": float(C.PhantomTable(C.eN_of_g(g)).Mph(p["xset"]) / C.Mph_iso(p["xset"])) for g in BRACKET})
        rows.append(row)
        P(f"reach [{f}] bin {ib + 1}: log M_b {lg:.3f}, r_M {rM * 1e3:.1f} kpc, mode {int(p['mode'])}, R_set {row['R_set_kpc']:.0f} kpc (x_set {p['xset']:.2f}, "
          f"law field there {row['g_int_at_xset']:.3f} a0), r_ta {row['r_ta_Mpc']:.3f} Mpc; r_e (g_int = g_ext) " + ", ".join(f"{k}: {v:.2f}" for k, v in row["r_e_Mpc"].items())
          + " Mpc; phantom kept at x_set " + ", ".join(f"{v:.4f}" for v in row["phantom_kept_at_xset"].values()))
    info[f] = rows
RES["info"]["reach"] = info

# ---------------- graded runs
for f in FOOTS:
    P(f"[Reading 1 | {f}] rule 6 at P9, R6cX, CENTRAL; EFE on the law's own halo, charge kept")
    do(f"R1|{f}|g0", "B", f, 3, "R6cX", 0.0)
    for g in BRACKET: do(f"R1|{f}|g{g:g}", "B", f, 3, "R6cX", g)
    P(f"[Reading 1 | {f}] information: t kept at its isolated value (charge not kept)")
    for g in BRACKET: do(f"R1nc|{f}|g{g:g}", "B", f, 3, "R6cX", g, conserve=False)
    P(f"[Reading 1 | {f}] MUTATE: amplifying sign")
    for g in BRACKET: do(f"R1mut|{f}|g{g:g}", "B", f, 3, "R6cX", g, sign=-1)
    P(f"[Reading 2 | {f}] information: the core law alone (KRR1 form A), EFE on lens, neighbours, host")
    do(f"R2|{f}|g0", "A", f, 2, "S1", 0.0)
    for g in BRACKET: do(f"R2|{f}|g{g:g}", "A", f, 2, "S1", g)
    P(f"[Reading 2 | {f}] MUTATE: amplifying sign")
    for g in BRACKET: do(f"R2mut|{f}|g{g:g}", "A", f, 2, "S1", g, sign=-1)
    P(f"[LCDM | {f}] KRR1 model L, CENTRAL (no EFE)")
    ST["tab"] = None
    do(f"L|{f}", "L", f, 2, "S1", 0.0)
    P(f"  [{time.time() - T0:.0f} s]")

# ---------------- MUTATE bites (Reading 2: amplifying sign must raise the G3M model, i.e. lower logA = log data/model)
mut_ok = True; RES["controls"]["MUTATE"] = {}
for f in FOOTS:
    d2 = {f"{g:g}": RES["runs"][f"R2mut|{f}|g{g:g}"]["groups"]["G3M"]["logA"] - RES["runs"][f"R2|{f}|g0"]["groups"]["G3M"]["logA"] for g in BRACKET}
    d1 = {f"{g:g}": RES["runs"][f"R1mut|{f}|g{g:g}"]["groups"]["G3M"]["logA"] - RES["runs"][f"R1|{f}|g0"]["groups"]["G3M"]["logA"] for g in BRACKET}
    b = all(v < 0 for v in d2.values()); mut_ok &= b
    RES["controls"]["MUTATE"][f] = dict(R2_dlogA_G3M=d2, R1_dlogA_G3M=d1, bites=b)
    P(f"MUTATE [{f}] Reading 2 G3M dlogA (negative = model up): " + ", ".join(f"{k} {v:+.3f}" for k, v in d2.items())
      + f" -> {'BITES' if b else 'DOES NOT BITE'}; Reading 1 (reported): " + ", ".join(f"{k} {v:+.4f}" for k, v in d1.items()))
controls_ok &= mut_ok

# ---------------- words
def word(prefix, f):
    runs = [RES["runs"][f"{prefix}|{f}|g{g:g}"] for g in BRACKET]
    both = any(r["groups"]["G1M"]["inside"] and r["groups"]["G3M"]["inside"] for r in runs)
    outer = any(r["groups"]["G3M"]["inside"] for r in runs); inner = any(r["groups"]["G1M"]["inside"] for r in runs)
    if both: return "EFE TURNS G11a"
    if outer: return "EFE CUTS THE OUTER ONLY"
    if inner: return "EFE RAISES THE INNER ONLY"
    return "EFE DOES NOT HELP"
def direction(prefix, f):
    r0 = RES["runs"][f"{prefix}|{f}|g0"]["groups"]; out = {}
    for gg in ("G1M", "G3M"):
        best = min((RES["runs"][f"{prefix}|{f}|g{g:g}"]["groups"][gg]["nsig"] for g in BRACKET), key=abs)
        out[gg] = dict(nsig_g0=r0[gg]["nsig"], nsig_closest=best, towards=bool(abs(best) < abs(r0[gg]["nsig"])))
    return out
for f in FOOTS:
    w1 = word("R1", f) if controls_ok else "NOT EVALUABLE"; w2 = word("R2", f) if controls_ok else "NOT EVALUABLE"
    RES["words"][f] = dict(reading1_GRADED=w1, reading2_information=w2, direction_R1=direction("R1", f), direction_R2=direction("R2", f))
    dr = RES["words"][f]["direction_R1"]
    P(f"WORD [{f}] Reading 1 (graded): {w1}   (G1M {dr['G1M']['nsig_g0']:+.1f}s -> closest {dr['G1M']['nsig_closest']:+.1f}s; "
      f"G3M {dr['G3M']['nsig_g0']:+.1f}s -> closest {dr['G3M']['nsig_closest']:+.1f}s)")
    dr = RES["words"][f]["direction_R2"]
    P(f"      [{f}] Reading 2 (information): {w2}   (G1M {dr['G1M']['nsig_g0']:+.1f}s -> closest {dr['G1M']['nsig_closest']:+.1f}s; "
      f"G3M {dr['G3M']['nsig_g0']:+.1f}s -> closest {dr['G3M']['nsig_closest']:+.1f}s)")
P(f"controls all pass: {controls_ok}. done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
