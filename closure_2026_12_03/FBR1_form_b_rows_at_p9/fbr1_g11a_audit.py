#!/usr/bin/env python3
"""FBR1 AMENDMENT A2 (committed alone first): audit of G11a's mass budget under rule 6 (mean density; neighbours
counted twice inside the lens's turnaround sphere; the cosmic share there), and a regrade ONLY if the double count is
material, with the rule's own fix (neighbours at s < r_ta(lens) carry their baryons only). Harness: KRR1 as in
fbr1_g11a.py; the one patched line is a1 in KRR1's components().
  nice -n 17 python3 -I -B fbr1_g11a_audit.py   -> fbr1_g11a_audit.json / .out
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. kappa = 1/2 and 5.41
FITTED. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import contextlib, importlib.util, io, json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
KRR = os.path.join(REPO, "closure_2026_11_24", "KRR1_kids_large_radius_reread", "krr1.py")
RGK = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule")
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
RES = dict(lane="FBR1", section="A2 audit of G11a", checks={}, regrade={}, words={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1); RES["log"] = LOG
    json.dump(RES, open(os.path.join(HERE, "fbr1_g11a_audit.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    open(os.path.join(HERE, "fbr1_g11a_audit.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)

spec = importlib.util.spec_from_file_location("rgk1_layout_eval", os.path.join(RGK, "rgk1_layout_eval.py"))
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
L = np.load(os.path.join(RGK, "rgk1_layout.npz")); FOOTL = list(L["foots"]); VARS = list(L["variants"]); LMG = L["LMG"]; ZG = L["ZG"]
ZI = int(np.argmin(np.abs(ZG - 0.3)))
def node(f, v, lg):
    i = int(np.argmin(np.abs(LMG - lg))); fi, vi = FOOTL.index(f), VARS.index(v)
    return {k: float(L[k][fi, vi, i, ZI]) for k in E.KEYS}

# ---------------- KRR1's harness (definitions only, as fbr1_g11a.py after D1) with ONE patched line in components()
src = open(KRR).read(); cut = src.index('for f in FOOTS:\n    for k in (2, 3): run("B", f, k)')
A1_OLD = 'a1 = nb_esd(NCNT[BINS.index(b)], nb_M3list(model, f, k, b["z"], dnb, sup, mult))'
A1_NEW = 'a1 = nb_esd_ex(NCNT[BINS.index(b)], model, f, k, b, dall, dimf, dnb, sup, mult)'
assert src.count(A1_OLD) == 1, "a1 line"
src_p = src[:cut].replace(A1_OLD, A1_NEW)
NS = {"__file__": KRR, "__name__": "krr1_lib"}; _a = sys.argv; sys.argv = [KRR]
EXF = {"v": 1.0}
def nb_esd_ex(n, model, f, k, b, dall, dimf, dnb, sup, mult):
    full = NS["nb_M3list"](model, f, k, b["z"], dnb, sup, mult)
    if not (model == "B" and str(sup).startswith("R6") and str(sup).endswith("X")):
        return NS["nb_esd"](n, full)
    rta = r_ta(f, b["lmG_med"] + dall + b["fe"] * dimf, sup[2]) * EXF["v"]
    inside = (NS["SC"] < rta).astype(float)[:, None]
    pts = [(lambda r, m=m * 10 ** dnb: m * np.ones_like(np.asarray(r, float))) for m in NS["MJ"]]
    return NS["nb_esd"](n * (1 - inside), full) + NS["nb_esd"](n * inside, pts)
NS["nb_esd_ex"] = nb_esd_ex
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src_p, KRR, "exec"), NS)
sys.argv = _a
G, MS, A0, FOOTS, rM_Mpc = NS["G"], NS["MS"], NS["A0"], NS["FOOTS"], NS["rM_Mpc"]
def r_ta(f, lg, v="c"):
    p = node(f, v, lg); return p["xta"] * rM_Mpc(10 ** lg, A0[f])            # Mpc
M3_orig = NS["M3_formB"]
def M3_rule6(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if not str(sup).startswith("R6"):
        return M3_orig(f, Mb, z, k, sup, mult, t1)
    p = node(f, sup[2], math.log10(Mb)); rM = rM_Mpc(Mb, A0[f])
    return lambda r: Mb * (1.0 + E.M3(p, np.asarray(r, float) / rM))
NS["M3_formB"] = M3_rule6
P(f"FBR1 A2 audit. KRR1 harness loaded (a1 line patched, asserted once); its KA1-KA5 pass: {NS['KA_OK']}  [{time.time() - T0:.0f} s]")
if not NS["KA_OK"]:
    P("KRR1's known answers failed: NO VERDICT."); RES["words"] = {f: "NO VERDICT" for f in FOOTS}; finish(1)

# ---------------- reproduction: zero exclusion reproduces fbr1_g11a.json's CENTRAL chi^2 (R6c)
FJ = json.load(open(os.path.join(HERE, "fbr1_g11a.json")))
EXF["v"] = 0.0; ok0 = True; RES["checks"]["reproduction"] = {}
for f in FOOTS:
    outs, _ = NS["corner_set"]("B", f, 3, "R6cX"); c2 = NS["grade"](outs["CENTRAL"])["chi2"]; c2r = FJ["runs"][f"R6c|{f}"]["CENTRAL"]["chi2"]
    rel = abs(c2 / c2r - 1); okf = rel <= 1e-9; ok0 &= okf; RES["checks"]["reproduction"][f] = dict(chi2=c2, fbr1_g11a=c2r, rel=rel, pass_=bool(okf))
    P(f"Reproduction [{f}] zero exclusion: CENTRAL chi2 {c2:.4f} vs fbr1_g11a {c2r:.4f} (rel {rel:.1e}) -> {'PASS' if okf else 'FAIL'}")
NS["_cache"].clear(); EXF["v"] = 1.0
if not ok0:
    P("Reproduction failed: NO VERDICT."); RES["words"] = {f: "NO VERDICT" for f in FOOTS}; finish(1)

# ---------------- check 1: mean density
RN = NS["RN"]; e_sheet = NS["esd_from_M2"](math.pi * RN ** 2 * 1e14, RN)          # uniform 1e14 Msun/Mpc^2
sheet = float(np.max(np.abs(e_sheet[(RN > 0.05) & (RN < 3.0)])) / 1e2)               # relative to the sheet (1e14/1e12 Msun/pc^2)
c1 = sheet <= 2e-3                                                                  # D3: the harness's own derivative error is (2 dlnR)^2/6 = 1.1e-3
RES["checks"]["mean_density"] = dict(excess_counts="SLS1 ex230 = real - background (KRR1 FROZEN_CRITERIA line 29)", uniform_sheet_rel=sheet, word="CLEAN" if c1 else "NOT CLEAN")
P(f"Check 1 mean density: a1 uses excess counts (real - background); uniform sheet ESD / Sigma {sheet:.1e} -> {'CLEAN' if c1 else 'NOT CLEAN'}")

# ---------------- checks 2 and 3: neighbours inside the lens's turnaround sphere (CENTRAL inputs)
SC, MJ, NCNT, BINS, FIMF = NS["SC"], NS["MJ"], NS["NCNT"], NS["BINS"], NS["FIMF"]
dall, dimf = 0.095, FIMF["central"]; dnb = dall + 0.5 * dimf
RES["checks"]["inside_rta"] = {}
for f in FOOTS:
    rows = []
    for ib, b in enumerate(BINS):
        lg = b["lmG_med"] + dall + b["fe"] * dimf; Mb = 10 ** lg; pL = node(f, "c", lg)
        rta = r_ta(f, lg); rex = NS["rowv"](f, 0.3, 3, "x_ta", lg) * rM_Mpc(Mb, A0[f])
        ins = SC < rta; n = NCNT[ib]
        Mb_in = float((n[ins] * MJ[None, :] * 10 ** dnb).sum())
        Xn = np.array([node(f, "c", math.log10(m * 10 ** dnb))["X"] for m in MJ])
        cold_in = float((n[ins] * (MJ * 10 ** dnb * Xn)[None, :]).sum())
        # second route: direct summation from SLS1's raw arrays (outside the harness)
        NB = NS["NB"]; ex = NB["ex230"].astype(np.float64); Ng = NB["Ng"]; gM = (np.arange(len(Ng)) // 16) % 15
        nn = np.zeros_like(n)
        for j in range(15):
            sel = gM == j; nl = Ng[sel].sum()
            if nl > 0 and b["wgM"][j] > 0: nn += b["wgM"][j] * ex[sel].sum(0) / nl
        Mb_in2 = float((nn[ins] * MJ[None, :] * 10 ** dnb).sum()); r2 = abs(Mb_in2 / Mb_in - 1) if Mb_in else 0.0
        twin = float((2 * n[ins] * (MJ * 10 ** dnb * Xn)[None, :]).sum()) / (pL["X"] * Mb)
        frac = cold_in / (pL["X"] * Mb)
        rows.append(dict(bin=ib + 1, log_Mb=lg, r_ta_Mpc=rta, r_ex_RRG1_Mpc=rex, Mb_nb_inside=Mb_in, Mb_nb_inside_route2_rel=r2,
                         cold_nb_inside=cold_in, lens_cold=pL["X"] * Mb, fraction=frac, cosmic_ratio=1 + frac,
                         twin_fraction_doubled=twin, twin_ok=bool(abs(twin / (2 * frac) - 1) <= 1e-6) if frac > 0 else True))
        P(f"Check 2/3 [{f}] bin {ib + 1}: log M_b {lg:.3f}; r_ta {rta:.3f} Mpc (RRG1 r_ex {rex:.3f}); excess neighbours inside: "
          f"M_b {Mb_in:.3e} ({Mb_in / Mb:.3f} of the lens), their rule-6 cold {cold_in:.3e} = {frac:.3f} of the lens's X M_b "
          f"-> cold inside r_ta / region's charge {1 + frac:.3f}; route 2 rel {r2:.1e}; twin x2 {'PASS' if rows[-1]['twin_ok'] else 'FAIL'}")
    RES["checks"]["inside_rta"][f] = rows
# materiality: CENTRAL group logA with the rule's fix vs without
RES["checks"]["material"] = {}; material = False
for f in FOOTS:
    g0 = NS["grade"](NS["corner_set"]("B", f, 3, "R6c")[0]["CENTRAL"]); g1 = NS["grade"](NS["corner_set"]("B", f, 3, "R6cX")[0]["CENTRAL"])
    d = {gg: g1[gg]["logA"] - g0[gg]["logA"] for gg in NS["GROUPS"]}; m_ = max(abs(v) for v in d.values()) >= 0.02; material |= m_
    RES["checks"]["material"][f] = dict(dlogA=d, material=bool(m_))
    P(f"Check 2 materiality [{f}] CENTRAL logA change with neighbours inside r_ta as baryons only: " + " ".join(f"{gg} {v:+.3f}" for gg, v in d.items())
      + f" -> {'MATERIAL' if m_ else 'NOT MATERIAL'}")
ok_aux = all(r["twin_ok"] and r["Mb_nb_inside_route2_rel"] <= 1e-9 for f in FOOTS for r in RES["checks"]["inside_rta"][f])
P(f"Twin (doubled counts double the fraction) and second route (direct summation): {'PASS' if ok_aux else 'FAIL'}")
if not ok_aux:
    P("An audit check failed: NO VERDICT."); RES["words"] = {f: "NO VERDICT" for f in FOOTS}; finish(1)
if not material:
    P("Double count NOT MATERIAL on both footings: no regrade; G11a stands as FAILS / FAILS.")
    RES["words"] = {f: "FAILS (audit clean or immaterial; no regrade)" for f in FOOTS}; finish(0)

# ---------------- regrade with the rule's fix (variants c, m, p)
def show(tag, g):
    P(f"  {tag}: " + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in NS["GROUPS"])
      + f" | chi2 {g['chi2']:.1f}/{g['n']} p {g['p']:.2g} -> {'PASS' if g['pass_'] else 'FAIL'}")
def word_of(r):
    if r["CENTRAL"]["pass_"]: return "PASSES"
    if r["FAVOURABLE"]["pass_"]: return "NOT DECIDED"
    return "FAILS"
for f in FOOTS:
    ws = {}
    for v in ("c", "m", "p"):
        tag = f"R6{v}X|{f}"; P(f"[{tag}] neighbours inside r_ta as baryons only"); outs, _ = NS["corner_set"]("B", f, 3, f"R6{v}X"); r = {}
        for nm in ("UNCORRECTED", "CENTRAL", "FAVOURABLE"):
            g = NS["grade"](outs[nm]); r[nm] = g; show(nm, g)
        r["fav_choice"] = outs["_fav_choice"]; RES["regrade"][tag] = r; ws[v] = word_of(r)
    w = ws["c"] + ("" if len(set(ws.values())) == 1 else " (FRAGILE: m / p read " + " / ".join(ws[v] for v in ("m", "p")) + ")")
    RES["words"][f] = w; P(f"WORD G11a after the audit's fix [{f}]: {w}")
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
