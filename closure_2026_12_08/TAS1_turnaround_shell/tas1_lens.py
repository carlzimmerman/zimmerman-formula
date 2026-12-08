#!/usr/bin/env python3
"""TAS1 G11a prediction (TAS1_CRITERIA.md sections 3, 6): the cluster-fitted shell (f_s, eta) carried with no refit into
FBR1 AMENDMENT A2's harness (KRR1 definitions, a1 line patched so neighbours inside the lens's r_ta carry baryons only,
rule 6's layout at P9). Every system's form-B mass function gains a top-hat shell at r_s = f_s r_ta (r_ta = x_ta r_M of
its layout node), M_s = eta M_b (1 + X). Variant c is the word; m and p, and the FAVOURABLE corner, are reported.
    nice -n 15 python3 -I -B tas1_lens.py     (reads tas1_clusters.json)  -> tas1_lens.json / tas1_lens.out
Carl's idea (2026-12-08). kappa = 1/2 and 5.41 FITTED; footings never pooled; cold dark energy is a gravitating field
component, never a particle; adopts nothing; changes no gate word."""
import contextlib, hashlib, importlib.util, io, json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
KRR = os.path.join(REPO, "closure_2026_11_24", "KRR1_kids_large_radius_reread", "krr1.py")
RGK = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule")
FBR = os.path.join(REPO, "closure_2026_12_03", "FBR1_form_b_rows_at_p9")
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
PINS = {KRR: "a72076829adbd36f", os.path.join(RGK, "rgk1_layout_eval.py"): "d270e09ce5e4e716", os.path.join(RGK, "rgk1_layout.npz"): "6865f23dafcf5387",
        os.path.join(FBR, "fbr1_g11a_audit.py"): "da24d8f8f2fb496c", os.path.join(FBR, "fbr1_g11a_audit.json"): "d739578ab2bfb947"}
for p, h in PINS.items():
    got = hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]
    if got != h: raise SystemExit(f"PIN MISMATCH {p}: {got} != {h}; lane stops")
sys.path.insert(0, HERE); import tas1_shell as TS
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
W = 0.2

# ---------------- FBR1 A2's harness, rebuilt as fbr1_g11a_audit.py builds it (its text, read-only)
spec = importlib.util.spec_from_file_location("rgk1_layout_eval", os.path.join(RGK, "rgk1_layout_eval.py"))
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
L = np.load(os.path.join(RGK, "rgk1_layout.npz")); FOOTL = list(L["foots"]); VARS = list(L["variants"]); LMG = L["LMG"]; ZG = L["ZG"]
ZI = int(np.argmin(np.abs(ZG - 0.3)))
def node(f, v, lg):
    i = int(np.argmin(np.abs(LMG - lg))); fi, vi = FOOTL.index(f), VARS.index(v)
    return {k: float(L[k][fi, vi, i, ZI]) for k in E.KEYS}
src = open(KRR).read(); cut = src.index('for f in FOOTS:\n    for k in (2, 3): run("B", f, k)')
A1_OLD = 'a1 = nb_esd(NCNT[BINS.index(b)], nb_M3list(model, f, k, b["z"], dnb, sup, mult))'
A1_NEW = 'a1 = nb_esd_ex(NCNT[BINS.index(b)], model, f, k, b, dall, dimf, dnb, sup, mult)'
assert src.count(A1_OLD) == 1, "a1 line"
src_p = src[:cut].replace(A1_OLD, A1_NEW)
NS = {"__file__": KRR, "__name__": "krr1_lib"}; _a = sys.argv; sys.argv = [KRR]
def nb_esd_ex(n, model, f, k, b, dall, dimf, dnb, sup, mult):          # fbr1_g11a_audit.py's, EXF = 1
    full = NS["nb_M3list"](model, f, k, b["z"], dnb, sup, mult)
    if not (model == "B" and str(sup).startswith("R6") and str(sup).endswith("X")):
        return NS["nb_esd"](n, full)
    rta = r_ta(f, b["lmG_med"] + dall + b["fe"] * dimf, sup[2])
    inside = (NS["SC"] < rta).astype(float)[:, None]
    pts = [(lambda r, m=m * 10 ** dnb: m * np.ones_like(np.asarray(r, float))) for m in NS["MJ"]]
    return NS["nb_esd"](n * (1 - inside), full) + NS["nb_esd"](n * inside, pts)
NS["nb_esd_ex"] = nb_esd_ex
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src_p, KRR, "exec"), NS)
sys.argv = _a
G, MS, A0, FOOTS, rM_Mpc = NS["G"], NS["MS"], NS["A0"], NS["FOOTS"], NS["rM_Mpc"]
def r_ta(f, lg, v="c"):
    p = node(f, v, lg); return p["xta"] * rM_Mpc(10 ** lg, A0[f])
M3_orig = NS["M3_formB"]
def M3_rule6(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if not str(sup).startswith("R6"):
        return M3_orig(f, Mb, z, k, sup, mult, t1)
    p = node(f, sup[2], math.log10(Mb)); rM = rM_Mpc(Mb, A0[f])
    return lambda r: Mb * (1.0 + E.M3(p, np.asarray(r, float) / rM))
# ---------------- the one change: every R6 system carries the shell
SHELL = {"v": None}          # (f_s, eta, norm) with norm "total" (M_b (1 + X)) or "baryon" (eta is then eta_b on M_b)
def shellM(r, rs, Ms):
    r = np.asarray(r, float); r1, r2 = rs * (1 - W / 2), rs * (1 + W / 2); return Ms * np.clip((r ** 3 - r1 ** 3) / (r2 ** 3 - r1 ** 3), 0.0, 1.0)
def M3_tas(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    base = M3_rule6(f, Mb, z, k, sup, mult, t1)
    if SHELL["v"] is None or not str(sup).startswith("R6"): return base
    fs, eta, norm = SHELL["v"]; p = node(f, sup[2], math.log10(Mb)); rta = p["xta"] * rM_Mpc(Mb, A0[f])
    Ms = eta * Mb * ((1.0 + p["X"]) if norm == "total" else 1.0); rs = fs * rta
    return lambda r: base(r) + shellM(r, rs, Ms)
NS["M3_formB"] = M3_tas
P(f"TAS1 G11a. FBR1 A2's harness rebuilt (KRR1 KA1-KA5: {NS['KA_OK']}); pins match  [{time.time() - T0:.0f} s]")
GROUPS = NS["GROUPS"]
def grade_set(f, v):
    NS["_cache"].clear(); outs, _ = NS["corner_set"]("B", f, 3, f"R6{v}X"); return {nm: NS["grade"](outs[nm]) for nm in ("UNCORRECTED", "CENTRAL", "FAVOURABLE")}
def show(tag, g):
    P(f"  {tag}: " + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" if g[gg]['logA'] is not None else f"{gg} A {g[gg]['A']:+.3f}(<= 0)*" for gg in GROUPS)
      + f" | chi2 {g['chi2']:.1f}/{g['n']} p {g['p']:.2g}")
RES = dict(K={}, runs={}, legs={})
# ---------------- K0
FJ = json.load(open(os.path.join(FBR, "fbr1_g11a_audit.json")))
K0 = True; base = {}
for f in FOOTS:
    SHELL["v"] = None; g = grade_set(f, "c"); base[f] = g; c2r = FJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]; rel = abs(g["CENTRAL"]["chi2"] / c2r - 1); K0 &= rel <= 1e-9
    P(f"K0 [{f}] eta 0: CENTRAL chi2 {g['CENTRAL']['chi2']:.4f} vs FBR1 A2 {c2r:.4f} (rel {rel:.1e})"); show("CENTRAL eta 0", g["CENTRAL"])
RES["K"]["K0"] = K0; P(f"K0: {'PASS' if K0 else 'FAIL'}")
# ---------------- K1-pipe (lens projection) and K2 (planted shell on a real lens)
RR = NS["RR"]; worst = 0.0
for rs in (0.3, 0.7, 1.2):
    Ms = 1e12; e = NS["esd_at"](lambda r: shellM(r, rs, Ms)); cf = TS.dsig_thick(RR, rs, Ms, W) / 1e12; m = np.abs(RR / rs - 1) > 0.2
    d = float(np.max(np.abs(e - cf)[m] / (Ms / (math.pi * (RR[m] * 1e6) ** 2)))); worst = max(worst, d); P(f"K1-pipe lens r_s {rs} Mpc: worst |d| / (M_s / pi R^2) {d:.4f} over {int(m.sum())} radii")
K1P = worst <= 0.02; RES["K"]["K1pipe"] = dict(worst=worst, ok=K1P); P(f"K1-pipe lens: {'PASS' if K1P else 'FAIL'} (line 0.02)")
lg = 10.5; f = "canonical"; p = node(f, "c", lg); Mb = 10 ** lg; rta = p["xta"] * rM_Mpc(Mb, A0[f]); fs_, eta_ = 0.5, 0.2; Ms = eta_ * Mb * (1 + p["X"]); rs = fs_ * rta
b0 = NS["esd_at"](M3_rule6(f, Mb, 0.3, 3, "R6c")); SHELL["v"] = (fs_, eta_, "total"); b1 = NS["esd_at"](M3_tas(f, Mb, 0.3, 3, "R6c")); SHELL["v"] = None
cf = TS.dsig_thick(RR, rs, Ms, W) / 1e12; m = np.abs(RR / rs - 1) > 0.2; d2 = float(np.max(np.abs((b1 - b0) - cf)[m] / (Ms / (math.pi * (RR[m] * 1e6) ** 2))))
K2 = d2 <= 0.02; RES["K"]["K2"] = dict(worst=d2, ok=K2, r_ta=rta, r_s=rs, Ms=Ms)
P(f"K2 lens planted shell (log M_b 10.5, f_s 0.5, eta 0.2; r_ta {rta:.3f} Mpc, r_s {rs:.3f}, M_s {Ms:.3e} Msun): recovered through the harness, worst {d2:.4f} -> {'PASS' if K2 else 'FAIL'}")
# ---------------- the lens bins' shells (for the bill)
RES["bins"] = []
for ib, b in enumerate(NS["BINS"]):
    lgm = b["lmG_med"] + 0.095 + b["fe"] * NS["FIMF"]["central"]; pp = node("canonical", "c", lgm)
    RES["bins"].append(dict(bin=ib + 1, log_Mb=lgm, r_ta=pp["xta"] * rM_Mpc(10 ** lgm, A0["canonical"]), Mta=10 ** lgm * (1 + pp["X"]), X=pp["X"]))
    P(f"lens bin {ib + 1}: log M_b {lgm:.3f}, r_ta {RES['bins'][-1]['r_ta']:.3f} Mpc, M_ta {RES['bins'][-1]['Mta']:.3e} Msun (1 + X = {1 + pp['X']:.2f})")
if not (K0 and K1P and K2):
    P("A control failed: G11a leg NOT EVALUABLE."); RES["legs"] = {f: "NOT EVALUABLE" for f in FOOTS}
else:
    CJ = json.load(open(os.path.join(HERE, "tas1_clusters_fallback.json")))   # D1: words read on the analytic route
    for f in FOOTS:
        legs = {}
        for fs in ("0.034", "0.0615"):
            F = CJ["fits"][f"{fs}|{f}"]["fitted"]
            if F is None: continue
            use = CJ["legs"][f]["per_fs"][fs] or (fs == "0.034" and not CJ["legs"][f]["passes"])
            if not use: continue
            sh = tuple(F["shell"]); P(f"\n[{f}] cluster fit at f* {fs}: (f_s, eta) = {sh} ({'cluster leg passes here' if CJ['legs'][f]['per_fs'][fs] else 'information: cluster leg fails'})")
            SHELL["v"] = (sh[0], sh[1], "total"); r = {}
            for v in ("c", "m", "p"):
                g = grade_set(f, v); r[v] = g
                for nm in ("CENTRAL", "FAVOURABLE"): show(f"R6{v}X {nm}", g[nm])
            SHELL["v"] = None
            c = r["c"]["CENTRAL"]; c0 = base[f]["CENTRAL"]
            g1 = c["G1M"]["pass_"]; g3 = abs(c["G3M"]["nsig"]) <= abs(c0["G3M"]["nsig"]); inner = all(c[gg]["pass_"] or not c0[gg]["pass_"] for gg in ("G100", "G200", "G300"))
            ok = g1 and g3 and inner
            P(f"  G11a leg [{f}] f* {fs}: 0.5-1.1 Mpc logA {c['G1M']['logA'] if c['G1M']['logA'] is not None else float('nan'):+.3f} ({c['G1M']['nsig']:+.1f} sigma; eta 0 {c0['G1M']['logA']:+.3f}, {c0['G1M']['nsig']:+.1f}) {'within 2 sigma' if g1 else 'OUTSIDE 2 sigma'}; "
              f"1.3-2.7 Mpc {c['G3M']['nsig']:+.1f} sigma vs eta 0 {c0['G3M']['nsig']:+.1f} {'not worse' if g3 else 'WORSE'}; inner groups {'unbroken' if inner else 'BROKEN'}; chi2 {c['chi2']:.1f} (eta 0 {c0['chi2']:.1f}) -> {'PASSES' if ok else 'FAILS'}")
            legs[fs] = dict(shell=sh, ok=ok, g1m=g1, g3m=g3, inner=inner, runs=r)
            if f == "canonical" and fs == ("0.034" if "0.034" in legs else fs):
                SHELL["v"] = (sh[0], 6.364 * sh[1], "baryon"); gb = grade_set(f, "c"); SHELL["v"] = None
                show(f"READING baryon normalisation eta_b = 6.364 eta = {6.364 * sh[1]:.3f} on M_b, CENTRAL", gb["CENTRAL"]); legs[fs]["baryon_reading"] = gb["CENTRAL"]
        RES["legs"][f] = legs
RES["base"] = base; RES["seconds"] = round(time.time() - T0, 1); RES["log"] = LOG
json.dump(RES, open(os.path.join(HERE, "tas1_lens.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
open(os.path.join(HERE, "tas1_lens.out"), "w").write("\n".join(LOG) + "\n")
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
