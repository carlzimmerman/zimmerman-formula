#!/usr/bin/env python3
"""FBR1 section 1 (FROZEN_CRITERIA.md, committed alone first): G11a, the KiDS large-radius lensing (B21 Fig-3 raw ESD),
re-graded with rule 6's ADOPTED layout at the adopted stiffness point P9 (the pure-dust limit), both footings.
KRR1's committed harness is executed unchanged up to its graded runs; the only change is the form B model.
  nice -n 17 python3 -I -B fbr1_g11a.py            -> fbr1_g11a.json / fbr1_g11a.out
  nice -n 17 python3 -I -B fbr1_g11a.py --mutate   -> reads rgk1_layout_MUTATE.npz; must stop at KA-R3 (NO VERDICT)
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. kappa = 1/2 and 5.41 FITTED.
The registered DR4 wide-binary label is UNDECIDED. Adopts nothing."""
import contextlib, importlib.util, io, json, math, os, sys, time
import numpy as np
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
KRR = os.path.join(REPO, "closure_2026_11_24", "KRR1_kids_large_radius_reread", "krr1.py")
RGK = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule")
MUT = "--mutate" in sys.argv
TAG = "fbr1_g11a" + ("_MUTATE" if MUT else "")
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def finish(res):
    res["seconds"] = round(time.time() - T0, 1); res["log"] = LOG
    json.dump(res, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(LOG) + "\n")

# ---------------- rule 6's layout (RGK1, read-only)
spec = importlib.util.spec_from_file_location("rgk1_layout_eval", os.path.join(RGK, "rgk1_layout_eval.py"))
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
L = np.load(os.path.join(RGK, "rgk1_layout_MUTATE.npz" if MUT else "rgk1_layout.npz"))
FOOTL = list(L["foots"]); VARS = list(L["variants"]); LMG = L["LMG"]; ZG = L["ZG"]
ZI = int(np.argmin(np.abs(ZG - 0.3))); assert abs(ZG[ZI] - 0.3) < 1e-9
def node(f, v, i, zi=ZI):
    fi, vi = FOOTL.index(f), VARS.index(v)
    return {k: float(L[k][fi, vi, i, zi]) for k in E.KEYS}
P(f"FBR1 G11a. Layout file: {'rgk1_layout_MUTATE.npz (TWIN)' if MUT else 'rgk1_layout.npz'}; grid {len(LMG)} x {len(ZG)}; graded z node {ZG[ZI]}")

# ---------------- KRR1's harness, executed unchanged up to its graded runs
src = open(KRR).read(); cut = src.index('for f in FOOTS:\n    for k in (2, 3): run("B", f, k)')   # D1: definitions only, no run
NS = {"__file__": KRR, "__name__": "krr1_lib"}; _a = sys.argv; sys.argv = [KRR]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], KRR, "exec"), NS)
sys.argv = _a
P(f"KRR1 harness loaded; its own known answers KA1-KA5 all pass: {NS['KA_OK']}  [{time.time() - T0:.0f} s]")
G, MS, MPC, A0, FOOTS = NS["G"], NS["MS"], NS["MPC"], NS["A0"], NS["FOOTS"]
RES = dict(lane="FBR1", section="G11a", mutate=MUT, KA={}, runs={}, words={})
KA = RES["KA"]

# ---------------- known answers on the layout (before any graded number)
ok_r1, ok_r2, ok_r4 = True, True, True; d1 = d2 = d4 = 0.0
for f in FOOTS:
    for i in range(len(LMG)):
        p = node(f, "c", i)
        rM_exp = math.sqrt(G * 10 ** LMG[i] * MS / A0[f]); d2 = max(d2, abs(p["rM"] / rM_exp - 1))
        d4 = max(d4, abs(float(E.M3(p, p["xta"])) / p["X"] - 1))
        if p["mode"] != 0:
            x = 0.5 * p["xset"]; law = (math.sqrt(1 + 4 * x * x) - 1) / 2
            d1 = max(d1, abs(float(E.M3(p, x)) / law - 1))
ok_r1, ok_r2, ok_r4 = d1 < 1e-12, d2 < 1e-3, d4 < 1e-9
KA["KA-R1"] = dict(max_rel=d1, pass_=ok_r1); KA["KA-R2"] = dict(max_rel=d2, pass_=ok_r2); KA["KA-R4"] = dict(max_rel=d4, pass_=ok_r4)
P(f"KA-R1 law inside R_3 (x = 0.5 x_set, every node below v*): max rel {d1:.1e} -> {'PASS' if ok_r1 else 'FAIL'}")
P(f"KA-R2 r_M = sqrt(G M / a0) with KRR1's a0: max rel {d2:.1e} -> {'PASS' if ok_r2 else 'FAIL'}")
P(f"KA-R4 cold mass at x_ta = X: max rel {d4:.1e} -> {'PASS' if ok_r4 else 'FAIL'}")
ok_r3 = True; KA["KA-R3"] = {}
for f in FOOTS:
    fi = FOOTL.index(f); Rs = L["xset"][fi, 0, :, 0] * L["rM"][fi, 0, :, 0] / (MPC / 1e3)   # kpc, z = 0, variant c
    rset = 10 ** float(np.interp(10.825, LMG, np.log10(Rs))); p3 = abs(rset - 99.0) <= 1.0; ok_r3 &= p3
    KA["KA-R3"][f] = dict(R_set_kpc=rset, pass_=bool(p3))
    P(f"KA-R3 [{f}] Milky Way log M_b 10.825, z 0: R_set {rset:.2f} kpc (99 +- 1) -> {'PASS' if p3 else 'FAIL'}")
if not (ok_r1 and ok_r2 and ok_r3 and ok_r4 and NS["KA_OK"]):
    P("A known answer failed: NO VERDICT. No graded number is computed.")
    RES["words"] = {f: "NO VERDICT" for f in FOOTS}; finish(RES); sys.exit(0 if MUT else 1)

# ---------------- KA-R0: the harness reproduces KRR1's committed CENTRAL chi^2 (form B, k 3, S1)
KJ = json.load(open(os.path.join(os.path.dirname(KRR), "krr1.json")))
okr0 = True; KA["KA-R0"] = {}
for f in FOOTS:
    outs, _ = NS["corner_set"]("B", f, 3)
    c2 = NS["grade"](outs["CENTRAL"])["chi2"]; c2c = KJ["runs"][f"B|{f}|k3|S1|x1.0"]["CENTRAL"]["grade"]["chi2"]
    rel = abs(c2 / c2c - 1); p0 = rel <= 1e-6; okr0 &= p0; KA["KA-R0"][f] = dict(chi2=c2, committed=c2c, rel=rel, pass_=bool(p0))
    P(f"KA-R0 [{f}] KRR1 form B k3 S1 CENTRAL chi2 {c2:.4f} vs committed {c2c:.4f} (rel {rel:.1e}) -> {'PASS' if p0 else 'FAIL'}  [{time.time() - T0:.0f} s]")
if not okr0:
    P("KA-R0 failed: NO VERDICT."); RES["words"] = {f: "NO VERDICT" for f in FOOTS}; finish(RES); sys.exit(1)

# ---------------- the one change: form B's model is rule 6's adopted layout
M3_orig = NS["M3_formB"]; rM_Mpc = NS["rM_Mpc"]
def M3_rule6(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if not str(sup).startswith("R6"):
        return M3_orig(f, Mb, z, k, sup, mult, t1)
    v = sup[2]; lg = math.log10(Mb); i = int(np.argmin(np.abs(LMG - lg))); p = node(f, v, i)
    rM = rM_Mpc(Mb, A0[f])
    def M3(r):          # t1: rule 6's layout already holds the reference layout outside R_3 (no T1 added)
        return Mb * (1.0 + E.M3(p, np.asarray(r, float) / rM))
    return M3
NS["M3_formB"] = M3_rule6

# ---------------- second route: independent SI projection for one galaxy
def si_esd(f, lg, Rmpc_list):
    Mb = 10 ** lg * MS; i = int(np.argmin(np.abs(LMG - lg))); p = node(f, "c", i)
    rM = math.sqrt(G * Mb / A0[f])
    def dMdr(r):        # kg / m, cold component only, central difference of the layout's enclosed mass
        h = 1e-6 * r; return Mb * (float(E.M3(p, (r + h) / rM)) - float(E.M3(p, (r - h) / rM))) / (2 * h)
    Mc_tot = Mb * float(E.M3(p, 2 * p["xta"]))
    brk = [p["xset"] * rM, p["xta"] * rM]
    out = []
    for Rm in Rmpc_list:
        R = Rm * MPC
        def Mcyl(R):
            pts = [b for b in brk if b > R]; lo = R; s = 0.0
            for hi in pts + [1.0001 * p["xta"] * rM]:
                if hi > lo: s += quad(lambda r: dMdr(r) * math.sqrt(max(0.0, 1 - (R / r) ** 2)), lo, hi, limit=400)[0]
                lo = hi
            return Mb + Mc_tot - s
        h = 1e-3 * R; Sig = (Mcyl(R + h) - Mcyl(R - h)) / (2 * h) / (2 * math.pi * R)
        out.append((Mcyl(R) / (math.pi * R * R) - Sig) * NS["PC"] ** 2 / MS)   # kg/m^2 -> Msun/pc^2
    return np.array(out)
RR = NS["RR"]; idx = [int(np.argmin(np.abs(RR - r))) for r in (0.56, 0.76, 1.04)]
h_esd = NS["esd_at"](M3_rule6("canonical", 10 ** 10.5, 0.3, 3, "R6c"))[idx]
s_esd = si_esd("canonical", 10.5, RR[idx])
dev = float(np.max(np.abs(s_esd / h_esd - 1))); okSI = dev <= 0.02
KA["SI-route"] = dict(R_Mpc=RR[idx].tolist(), harness=h_esd.tolist(), si=s_esd.tolist(), max_rel=dev, pass_=okSI)
P(f"Second route (SI quadrature, log M 10.5, z 0.3, canonical) at R {', '.join(f'{r:.3f}' for r in RR[idx])} Mpc: harness "
  f"{', '.join(f'{x:.3f}' for x in h_esd)}, SI {', '.join(f'{x:.3f}' for x in s_esd)} Msun/pc^2; max rel {dev:.4f} -> {'PASS' if okSI else 'FAIL'}")
if not okSI:
    P("Second route disagrees beyond 2 %: NO VERDICT."); RES["words"] = {f: "NO VERDICT" for f in FOOTS}; finish(RES); sys.exit(1)

# ---------------- graded runs: rule 6's layout, variants c (the word), m and p (reported)
GROUPS = NS["GROUPS"]
def show(tag, g):
    P(f"  {tag}: " + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS)
      + f" | chi2 {g['chi2']:.1f}/{g['n']} p {g['p']:.2g} -> {'PASS' if g['pass_'] else 'FAIL'}")
def word_of(r):
    if r["CENTRAL"]["pass_"]: return "PASSES"
    if r["FAVOURABLE"]["pass_"]: return "NOT DECIDED"
    return "FAILS"
for f in FOOTS:
    ws = {}
    for v in ("c", "m", "p"):
        tag = f"R6{v}|{f}"; P(f"[{tag}]"); outs, cc = NS["corner_set"]("B", f, 3, f"R6{v}")
        r = {}
        for nm in ("UNCORRECTED", "CENTRAL", "FAVOURABLE", "a2 only (no T1), central c"):
            g = NS["grade"](outs[nm]); r[nm] = g; show(nm, g)
        r["fav_choice"] = outs["_fav_choice"]; P(f"  favourable choice {outs['_fav_choice']}")
        ratio = (NS["DD"] / outs["CENTRAL"].reshape(4, 15))
        r["data_over_model_CENTRAL_G1M"] = ratio[:, [int(np.argmin(np.abs(RR - x))) for x in (0.561, 0.762, 1.037)]].tolist()
        RES["runs"][tag] = r; ws[v] = word_of(r); P(f"  word ({v}): {ws[v]}  [{time.time() - T0:.0f} s]")
    w = ws["c"] + ("" if len(set(ws.values())) == 1 else " (FRAGILE: m / p read " + " / ".join(ws[v] for v in ("m", "p")) + ")")
    RES["words"][f] = w; P(f"WORD G11a [{f}] at P9 with rule 6's layout: {w}")
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(RES)
