#!/usr/bin/env python3
"""CCC1 (FROZEN_CRITERIA.md, committed alone first): KiDS G11a W1 row with the gated core, through G11R1's harness
(MMR1's hook: NS["M3_formB"] replaced). K0: unpatched rule-6 chi2 199.1117588282 / 195.8266541520; law alone
113.74 / 126.79. Gated model: g per bin from ccc1_main.json (SLACS line at the bin's upper edge vs v_th); MUTATE: g = 1
in every bin at the X-COP-fitted (eta, s), additive and law-source readings.
    nice -n 15 python3 -I -B ccc1_kids.py   -> ccc1_kids.json / ccc1_kids.out
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import json, math, os, sys, time, resource
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
G11R1 = os.path.join(REPO, "closure_2026_12_09", "G11R1_g11a_grader_reconciliation")
T0 = time.time(); LOG = []; RES = dict(lane="CCC1 KiDS G11a", criteria="0a4372ee08", checks={}, rows={},
                                       note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def save():
    RES["seconds"] = round(time.time() - T0, 1); RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30
    json.dump(RES, open(os.path.join(HERE, "ccc1_kids.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "ccc1_kids.out"), "w").write("\n".join(LOG) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw); P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=float)}")
MJ = json.load(open(os.path.join(HERE, "ccc1_main.json"))); VTH = MJ["gate"]["v_th"]; VK = MJ["gate"]["kids"]
SRC = open(os.path.join(G11R1, "g11r1.py")).read(); CUT = SRC.index("# ---------------- RAW11 data")
G = {"__file__": os.path.join(G11R1, "g11r1.py"), "__name__": "g11r1_lib"}
_a = sys.argv; sys.argv = [G["__file__"]]
exec(compile(SRC[:CUT], G["__file__"], "exec"), G); sys.argv = _a
NS, asm, model_full, g_krr, lin = G["NS"], G["asm"], G["model_full"], G["g_krr"], G["lin"]
FOOTS = ("canonical", "alt"); GIDX = NS["GIDX"]
P(f"CCC1 KiDS G11a. Harness loaded (G11R1 prefix), KRR1 KA pass {NS['KA_OK']}  [{time.time() - T0:.0f} s]")
REF = {"canonical": 199.1117588282, "alt": 195.8266541520}; REFL = {"canonical": 113.74, "alt": 126.79}
for f in FOOTS:
    c2 = g_krr(lin(model_full(f, "W1")))["chi2"]; chk(f"K0_KiDS_rule6|{f}", abs(c2 / REF[f] - 1) <= 1e-9, chi2=c2, ref=REF[f])
M3_orig = NS["M3_formB"]; Xlaw = NS["Xlaw"]; rM_Mpc = NS["rM_Mpc"]; A0 = NS["A0"]
# the gate per bin, by the bin's own median mass mapped to its edge (KiDS bins: g = 0 unless VK > v_th)
GATE = [1.0 if v > VTH else 0.0 for v in VK]; P(f"gate per B21 bin (v_K {np.round(VK, 1).tolist()} vs v_th {VTH:.1f}): {GATE}")
BINM = sorted(set(round(b["lmG_med"], 6) for b in NS["BINS"]))
def make_M3(eta, s, mode, force):
    def M3(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
        rM = rM_Mpc(Mb, A0[f]); a = s * rM
        lg = math.log10(Mb); ib = int(np.argmin([abs(lg - (b["lmG_med"] + 0.095 + b["fe"] * NS["FIMF"]["central"])) for b in NS["BINS"]]))
        g = 1.0 if force else GATE[ib]
        def fun(r, Mb=Mb, rM=rM, a=a, g=g):
            r = np.asarray(r, float); Mc = g * eta * Mb * r * r / (r + a) ** 2
            if mode == "add": return Mb * (1.0 + Xlaw(r / rM)) + Mc
            Ms = Mb + Mc; rMs = np.sqrt(Ms / Mb) * rM; return Ms * (1.0 + Xlaw(r / rMs))
        return fun
    return M3
def grade(fun, f, tag):
    NS["M3_formB"] = fun; NS["NCNT"] = G["NC"]["W1"]; NS["_cache"].clear()
    try:
        cl = NS["components"]("B", f, 3, "central", tag); v = lin(asm(cl, "a1", 0.013))
    finally:
        NS["M3_formB"] = M3_orig; NS["_cache"].clear()
    gk = g_krr(v); return dict(chi2=float(gk["chi2"]), n=int(gk["n"]), logA={k: gk[k]["logA"] for k in GIDX}, passes=bool(gk["chi2"] <= 73.68))
for f in FOOTS:
    e_a, s_a = MJ["fit"][f"{f}|add|primary"]["eta"], MJ["fit"][f"{f}|add|primary"]["s"]; e_l, s_l = MJ["fit"][f"{f}|law|primary"]["eta"], MJ["fit"][f"{f}|law|primary"]["s"]
    law = grade(make_M3(0.0, 1.0, "add", False), f, "CCC1law"); chk(f"K0_KiDS_law|{f}", abs(law["chi2"] - REFL[f]) <= 0.01, chi2=law["chi2"], ref=REFL[f])
    RES["rows"][f"law_only|{f}"] = law
    for mode, (e, s) in (("add", (e_a, s_a)), ("law", (e_l, s_l))):
        gp = grade(make_M3(e, s, mode, False), f, f"CCC1{mode}g"); mu = grade(make_M3(e, s, mode, True), f, f"CCC1{mode}m")
        brk = gp["chi2"] - law["chi2"] > 9
        RES["rows"][f"gated|{f}|{mode}"] = dict(**gp, dchi2=gp["chi2"] - law["chi2"], broken=bool(brk)); RES["rows"][f"mutate|{f}|{mode}"] = dict(**mu, dchi2=mu["chi2"] - law["chi2"])
        P(f"[{f}] {mode}: law {law['chi2']:.2f}; gated core {gp['chi2']:.2f} (d {gp['chi2'] - law['chi2']:+.2f}) {'BROKEN' if brk else 'not broken'}; "
          f"MUTATE (gate on in every bin) {mu['chi2']:.2f} (d {mu['chi2'] - law['chi2']:+.2f}); G1M/G3M mutant {mu['logA']['G1M']:+.3f}/{mu['logA']['G3M']:+.3f}")
        save()
P(f"done [{time.time() - T0:.0f} s], peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30:.2f} GB. Information only; adopts nothing.")
save()
