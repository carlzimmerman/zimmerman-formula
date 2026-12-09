#!/usr/bin/env python3
"""RAW11 model stage (FROZEN_CRITERIA.md section 2): the gate's own model (ISO1's build() = KRR1's harness + rule 6's
layout + FBR1 A2's counted-once fix, old inputs) evaluated over the 432 model cells per footing, plus FBR1's CENTRAL /
FAVOURABLE corners and the m / p layout variants. Known answer K-model (B21's data reproduce fbr1_g11a_audit.json).
Writes raw/raw11_models.npz (components per cell, assembled in raw11_grade.py) and raw/raw11_plant.npz (each
footing's CENTRAL-M vector, the planted shear of K-plant / K-mutant). No raw shear is read here.
  nice -n 17 python3 -I -B raw11_model.py      -> raw11_model.out / .json
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.py")
FBR = os.path.join(REPO, "closure_2026_12_03", "FBR1_form_b_rows_at_p9")
RAW = os.path.join(HERE, "raw"); os.makedirs(RAW, exist_ok=True)
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
RES = dict(lane="RAW11", stage="model", checks={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1); RES["log"] = LOG
    json.dump(RES, open(os.path.join(HERE, "raw11_model.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    open(os.path.join(HERE, "raw11_model.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)

# ---------------- ISO1's definitions (read-only exec up to its reproduction block; sys.argv set so MODE = main)
src = open(ISO).read(); cut = src.index("# ---------------- reproduction with the old inputs (main mode only)")
I3 = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO, "main"]
exec(compile(src[:cut], ISO, "exec"), I3); sys.argv = _a
I3["LOG"].clear()
SRC_P0 = I3["SRC_P"]; OLD_NB = I3["OLD_NB"]; AJ = I3["AJ"]
# (c) as a tuple: KRR1's line, patched so that a (d_all, d_imf) tuple is accepted; string modes are unchanged
C_OLD = 'dall = 0.0 if cmode == "none" else 0.095; dimf = FIMF[cmode] if cmode != "none" else 0.0'
C_NEW = ('dall, dimf = ((0.0, 0.0) if cmode == "none" else (0.095, FIMF[cmode])) if isinstance(cmode, str) else (float(cmode[0]), float(cmode[1]))')
assert SRC_P0.count(C_OLD) == 1
LN_NEW = I3["LN_NEW"]; assert SRC_P0.count(LN_NEW) == 1
def build_cell(g, fhot):
    s = SRC_P0.replace(C_OLD, C_NEW)
    if not (g == 1.0 and fhot == 0.0):     # gas / hot sweep: lens M_gal rebuilt from log M*
        s = s.replace(LN_NEW, LN_NEW + f"; lmG0 = lmG.copy(); lmG = np.log10(10 ** lmS * (1 + {g!r} * 10 ** (-0.69 * lmS + 6.63)) + {fhot!r} * 10 ** lmS)")
        WG_OLD = 'wgM=np.bincount(np.clip(np.floor((lmG[m] - 9.6) / 0.1)'           # review R1: the SLS1 count groups stay keyed to the record's masses
        assert s.count(WG_OLD) == 1; s = s.replace(WG_OLD, 'wgM=np.bincount(np.clip(np.floor((lmG0[m] - 9.6) / 0.1)')
    I3["SRC_P"] = s
    NS = I3["build"](OLD_NB, None)
    I3["SRC_P"] = SRC_P0
    if not (g == 1.0 and fhot == 0.0):     # neighbours: each MJ mapped through the same relation at its own M*
        MJ0 = NS["MJ"].copy(); Ms = np.array([NS["mstar_of_mgal"](m) for m in MJ0])
        NS["MJ"] = Ms * (1 + g * 10 ** (-0.69 * np.log10(Ms) + 6.63)) + fhot * Ms
    return NS

GV = (0.5, 1.0, 2.0); FHV = (0.0, 1.0); DAV = (-0.10, 0.0, 0.095, 0.24); DIV = (0.0, 0.15, 0.24); CFV = (0.005, 0.013, 0.024)
FOOTS = ("canonical", "alt")
# ---------------- K-model: CENTRAL with B21's data (string mode and tuple mode) reproduces fbr1_g11a_audit.json
NS = build_cell(1.0, 0.0)
P(f"RAW11 model. ISO1 build (old inputs) with the tuple-(c) patch; KRR1 KA1-KA5 pass: {NS['KA_OK']}  [{time.time() - T0:.0f} s]")
if not NS["KA_OK"]: P("KRR1 known answers failed: NO VERDICT"); finish(1)
RR = NS["RR"]; RES["RR"] = RR; RES["ALLIDX"] = NS["ALLIDX"]; RES["GIDX"] = {k: v for k, v in NS["GIDX"].items()}
ok = True; RES["checks"]["K-model"] = {}
PLANT = {}
for f in FOOTS:
    outs, cc = NS["corner_set"]("B", f, 3, "R6cX"); g0 = NS["grade"](outs["CENTRAL"]); ref = AJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]
    vt = NS["assemble"](NS["components"]("B", f, 3, (0.095, 0.15), "R6cX"), a="a1", cF=0.013)
    rel = abs(g0["chi2"] / ref - 1); dt = float(np.max(np.abs(vt / outs["CENTRAL"] - 1)))
    okf = rel <= 1e-9 and dt <= 1e-12; ok &= okf
    RES["checks"]["K-model"][f] = dict(chi2=g0["chi2"], ref=ref, rel=rel, tuple_vs_string=dt, pass_=bool(okf))
    P(f"K-model [{f}] R6cX CENTRAL with B21 data: chi2 {g0['chi2']:.10f} vs fbr1_g11a_audit {ref:.10f} (rel {rel:.1e}); tuple-(c) vs string max rel {dt:.1e} -> {'PASS' if okf else 'FAIL'}")
    PLANT[f] = outs["CENTRAL"].reshape(4, 15)
if not ok: P("K-model failed: NO VERDICT"); finish(1)
np.savez(os.path.join(RAW, "raw11_plant.npz"), RR=RR, canonical=PLANT["canonical"], alt=PLANT["alt"])
P("plant profiles written (CENTRAL-M per footing, 4 x 15)")

# ---------------- corners and variants at the gas / hot defaults
COR = {}
for f in FOOTS:
    for v in ("c", "m", "p"):
        outs, cc = NS["corner_set"]("B", f, 3, f"R6{v}X")
        COR[f"{f}|{v}|CENTRAL"] = outs["CENTRAL"]; COR[f"{f}|{v}|FAVOURABLE"] = outs["FAVOURABLE"]
        COR[f"{f}|{v}|FAVCHOICE"] = json.dumps(outs["_fav_choice"])
        P(f"  corners [{f}|{v}] favourable choice {outs['_fav_choice']}  [{time.time() - T0:.0f} s]")
lgmax = []
# ---------------- the 432 cells: components (base, a1, host) per (gas, hot, d_all, d_imf), per footing
shape = (2, len(GV), len(FHV), len(DAV), len(DIV), 4, 15)
BASE = np.zeros(shape); A1 = np.zeros(shape); HOST = np.zeros(shape)
for ig, g in enumerate(GV):
    for ih, fh in enumerate(FHV):
        NSg = NS if (g == 1.0 and fh == 0.0) else build_cell(g, fh)
        meds = [b["lmG_med"] for b in NSg["BINS"]]
        P(f"cell gas x{g} f_hot {fh}: bin median log M_gal {', '.join(f'{m:.3f}' for m in meds)}; neighbour MJ[0..-1] {NSg['MJ'][0]:.3e}..{NSg['MJ'][-1]:.3e}  [{time.time() - T0:.0f} s]")
        lgmax.append(max(meds) + 0.24 + 0.24)
        for fi, f in enumerate(FOOTS):
            for ia, da in enumerate(DAV):
                for ii, di in enumerate(DIV):
                    comp = NSg["components"]("B", f, 3, (da, di), "R6cX")
                    for b in range(4):
                        BASE[fi, ig, ih, ia, ii, b] = comp[b]["base"]; A1[fi, ig, ih, ia, ii, b] = comp[b]["a1"]; HOST[fi, ig, ih, ia, ii, b] = comp[b]["host"]
            P(f"  [{f}] 12 (d_all, d_imf) cells done  [{time.time() - T0:.0f} s]")
        if NSg is not NS: del NSg
# layout node range check (nearest node in log M_gal, 7..13)
RES["checks"]["layout_range"] = dict(max_lg_used_estimate=max(lgmax), grid_top=13.0, pass_=bool(max(lgmax) < 13.0))
P(f"layout range: highest bin-median log M_gal used <= {max(lgmax):.2f} (grid top 13.0)")
# consistency: the assembled CENTRAL cell equals the corner's CENTRAL
for fi, f in enumerate(FOOTS):
    v = (BASE[fi, 1, 0, 2, 1] + A1[fi, 1, 0, 2, 1] + 0.013 * HOST[fi, 1, 0, 2, 1]).reshape(60)
    d = float(np.max(np.abs(v / COR[f"{f}|c|CENTRAL"] - 1))); RES["checks"][f"assembled_central_{f}"] = d
    P(f"assembled CENTRAL cell vs corner CENTRAL [{f}]: max rel {d:.1e}")
np.savez(os.path.join(RAW, "raw11_models.npz"), RR=RR, GV=GV, FHV=FHV, DAV=DAV, DIV=DIV, CFV=CFV, BASE=BASE, A1=A1, HOST=HOST,
         **{k.replace("|", "__"): v for k, v in COR.items()})
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
