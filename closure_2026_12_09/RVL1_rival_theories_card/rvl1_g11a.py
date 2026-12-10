#!/usr/bin/env python3
"""RVL1 G11a (FROZEN_CRITERIA.md section 5): MOG and emergent gravity on LFX1's G11a chain (KRR1's harness with ISO1's
isolated-sample counts), read-only. ISO1's definitions are exec'd as LFX1 does; the harness's LCDM mass function
M3_lcdm(M*, z) is replaced by the rival's M3(r) on the lens's galaxy mass Mgal (stars + cold gas through the record's
gas formula, the baryons form B's lenses carry), for the lens and every neighbour.
  MOG: M3(r) = Mgal [1 + alpha - alpha (1 + mu r) e^(-mu r)], alpha 8.89, mu 0.042 / kpc
  EG : M3(r) = Mgal + r sqrt(c H0 Mgal / 6 G), H0 = the harness's H0
K0: the unreplaced harness reproduces LFX1's LCDM L0 CENTRAL chi2 (8954.1, rel 1e-6), and form B R6cX ISO1's.
MUTATE: MOG alpha 0 equals the baryon point mass and moves chi2.
    nice -n 15 python3 -I -B rvl1_g11a.py  -> rvl1_g11a.json / .out.   Adopts nothing; footings never pooled."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection")
LFXJ = json.load(open(os.path.join(REPO, "closure_2026_12_08", "LFX1_like_for_like_fail_ledger", "lfx1_g11a.json")))
IJ = json.load(open(os.path.join(ISO, "iso1_g11a.json")))
T0 = time.time(); LOG = []; RES = dict(lane="RVL1", row="G11a", checks={}, runs={}, words={})
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
SRC = open(os.path.join(ISO, "iso1_g11a.py")).read(); CUT = SRC.index("OLD_NB = os.path.join(")
D = {"__file__": os.path.join(ISO, "iso1_g11a.py"), "__name__": "iso1_lib"}
_a = sys.argv; sys.argv = [D["__file__"]]; exec(compile(SRC[:CUT], D["__file__"], "exec"), D); sys.argv = _a
NS = D["build"](os.path.join(ISO, "iso1_nb_iso.npz"), np.ones(181477, bool)); GROUPS, FOOTS = NS["GROUPS"], NS["FOOTS"]
P("RVL1 G11a: MOG and EG on LFX1's chain (KRR1 harness, ISO1 inputs). kappa = 1/2 and 5.41 FITTED. Footings never pooled.")
def grade_all(tag, f):
    outs, _ = NS["corner_set"]("L", f, 2); r = {}
    for nm in ("UNCORRECTED", "CENTRAL", "FAVOURABLE", "a2 (two-halo), central c"):
        g = NS["grade"](outs[nm]); r[nm] = g
        P(f"  [{tag}|{f}] {nm}: " + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS)
          + f" | chi2 {g['chi2']:.1f}/{g['n']} p {g['p']:.2g} -> {'PASS' if g['pass_'] else 'FAIL'}")
    r["word"] = "PASSES" if r["CENTRAL"]["pass_"] else ("NOT DECIDED" if r["FAVOURABLE"]["pass_"] else "FAILS")
    P(f"  [{tag}|{f}] word {r['word']}  [{time.time() - T0:.0f} s]"); return r
# ---- K0: the harness unreplaced (LCDM L0) and form B (skipped with --null: D4 regrade only)
NULL = "--null" in sys.argv
M3_orig = NS["M3_lcdm"]; ok = True
for f in (() if NULL else FOOTS):
    NS["_cache"].clear(); r = grade_all("K0 LCDM L0", f); c2 = LFXJ["runs"][f"L0|{f}"]["CENTRAL"]["chi2"]; rel = abs(r["CENTRAL"]["chi2"] / c2 - 1)
    outs, _ = NS["corner_set"]("B", f, 3, "R6cX"); gB = NS["grade"](outs["CENTRAL"]); cB = IJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]; relB = abs(gB["chi2"] / cB - 1)
    RES["checks"][f"K0|{f}"] = dict(lcdm=r["CENTRAL"]["chi2"], lfx1=c2, rel=rel, formB=gB["chi2"], iso1=cB, relB=relB, pass_=rel <= 1e-6 and relB <= 1e-6); ok &= rel <= 1e-6 and relB <= 1e-6
    RES["runs"][f"LCDM|{f}"] = r; RES["runs"][f"formB|{f}"] = dict(CENTRAL=gB)
    P(f"K0 [{f}]: LCDM L0 CENTRAL chi2 {r['CENTRAL']['chi2']:.4f} vs LFX1 {c2:.4f} (rel {rel:.1e}); form B {gB['chi2']:.4f} vs ISO1 {cB:.4f} (rel {relB:.1e}) -> {'PASS' if rel <= 1e-6 and relB <= 1e-6 else 'FAIL'}")
# ---- rivals
MSUN, MPC, GSI, CL = 1.98847e30, 3.0856775814913673e22, 6.67430e-11, 2.99792458e8
H0s = NS["H0"] * 1e3 / MPC
def mgal_of(Ms): lm = math.log10(Ms); return Ms * (1 + 10 ** (-0.69 * lm + 6.63))
def M3_mog(Mg, alpha=8.89, mu_kpc=0.042):
    mu = mu_kpc * 1e3                                   # per Mpc
    return lambda r: Mg * (1 + alpha - alpha * (1 + mu * np.asarray(r, float)) * np.exp(-mu * np.asarray(r, float)))
def M3_eg(Mg):
    k = math.sqrt(CL * H0s * Mg * MSUN / (6 * GSI)) * MPC / MSUN   # Msun per Mpc
    return lambda r: Mg + k * np.asarray(r, float)
RIV = {"MOG": lambda Ms, z: M3_mog(mgal_of(Ms)), "EG": lambda Ms, z: M3_eg(mgal_of(Ms)), "MOGA0": lambda Ms, z: M3_mog(mgal_of(Ms), alpha=0.0)}
RIV["MOGNULL"] = lambda Ms, z: (lambda r, Mg=mgal_of(Ms): Mg * (1 + 8.89) * np.ones_like(np.asarray(r, float)))   # D4: light sees G_N (1 + alpha), no Yukawa
for name in (("MOGNULL",) if NULL else ("MOG", "EG", "MOGA0")):
    NS["M3_lcdm"] = RIV[name]
    for f in (FOOTS if name != "MOGA0" else FOOTS[:1]):
        NS["_cache"].clear(); RES["runs"][f"{name}|{f}"] = grade_all(name, f)
        if name != "MOGA0": RES["words"].setdefault(name, {})[f] = RES["runs"][f"{name}|{f}"]["word"]
NS["M3_lcdm"] = M3_orig
if NULL:
    P("WORDS G11a (D4, null potential): " + "; ".join(f"{n} {w}" for n, w in RES["words"].items()))
    json.dump(RES, open(os.path.join(HERE, "rvl1_g11a_null.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    open(os.path.join(HERE, "rvl1_g11a_null.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(0)
# MUTATE: alpha 0 = baryon point; ESD equal and chi2 moved
rr = np.geomspace(0.01, 3.0, 50); e1 = NS["esd_at"](M3_mog(1e10, alpha=0.0)); e2 = NS["esd_at"](lambda r: 1e10 * np.ones_like(np.asarray(r, float)))
f0 = FOOTS[0]; moved = abs(RES["runs"][f"MOGA0|{f0}"]["CENTRAL"]["chi2"] - RES["runs"][f"MOG|{f0}"]["CENTRAL"]["chi2"]) > 1.0
RES["checks"]["MUTATE"] = dict(point_max_rel=float(np.max(np.abs(e1 / e2 - 1))), moved=moved, pass_=float(np.max(np.abs(e1 / e2 - 1))) <= 1e-12 and moved)
P(f"MUTATE: MOG alpha 0 ESD vs point mass max rel {RES['checks']['MUTATE']['point_max_rel']:.1e}; chi2 moved {moved} -> {'PASS' if RES['checks']['MUTATE']['pass_'] else 'FAIL'}")
RES["K0_ok"] = bool(ok); RES["seconds"] = round(time.time() - T0, 1)
P("WORDS G11a: " + "; ".join(f"{n} {w}" for n, w in RES["words"].items()) + f"  (K0 {'PASS' if ok else 'FAIL'})")
json.dump(RES, open(os.path.join(HERE, "rvl1_g11a.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
open(os.path.join(HERE, "rvl1_g11a.out"), "w").write("\n".join(LOG) + "\n")
