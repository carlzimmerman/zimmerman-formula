#!/usr/bin/env python3
"""EGA1 G11a beside (FROZEN_CRITERIA.md section 4). The record's lenses are point masses, so members V and VA equal form
B exactly there (X = g_N in vacuum): the letter word is form B's (chi2 199.1 / 195.8, ISO1). This script locates where
EG's lower chi2 comes from, on RVL1's chain (KRR1 harness, ISO1 inputs, read-only):
  EG    : RVL1's M3 verbatim (K1: must reproduce RVL1's CENTRAL chi2)
  BLAWPT: form B's law on the same isolated point lens with no cold share: M3(r) = Mgal nu(G Mgal / (r^2 a0)),
          a0 = c H0 / 5.79 with the harness's H0; lens and every neighbour summed linearly, as EG is.
    nice -n 15 python3 -I -B ega1_g11a.py  -> ega1_g11a.json / .out.   Adopts nothing; footings never pooled."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection")
RV = json.load(open(os.path.join(REPO, "closure_2026_12_09", "RVL1_rival_theories_card", "rvl1_g11a.json")))
T0 = time.time(); LOG = []; RES = dict(lane="EGA1", row="G11a beside", checks={}, runs={})
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
SRC = open(os.path.join(ISO, "iso1_g11a.py")).read(); CUT = SRC.index("OLD_NB = os.path.join(")
D = {"__file__": os.path.join(ISO, "iso1_g11a.py"), "__name__": "iso1_lib"}
_a = sys.argv; sys.argv = [D["__file__"]]; exec(compile(SRC[:CUT], D["__file__"], "exec"), D); sys.argv = _a
NS = D["build"](os.path.join(ISO, "iso1_nb_iso.npz"), np.ones(181477, bool)); GROUPS, FOOTS = NS["GROUPS"], NS["FOOTS"]
P("EGA1 G11a beside: EG (K1) and form B's law on an isolated point lens, no cold, on RVL1's chain. kappa = 1/2 and 5.41 FITTED. Footings never pooled.")
def grade_all(tag, f):
    outs, _ = NS["corner_set"]("L", f, 2); r = {}
    for nm in ("UNCORRECTED", "CENTRAL", "FAVOURABLE"):
        g = NS["grade"](outs[nm]); r[nm] = g
        P(f"  [{tag}|{f}] {nm}: " + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS)
          + f" | chi2 {g['chi2']:.1f}/{g['n']} p {g['p']:.2g} -> {'PASS' if g['pass_'] else 'FAIL'}")
    r["word"] = "PASSES" if r["CENTRAL"]["pass_"] else ("NOT DECIDED" if r["FAVOURABLE"]["pass_"] else "FAILS")
    P(f"  [{tag}|{f}] word {r['word']}  [{time.time() - T0:.0f} s]"); return r
MSUN, MPC, GSI, CL = 1.98847e30, 3.0856775814913673e22, 6.67430e-11, 2.99792458e8
H0s = NS["H0"] * 1e3 / MPC; A0 = CL * H0s / 5.79
def mgal_of(Ms): lm = math.log10(Ms); return Ms * (1 + 10 ** (-0.69 * lm + 6.63))
def M3_eg(Mg):
    k = math.sqrt(CL * H0s * Mg * MSUN / (6 * GSI)) * MPC / MSUN
    return lambda r: Mg + k * np.asarray(r, float)
A0F = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; CUR = {"a0": A0}         # the record's a0 per footing (DEPARTURES D1)
def M3_blaw(Mg):
    def f(r):
        r = np.maximum(np.asarray(r, float), 1e-12); y = GSI * Mg * MSUN / (r * MPC) ** 2 / CUR["a0"]
        return Mg * (0.5 + np.sqrt(0.25 + 1.0 / y))
    return f
RIV = {"EG": lambda Ms, z: M3_eg(mgal_of(Ms)), "BLAWPT": lambda Ms, z: M3_blaw(mgal_of(Ms))}
for name in ("EG", "BLAWPT"):
    NS["M3_lcdm"] = RIV[name]
    for f in FOOTS:
        CUR["a0"] = A0F[f]; NS["_cache"].clear(); RES["runs"][f"{name}|{f}"] = grade_all(name, f)
for f in FOOTS:
    a = RES["runs"][f"EG|{f}"]["CENTRAL"]["chi2"]; b = RV["runs"][f"EG|{f}"]["CENTRAL"]["chi2"]; rel = abs(a / b - 1)
    RES["checks"][f"K1|{f}"] = dict(ega1=a, rvl1=b, rel=rel, pass_=rel <= 1e-9); P(f"K1 [{f}]: EG CENTRAL chi2 {a:.4f} vs RVL1 {b:.4f} (rel {rel:.1e}) -> {'PASS' if rel <= 1e-9 else 'FAIL'}")
RES["A0_harness_H0"] = A0; RES["A0_footing"] = A0F; RES["seconds"] = round(time.time() - T0, 1)
json.dump(RES, open(os.path.join(HERE, "ega1_g11a.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
open(os.path.join(HERE, "ega1_g11a.out"), "w").write("\n".join(LOG) + "\n")
