#!/usr/bin/env python3
"""NWT12R blind step 2: LIP1's own code, run from a copy in memory with ONLY the stellar-mass shift changed
(lip1.py line 97, lmG = ...). The lens population is lip1.py's own, cached by blind_scale.py in blind_pop.npz.
nice -n 10 python3 -I -B blind_ratio.py -> blind_ratio.out / blind_ratio.json"""
import os, io, sys, json, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
F = os.path.join(REPO, "closure_2026_12_16/LIP1_li_isolated_profile_test/lip1.py"); src = open(F).read()
pop0 = src.index("d = fits.open(GRP"); j = src.index("MODELS = {}"); k = src.index("def stack(")
n0 = dict(__file__=F, __name__="lib"); sys.argv = [F]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:pop0], F, "exec"), n0)
pop = np.load(os.path.join(HERE, "blind_pop.npz")); lm, qu = pop["lm"], pop["qu"]
n0.update(w_eq=np.ones(len(lm)))
exec(compile(src[k:j], F, "exec"), n0)
OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
LX = np.arange(9.55, 11.7, .3)
gm = np.interp(lm, LX, [.130, .067, .025, -.004, -.024, -.022, -.065, -.143])   # GKV - DESI medians by DESI mass, veto lenses
gas = lambda s: np.log10(10 ** (lm + s) + 10 ** lm * 10 ** (-.69 * lm + 6.63))   # EMR1 rule: gas held at the catalogued value
b0 = np.log10(10 ** lm * (1 + 10 ** (-.69 * lm + 6.63))); E = np.where(qu, .15, 0.)
def cases(f):
    ups = {"canonical": .086, "alt": .057}[f]                                    # log10(form B's SPARC M/L 0.61 / 0.57 over 0.5)
    return {
     "LIP1 as run (+0.095, early +0.15)": b0 + .095 + E,
     "A GAMA scale + IMF: -0.010, early +0.15": b0 - .010 + E,
     "A1 by type: Q +0.017+0.15, SF -0.048": b0 + np.where(qu, .167, -.048),
     "A2 by DESI mass, early +0.15": b0 + gm + E,
     "A3 as A, gas held fixed": gas(-.010 + E),
     "B via KiDS: -0.158+0.095, early +0.15": b0 - .063 + E,
     "C SPARC scale (M24): Q -0.112+0.146, SF -0.206": b0 + np.where(qu, .034, -.206),
     "C1 as C, discs at form B's own M/L": b0 + np.where(qu, .034, -.206 + ups),
     "D GAMA scale, no IMF: -0.010": b0 - .010,
     "E DESI column as is": b0,
     "F FastSpecFit's own h=0.7 mass +0.310": b0 + .310}
for f in n0["FOOTS"]:
    P(f"\n[{f}] G1M D-ABS | D-SHAPE | p ABS/SHAPE | word under LIP1's frozen rule"); RES[f] = {}
    for nm, l in cases(f).items():
        n0["lmG"] = l; r = n0["full"](n0["stack"](f, "c", n0["w_eq"]), n0["D1"], n0["C1"]); a = r["ABS"]["G1M"]; s = r["SHAPE"]["G1M"]
        P(f"  {nm:47s} {a['A']:.3f}+-{a['sigma']:.3f} | {s['A']:.3f}+-{s['sigma']:.3f} | {r['ABS_p']:.2g}/{r['SHAPE_p']:.2g} | {r['word']}")
        P("      ABS " + " ".join(f"{g} {x['A']:.2f}({x['nsig']:+.1f})" for g, x in r["ABS"].items()) + "  SHAPE " + " ".join(f"{g} {x['A']:.2f}({x['nsig']:+.1f})" for g, x in r["SHAPE"].items()))
        RES[f][nm] = r
json.dump(RES, open(os.path.join(HERE, "blind_ratio.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
open(os.path.join(HERE, "blind_ratio.out"), "w").write("\n".join(OUT) + "\n")
