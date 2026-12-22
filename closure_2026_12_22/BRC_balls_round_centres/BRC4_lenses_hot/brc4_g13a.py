#!/usr/bin/env python3
"""BRC4 row G13a (outer cluster shear, to 2 R200): ZN4's G-OUT-M3 through HSX3's loader (read only, as NWT31R's rg13a.py), with BRC4's own round systems put in for every cluster. |Z| <= 2 in both h cells at f* 0.034.
    nice -n 10 python3 -W ignore -B brc4_g13a.py ARM ...   ARM = <edge>_<concentration>_<law>, law = none | both<sigma> | T2o<sigma> | T1o | lawalone | x10both<sigma>   -> cache/g13a_ARM.json
    ... report -> brc4_g13a.out, .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); H3 = os.path.join(HERE, "..", "..", "..", "closure_2026_12_21", "HSX_healthy_screen_model_a", "HSX3_own_cold_field", "hsx3_g13a.py")
WORK = "--worker" in sys.argv; ARMS = [] if WORK else sys.argv[1:]; CJ_ = os.path.join(HERE, "cache"); os.makedirs(CJ_, exist_ok=True); sys.argv = sys.argv[:1] + (["--worker"] if WORK else [])          # the harness starts this file again as its worker and must see the word
if ARMS != ["report"]:
    h3 = open(H3).read(); exec(compile(h3[h3.index("import json, math, os, sys, time"):h3.index("INJ = r'''")], H3, "exec"), globals())
    if WORK: sys.exit("worker: the harness should have taken over")
    INJ = r'''    import sys as _s
    if _LFX1["here"] not in _s.path: _s.path.insert(0, _LFX1["here"])
    import brc4_lib as _B
    cold = _B.cluster(np.asarray(RM, float), np.asarray(pp["Mb"], float), M200, c, R200, z, foot, _LFX1["arm"])
'''
    def xfile(cfg):
        d = NS["DEF"] % dict(cfg=cfg); assert d.count(ANCHOR) == 1, "anchor"; d = d.replace(ANCHOR, INJ); return NS["GAS5"] + f"sub({NS['GC']!r}, {d!r} + {NS['GC']!r})\nsub({NS['OLD_CALL']!r}, {NS['NEW_CALL']!r})\n"
    exec(compile(h3[h3.index("def cellsf(R, foot):"):h3.index("def job(name, fs")], H3, "exec"), globals()); FG = NS["FG"]
    for nm in ARMS:
        f = os.path.join(CJ_, "g13a_" + nm + ".json")
        if os.path.exists(f): continue
        t = time.time(); cfg = dict(mode="lcdm", conc="D", hse=1.0, rt="2R200", mult=1.0, fgas=[FG["intercept"], FG["slope"]], a0=A0, arm=nm, here=HERE)
        R = NS["run"]("0.034", "fs", xfile(cfg), NS["SH"]); O = {ft: {h: cellsf(R, ft)[h]["G-OUT-M3"]["Z"] for h in HH} for ft in FEET2}; json.dump(O, open(f, "w"), default=float); print(nm, {k: {h: round(z, 3) for h, z in v.items()} for k, v in O.items()}, f"{time.time() - t:.0f} s", flush=True)
else:
    import glob; T = ["BRC4 row G13a: Z in the two h cells, line |Z| <= 2 in both. Name = edge of the halo, concentration, law and sigma (x10: T2 lets go at X = 10, added after the freeze). Halos answer by the formula of the other rows. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED"]; R = {}; bad = []
    for p in sorted(glob.glob(os.path.join(CJ_, "g13a_*.json"))):
        n = os.path.basename(p)[5:-5]; O = json.load(open(p)); R[n] = O; T.append(f"{n:24s} " + "   ".join(f"{ft}: " + ", ".join(f"{z:+.3f}" for z in O[ft].values()) + (" ok" if all(abs(z) <= 2 for z in O[ft].values()) else " FAILS") for ft in O))
    KN = dict(canonical=(4.759, 4.260), alt=(3.987, 3.510)); d = max(abs(a - b) for ft in KN for a, b in zip(R["cut_1_lawalone"][ft].values(), KN[ft])); T.append(f"{'PASS' if d < .02 else 'FAIL'} control, the law alone against the record's +4.759, +4.260 / +3.987, +3.510: worst {d:.3f}"); print("\n".join(T)); open(os.path.join(HERE, "brc4_g13a.out"), "w").write("\n".join(T) + "\n"); json.dump(R, open(os.path.join(HERE, "brc4_g13a.json"), "w"), indent=0); sys.exit(0 if d < .02 else 1)
