#!/usr/bin/env python3
"""MGR1 power (information, after the results): what takes gate G12's power away, checked first against LFL1's own table of required errors, and how small the common error of a curve must be for the gate to be able to fail.
  python3 -B mgr1_power.py        needs only files of the repository; no measured speed enters except through the error bars. kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import json, os, sys, time
from multiprocessing import get_context
import numpy as np
import mgr1_core as C
S, H, LF, FT = C.S, C.H, C.LF, C.FT; cu = json.load(open(os.path.join(C.HERE, "mgr1_sb1_repaired_mwb1.json")))["curve"]; R, SG = np.array(cu["R"]), np.array(cu["sigma_stat"]); OU = np.array([r["R"] for r in json.load(open(C.P("closure_2026_11_25", "SB1_self_built_dr4_curve", "ou24_table1.json")))["rows"]])      # LFL1's 37 radii
def D(a):                                        # Delta with halo i as the noise-free truth; err: a flat fraction, or None = the gate's own bars
    f, i, err, nf, grid = a; r, r0 = (OU, 8.122) if grid == "LFL1" else (R, 8.178); V = H.curve(str(i), f, r * 8.122 / r0)[100]; s = SG if err is None else err * V
    return LF.one(S, H, dict(R0_kpc=r0, curve=dict(R=r.tolist(), V=V.tolist(), sigma_stat=np.asarray(s).tolist(), norm_frac=nf)), f, r0, lite=True)["delta"]
if __name__ == "__main__":
    t0 = time.time(); LOG, O = [], {}
    def say(s): print(s, flush=True); LOG.append(s)
    FS = np.geomspace(.20, 1e-4, 40); TAB = {("canonical", 1): .0234, ("canonical", 2): .0421, ("canonical", 3): .0755, ("alt", 0): .0285, ("alt", 1): .0131, ("alt", 3): .0088}      # LFL1 RESULT section 3: the first error on this falling grid at which Delta reaches -9
    K = {k: int(np.argmin(np.abs(FS - e))) for k, e in TAB.items()}; NF, PB = (0., .005, .01, .015, .02, .03), (.01, .015, .02, .025, .03)
    assert len(OU) == 37; J = [(("tab", k, j), (*k, float(FS[K[k] - j]), 0., "LFL1")) for k in TAB for j in (0, 1)] + [(("nf", f, i, nf), (f, i, None, nf, "gate")) for f in FT for i in range(4) for nf in NF] + [(("pb", f, i, p, nf), (f, i, p, nf, "gate")) for f in FT for i in range(4) for p in PB for nf in (.01, .02, .03)]
    with get_context("fork").Pool(4) as p: V = dict(zip([a for a, _ in J], p.map(D, [c for _, c in J], chunksize=4)))
    say("MGR1 power. Information; adopts nothing. Delta with a predicted halo as the noise-free truth; the gate can fail form B at -9 or below."); ok = True
    for k, e in TAB.items(): v, w = V["tab", k, 0], V["tab", k, 1]; g = v <= -9 < w and abs(FS[K[k]] - e) < 6e-5; ok &= g; O[f"LFL1 table {k[0]} halo {LF.MASSES[k[1]] / 1e12:.2f}e12"] = [e, v, w]; say(f"  check, LFL1's table [{k[0]}] halo {LF.MASSES[k[1]] / 1e12:.2f}e12: {v:+.2f} at its {100 * e:.2f} % per point, {w:+.2f} one step coarser ({100 * FS[K[k] - 1]:.2f} %): {'PASS' if g else 'FAIL'}")
    say("  the gate's own bars per bin, with a common error of the whole curve of 0 / 0.5 / 1 / 1.5 / 2 / 3 % (the gate: 3 %):")
    for f in FT:
        for i in range(4): x = [V["nf", f, i, nf] for nf in NF]; O[f"common error {f} {i}"] = x; say(f"    [{f}] halo {LF.MASSES[i] / 1e12:.2f}e12: " + " / ".join(f"{v:+.1f}" for v in x))
    say("  what a better curve would need: lowest Delta of the four halos for a flat error per bin of 1 / 1.5 / 2 / 2.5 / 3 % (same 39 radii):")
    for f in FT:
        for nf in (.01, .02, .03): x = [min(V["pb", f, i, p, nf] for i in range(4)) for p in PB]; O[f"needed {f} common {nf}"] = x; say(f"    [{f}] common error {100 * nf:g} %: " + " / ".join(f"{v:+.1f}" for v in x))
    say(f"{'check PASS' if ok else 'check FAIL'}; {time.time() - t0:.0f} s"); json.dump(O, open(os.path.join(C.HERE, "mgr1_power.json"), "w"), indent=1); open(os.path.join(C.HERE, "mgr1_power.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(0 if ok else 1)
