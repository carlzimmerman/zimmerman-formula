#!/usr/bin/env python3
"""ICG1 amendment A6 (reported check, not in the frozen union): chi2(i) profile with the kinematic centre fixed at Oh 2015's
(= LITTLE THINGS optical/HI centre), PA and Vsys free, multi-start; plus the same block bootstrap (100 draws). For every
velocity field. No law here.   OMP_NUM_THREADS=1 python3 -I -B icg1_fixc.py -> icg1_fixc.json / .out
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.argv = sys.argv[:1]
import numpy as np
import icg1 as I, icg1_tr as T

OUT = []; T0 = time.time()
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

def main():
    res = {}
    for nm in ("GH", "NA", "LGLBS"):
        v, ev, ok = I.lglbs_vf() if nm == "LGLBS" else I.pick_vf(nm)
        ppb = 1.1331 * 30.0 ** 2 / 36.0 if nm == "LGLBS" else T.PPB
        sel, edges, wfix, fill = I.setup(v, ev, ok, I.REF)
        tr = T.TR(I.VF["ex"][sel], I.VF["ny"][sel], v[sel], ev[sel], edges, wfix, 5.0); tr.ppb = ppb
        g0 = dict(I.REF)
        _, Vp, *_ = tr.solve(g0, T.OH_VSYS, return_all=True)
        if np.median(Vp) < 0: g0["pa"] += 180.0
        g, vs, chi = I.calibrate(tr, g0, T.OH_VSYS, ("pa", "vsys", "inc"))
        grid = np.arange(10.0, 80.01, 1.0)
        prof = I.profile_i(tr, g, vs, grid, free=("pa", "vsys"), ref=(g0, T.OH_VSYS))
        lo, hi, ib, d = I.interval(prof)
        rng = np.random.default_rng(7)
        yy, xx = np.mgrid[0:I.VF["vg"].shape[0], 0:I.VF["vg"].shape[1]]
        bid = ((yy // 10) * 1000 + xx // 10)[sel]; ub, inv = np.unique(bid, return_inverse=True)
        gb0 = dict(prof[int(np.argmin([p[1] for p in prof]))][2]); vb0 = prof[int(np.argmin([p[1] for p in prof]))][3]
        boot = []
        for n in range(50):
            mult = np.bincount(rng.integers(0, len(ub), len(ub)), minlength=len(ub))[inv].astype(float)
            tb = T.TR(tr.ex, tr.ny, tr.v, tr.ev, tr.edges, tr.wfix, tr.sig_nc, mult=mult); tb.ppb = ppb
            best = None
            for st in (gb0, dict(gb0, inc=25.0), dict(gb0, inc=60.0)):
                gb, vb, cb = tb.fit(st, vb0, free=("pa", "vsys", "inc"))
                if best is None or cb < best[1]: best = (gb["inc"], cb)
            boot.append(best[0])
        boot = np.array(boot)
        res[nm] = dict(best=ib, lo2=lo, hi2=hi, dchi=d.tolist(), i=[p[0] for p in prof], pa=[p[2]["pa"] for p in prof],
                       boot=boot.tolist(), b2_5=float(np.percentile(boot, 2.5)), b97_5=float(np.percentile(boot, 97.5)), sig_nc=tr.sig_nc)
        P(f"[{nm:5s}] centre fixed (Oh): best i {ib:.0f} (PA {prof[int(np.argmin([p[1] for p in prof]))][2]['pa']:.1f}), 2-sigma {lo:.0f}-{hi:.0f}; "
          f"Delta chi2 at 18/20/25/30: {d[8]:.1f}/{d[10]:.1f}/{d[15]:.1f}/{d[20]:.1f}; bootstrap 95 % {res[nm]['b2_5']:.1f}-{res[nm]['b97_5']:.1f}  ({time.time()-T0:.0f} s)")
    json.dump(res, open(os.path.join(T.HERE, "icg1_fixc.json"), "w"), indent=1, default=float)
    open(os.path.join(T.HERE, "icg1_fixc.out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    main()
