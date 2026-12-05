#!/usr/bin/env python3
"""DR4PG3 smoke test (criteria order): one Newton sky (NR 0) and one companion sky (C 0), template TP6c, headline LC with
goodness of fit, rung L2, and the second path; timings.  Run before the calibration; no code change after it (or a
departure).  Mock skies only.
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg3_lib as R  # noqa: E402
import pg3_second as S2  # noqa: E402
sys.path.pop(0)
lines = []


def out(s=""):
    print(s, flush=True); lines.append(s)


def main():
    out("DR4PG3 smoke test (mock skies only). " + R.HDR)
    smp, cfg, edges = R.setup()
    base = R.Q.Row(cfg)
    row = R.Row3(cfg, "TP6c", base=base)
    tb = S2.Tabs(row, R.X0, R.DX, R.NG, R.NB, R.EPS, R.HK)
    for fam in ("NR", "C"):
        vt, rb = {}, {}
        for t in R.TAGS:
            V, C, B = R.load_family(t, fam)
            vt[t] = V[0].astype(np.float64); rb[t] = B[0]
        x = row.x_of(vt, cfg); bins = row.sel_of(rb, cfg)
        for rung in ("LC", 2):
            t0 = time.time()
            r = R.fit(row, x, bins, rung)
            dt = time.time() - t0
            g = R.gof(row, x, r)
            out(f"  {fam} sky 0, TP6c, L{rung}: A {r['A']:+.4f} +- {r['sA']:.4f}, f {r['f']:.3f}, converged {r['conv']} in {r['it']} "
                f"iterations, outside grid {r['outside']}, GOF p {g['p']:.3f}"
                + (f", companion share {r['comp_frac']:.3f}" if rung == "LC" else "") + f"; {dt:.1f} s")
        t0 = time.time()
        s = S2.second_fit(row, x, bins, tb)
        out(f"  {fam} sky 0, TP6c, second path: A {s['A']:+.4f} +- {s['sA']:.4f}, f {s['f']:.3f}, converged {s['conv']} "
            f"({s['nit']} iterations); {time.time() - t0:.1f} s")
    out(R.HDR)
    open(os.path.join(R.HERE, "pg3_smoke.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
