#!/usr/bin/env python3
"""DR4PG5 information line (criteria section 2, last item; gates nothing): BLc's Newton-sky lines K2 (coverage of 0 by
A-hat +- sigma_A) and K3 (SD(A-hat) / sigma_CR(L2)) with BLc node tables from 16,384 node skies, on DR4PG4's fresh NR
skies 0-199 (copied read-only into work/skies), at DR4PG4's frozen tau = 0.001 and c = 0.75; beside DR4PG4's values with
the 2,048-sky tables (K2 0.605, K3 1.313).  Mock skies only.
  caffeinate -i nice -n 17 python3 -I -B pg5_blc_info.py
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg5_stage1 as S  # noqa: E402
sys.path.pop(0)
L, RUN, Q = S.L, S.RUN, S.Q


def main():
    t0 = time.time()
    S.TM = "BLc"; S.NODES = L.NODES["BLc"]; S.HIST = os.path.join(L.WORK, "hist_BLc"); S.NGROUP = 4
    cfg = L.light_cfg(); RUN.G["cfg"] = cfg; RUN.G["base"] = Q.Row(cfg)
    os.makedirs(RUN.FITS, exist_ok=True)
    S.step_hist()
    S.build(16384)
    fz = L.frozen()
    row = RUN.row_of("BLc", fz["tau"], 16384, fz["cfac"])
    ts = RUN.task("INFO_BLc_NR_K16384", "fresh", "NR", "BLc", "LC", 200, fz["tau"], K=16384, cfac=fz["cfac"])
    RUN.guarded = S.guard_factory(S.nproc_now())
    cpu, wall, peak = RUN.first_then_rest(ts, S.nproc_now())
    d, _ = RUN.load(ts)
    L.R.TAU = fz["tau"]
    bound = L.bound_l2(row)
    A, sA = d["A"], d["sA"]
    cover = float(np.mean(np.abs(A) <= sA)); sd = float(np.std(A, ddof=1)); sbar = float(np.mean(sA))
    k3 = sd / bound
    lines = ["DR4PG5 information: BLc Newton-sky lines with 16,384-sky node tables (DR4PG4's fresh NR skies 0-199; gates "
             "nothing). " + L.HDR,
             f"  mean A {np.mean(A):+.4f} ({np.mean(A) / sbar:+.3f} sigma-bar), SD {sd:.4f}, sigma-bar {sbar:.4f}, SD / sigma-bar "
             f"{sd / sbar:.3f}",
             f"  K2 coverage of 0: {cover:.3f} (band 0.63-0.73; DR4PG4 with 2,048-sky tables: 0.605)",
             f"  K3 SD / sigma_CR(L2): {k3:.3f} (bound {bound:.4f}; within 25 % passes; DR4PG4: 1.313, bound 0.0361)",
             f"  fits cpu {cpu:.0f} s, wall {wall:.0f} s, peak resident {peak:.2f} GB; whole step wall {time.time() - t0:.0f} s. " + L.HDR]
    print("\n".join(lines), flush=True)
    open(os.path.join(L.HERE, "pg5_blc_info.out"), "w").write("\n".join(lines) + "\n")
    json.dump(dict(cover=cover, sd=sd, sbar=sbar, bound=bound, k3=k3, mean=float(np.mean(A)), cpu=cpu, wall=wall, peak=peak),
              open(os.path.join(L.HERE, "pg5_blc_info.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
