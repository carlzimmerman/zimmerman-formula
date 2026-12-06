#!/usr/bin/env python3
"""DR4PG6 known answer (criteria section 1): DR4PG4's BLc calibration re-run from the copied code (pg4_cal, c = 0.75,
2,048-sky tables, DR4PG4's fresh skies copied into work/skies) plus DR4PG4's TC_BLa fits; every fitted A and sigma_A must
equal DR4PG4's fit files exactly, and the report must reproduce DR4PG4's BLc lines.  Mock skies only.
  caffeinate -i nice -n 17 python3 -I -B pg6_known.py --step fits|check
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, glob, json, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg6_guard as GD  # noqa: E402
import pg4_lib as L  # noqa: E402
import pg4_run as RUN  # noqa: E402
import pg4_cal as C4  # noqa: E402
sys.path.pop(0)
PG4FITS = os.path.join(L.ROOT, "closure_2026_12_05", "DR4PG4_per_pair_gamma_with_faults_fixed", "work", "fits")


def tasks():
    ts = [c for t in C4.C3.tasks(["BLc"]) for c in C4.my_tasks(t)]
    ts += C4.my_tasks(("TC_BLa", "BLa", "LC", None, 60, False))
    return ts


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--step", required=True)
    a = ap.parse_args()
    cfg = L.light_cfg(); RUN.G["cfg"] = cfg; RUN.G["base"] = L.Q.Row(cfg)
    dU = cfg["U"]["conf"]["d"][cfg["U"]["idx"]].mean(); dV = cfg["V"]["conf"]["d"][cfg["V"]["idx"]].mean()
    RUN.G["kd"] = 0.074 / (dV - dU)
    os.makedirs(RUN.FITS, exist_ok=True)
    ts = tasks()
    if a.step == "fits":
        for tm in ("BLc", "BLa"):
            RUN.row_of(tm, *C4.params(tm))
        n = GD.install(RUN)
        cpu, wall, peak = RUN.first_then_rest(ts, n)
        print(f"known-answer fits: cpu {cpu:.0f} s, wall {wall:.0f} s, peak {peak:.2f} GB, {n} processes", flush=True)
        json.dump(dict(cpu=cpu, wall=wall, peak=peak, nproc=n), open(os.path.join(L.WORK, "known_compute.json"), "w"))
        return
    worst = 0.0; nfile = 0
    for t in ts:
        f = os.path.basename(RUN.fname(t))
        a1, a2 = np.load(os.path.join(RUN.FITS, f)), np.load(os.path.join(PG4FITS, f))
        for k in ("A", "sA", "f"):
            if len(a1[k]) or len(a2[k]):
                worst = max(worst, float(np.max(np.abs(a1[k] - a2[k]))))
        nfile += 1
    twin = {}
    for tm in ("BLc", "BLa"):
        d = C4.load_task(("TC_" + tm, tm, "LC", None, 60, False))
        twin[tm] = dict(mean=float(np.mean(d["A"])), sbar=float(np.mean(d["sA"])),
                        bias=float((np.mean(d["A"]) - 1) / np.mean(d["sA"])))
    lines = [f"DR4PG6 known answer: {nfile} fit chunks re-run from the copied code vs DR4PG4's files: max |difference| in A, "
             f"sigma_A, f = {worst:.3g} ({'PASS' if worst == 0.0 else 'FAIL'}); DR4PG4's scaled shift on TC skies: BLc "
             f"{twin['BLc']['bias']:+.3f}, BLa {twin['BLa']['bias']:+.3f} sigma-bar. " + L.HDR]
    print("\n".join(lines), flush=True)
    open(os.path.join(L.HERE, "pg6_known.out"), "w").write("\n".join(lines) + "\n")
    json.dump(dict(nfile=nfile, worst=worst, pass_=worst == 0.0, twin_TC=twin), open(os.path.join(L.HERE, "pg6_known.json"), "w"))


if __name__ == "__main__":
    main()
