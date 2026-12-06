#!/usr/bin/env python3
"""DR4PG6 stage D: calibration on this lane's fresh grading skies (criteria section 3), before any data run.  No data vtilde.
DR4PG4's task list, lines, marks, twins, second path and forecast (pg3_cal.tasks / pg3_cal.report, imported read-only),
pointed at this lane's fits: planted companion densities, 16,384-sky tables, and every reported error multiplied by the
cell's frozen factor lambda (stage C).  Writes pg6_cal_<cell>.out / .json.
  caffeinate -i nice -n 17 python3 -I -B pg6_cal.py --stage fits|report --tms BLc
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, signal
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg6_run as RN  # noqa: E402
import pg6_lib as G6  # noqa: E402
sys.path.pop(0)
L, Q, R = G6.L, G6.Q, G6.R
sys.path.insert(0, L.PG3)
import pg3_cal as C3  # noqa: E402  (read-only)
sys.path.pop(0)
TAG = 16384


def lam(tm):
    return json.load(open(os.path.join(L.HERE, "pg6_stageC.json")))[tm]["lam"]


def my_tasks(t):
    fam, tm, rung, plant, nsk, g = t
    return RN.task6(f"D_{fam}_{tm}_L{rung}_{plant or 'none'}_{nsk}", "fresh", "G6" + fam, tm, rung, nsk, TAG, plant=plant, gof=g)


def load_task(t):
    d, _ = RN.load6(my_tasks(t))
    d["sA"] = d["sA"] * lam(t[1])
    d.setdefault("it", np.zeros(len(d["A"])))
    for k in ("p", "cfrac", "outside"):
        d.setdefault(k, np.zeros(0))
    return d


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--stage", default="fits"); ap.add_argument("--tms", default="BLc")
    a = ap.parse_args()
    signal.signal(signal.SIGTERM, RN._term)
    os.makedirs(RN.FITS, exist_ok=True)
    cfg = L.light_cfg()
    RN.RUN.G["cfg"] = cfg; RN.RUN.G["base"] = Q.Row(cfg)
    dU = cfg["U"]["conf"]["d"][cfg["U"]["idx"]].mean(); dV = cfg["V"]["conf"]["d"][cfg["V"]["idx"]].mean()
    RN.RUN.G["kd"] = 0.074 / (dV - dU)
    tms = a.tms.split(",")
    if a.stage == "fits":
        for tm in tms:
            ts = [c for t in C3.tasks([tm]) for c in my_tasks(t)]
            comp = RN.run_fits(ts)
            print(f"{tm}: stage D fits: {comp}", flush=True)
            json.dump(comp, open(os.path.join(L.WORK, f"cal6_{tm}_compute.json"), "w"))
        return
    C3.load_task = load_task
    C3.G["rows"] = {tm: RN.row6(tm, TAG) for tm in tms}
    R.TAU = G6.TAU
    C3.lines.clear()
    C3.out(f"DR4PG6 stage D calibration on fresh grading skies (no data vtilde): planted companion densities, {TAG:,d}-sky "
           f"tables, errors x lambda ({', '.join(f'{tm} {lam(tm):.4f}' for tm in tms)}). " + L.HDR)
    Rr = C3.report(tms)
    cells = {}
    for tm in tms:
        f = [x for x in Rr["fails"] if x.endswith(" " + tm)]
        cells[tm] = dict(pass_=not f, fails=f)
        C3.out(f"CELL {tm}: {'ALL STAGE-D LINES PASS' if not f else 'FAIL: ' + ', '.join(f)}")
    Rr["cells"] = cells
    C3.out(L.HDR)
    tag = "_".join(tms)
    json.dump(Rr, open(os.path.join(L.HERE, f"pg6_cal_{tag}.json"), "w"), indent=1, default=L.jdump)
    open(os.path.join(L.HERE, f"pg6_cal_{tag}.out"), "w").write("\n".join(C3.lines) + "\n")


if __name__ == "__main__":
    main()
