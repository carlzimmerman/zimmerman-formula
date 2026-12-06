#!/usr/bin/env python3
"""DR4PG4 calibration on the fresh grading skies (criteria sections 3-4), before any data run.  No data vtilde.
The task list, lines, marks, twins, second path and forecast are DR4PG3's (pg3_cal.tasks / pg3_cal.report, imported
read-only and pointed at this lane's fit files and rows); fits run here with tau, K and c frozen by stages A-C
(pg4_frozen.json), template by template in the order BLc, BLa, TP6c, TP6a, at most 2 processes.  A cell passes when every
line of DR4PG3's section 7 passes for it.  Writes pg4_cal.out / pg4_cal.json.
  caffeinate -i nice -n 17 python3 -I -B pg4_cal.py --stage fits|report [--tms BLc]
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, signal, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg4_lib as L  # noqa: E402
import pg4_run as RUN  # noqa: E402
sys.path.pop(0)
sys.path.insert(0, L.PG3)
import pg3_cal as C3  # noqa: E402  (read-only)
sys.path.pop(0)
R, Q = L.R, L.Q
ORDER = ["BLc", "BLa", "TP6c", "TP6a"]


def params(tm):
    fz = L.frozen()
    K = fz["Kstar"] if tm.startswith("TP6") else 2048
    return fz["tau"], K, fz.get("cfac", 1.0)


def my_tasks(t):
    fam, tm, rung, plant, nsk, g = t
    tau, K, c = params(tm)
    return RUN.task(f"cal_{fam}_{tm}_L{rung}_{plant or 'none'}_{nsk}", "fresh", fam, tm, rung, nsk, tau, K=K, cfac=c,
                    plant=plant, gof=g)


def load_task(t):
    d, _ = RUN.load(my_tasks(t))
    d.setdefault("it", np.zeros(len(d["A"])))
    return d


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--stage", default="fits"); ap.add_argument("--nproc", type=int, default=2)
    ap.add_argument("--tms", default="")
    a = ap.parse_args()
    signal.signal(signal.SIGTERM, RUN._term)
    os.makedirs(RUN.FITS, exist_ok=True)
    fz = L.frozen()
    cells = [c for c in ORDER if c in fz.get("cells", [])]
    tms = [t for t in (a.tms.split(",") if a.tms else cells) if t in cells]
    cfg = L.light_cfg()
    RUN.G["cfg"] = cfg; RUN.G["base"] = Q.Row(cfg)
    dU = cfg["U"]["conf"]["d"][cfg["U"]["idx"]].mean(); dV = cfg["V"]["conf"]["d"][cfg["V"]["idx"]].mean()
    RUN.G["kd"] = 0.074 / (dV - dU)
    if a.stage == "fits":
        for tm in tms:
            ts = [c for t in C3.tasks([tm]) for c in my_tasks(t)]
            for t in C3.tasks([tm]):
                RUN.row_of(t[1], *params(t[1]))
            print(f"{tm}: {len(ts)} fit chunks", flush=True)
            cpu, wall, peak = RUN.first_then_rest(ts, a.nproc)
            print(f"{tm}: fits done: cpu {cpu:.0f} s, wall {wall:.0f} s, peak resident {peak:.2f} GB", flush=True)
            json.dump(dict(cpu=cpu, wall=wall, peak=peak), open(os.path.join(L.WORK, f"cal_{tm}_compute.json"), "w"))
        return
    # report: DR4PG3's report on this lane's fits
    C3.load_task = load_task
    C3.G["rows"] = {tm: RUN.row_of(tm, *params(tm)) for tm in tms}
    R.TAU = fz["tau"]
    C3.lines.clear()
    C3.out("DR4PG4 calibration on the fresh grading skies (no data vtilde). tau = %g, K* = %s, c = %g. " %
           (fz["tau"], fz.get("Kstar"), fz.get("cfac", 1.0)) + L.HDR)
    C3.out(f"cells calibrated: {tms}; U+V row {RUN.G['base'].n:,d} pairs; twin (c) k_d = {RUN.G['kd']:.4e} per pc")
    Rr = C3.report(tms)
    cellres = {}
    for tm in tms:
        f = [x for x in Rr["fails"] if x.endswith(" " + tm)]
        cellres[tm] = dict(pass_=not f, fails=f)
    for tm in ORDER:
        if tm not in tms:
            cellres[tm] = dict(pass_=False, fails=["not calibrated (frozen stages A-C)"])
    Rr["cells"] = cellres
    C3.out("")
    for tm in ORDER:
        C3.out(f"CELL {tm}: {'ALL MOCK-SKY LINES PASS' if cellres[tm]['pass_'] else 'FAIL: ' + ', '.join(cellres[tm]['fails'])}")
    C3.out(L.HDR)
    json.dump(Rr, open(os.path.join(L.HERE, "pg4_cal.json"), "w"), indent=1, default=L.jdump)
    open(os.path.join(L.HERE, "pg4_cal.out"), "w").write("\n".join(C3.lines) + "\n")


if __name__ == "__main__":
    main()
