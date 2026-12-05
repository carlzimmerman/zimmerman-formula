#!/usr/bin/env python3
"""SHK1 INFORMATION (DEPARTURES D4), not graded: the 1-D spherical problem to 2 t_end (shock arrival at the vacuum
edge). One (row, closure, dr) per call, appends to info_long.jsonl:  python3 -I -B info_long.py ROW CL DR
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shk_core as S
from ka import ROWS, sph_solver
from run1d import diag


def main(row, cl, dr):
    kind, b, tb, Th, tend = ROWS[row]
    s = sph_solver(kind, b, cl, dr)
    P, v, _ = s.prim(); s0 = float(np.max(np.abs(v) + s.E.c(P)))
    ser = []
    for T in np.round(np.arange(0.005, 2 * tend + 1e-12, 0.005), 10):
        ok = s.advance_to(T)
        d, P, v, a = diag(s)
        sh = S.shocks(s.rc, v, P, d["front"], 1.6)
        L = max(sh, key=lambda x: x["dv"]) if sh else None
        ser.append([round(s.t, 4), round(d["front"], 5), round(L["r"], 5) if L else None, round(L["dv"], 4) if L else None,
                    round(d["charged_speed"], 4), d["transitions"], round(d["C"], 3), round(d["C_label"], 4), d["finite"]])
        if not ok or not d["finite"]: break
    o = dict(row=row, cl=cl, dr=dr, s0=s0, t_end2=2 * tend, minPi=s.minPi_seen, maxPi=float(s.Pi.max()),
             max_speed=max(x[4] for x in ser), max_tr=max(x[5] for x in ser), finite=all(x[8] for x in ser), series=ser)
    with open(os.path.join(HERE, "info_long.jsonl"), "a") as fh: fh.write(json.dumps(o) + "\n")
    print(json.dumps({k: o[k] for k in o if k != "series"}), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]))
