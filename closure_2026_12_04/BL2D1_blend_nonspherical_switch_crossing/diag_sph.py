#!/usr/bin/env python3
"""BL2D1 diagnostic (DEPARTURES D3): on the SPHERE (eps = 0), where the exact solution is the same on every ray,
measure how the angular non-uniformity of J (and of Pi) grows in time, and its angular pattern: the odd-even
(checkerboard in alpha) amplitude against the smooth part. Known-answer geometry only; no deformed run.
Usage: python3 -I -B diag_sph.py ROW N  -> diag_sph_ROW_N.json"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
__file__ = os.path.join(HERE, "bl2d1.py")
exec(open(__file__).read().split('if __name__')[0])

row, N = sys.argv[1], int(sys.argv[2])
S = Sim(row, "sph", N, DOM_E)
dt = 0.1 * S.da; nmeas = int(round(T_MEAS / dt)); dt_m = T_MEAS / nmeas
tcur, step, rec, t_next = 0.0, 0, [], 0.0
near = S.near
while tcur < 0.45:
    hs = dt_m if step < nmeas else dt
    X, V = S.X, S.V
    k1x, k1v = V, S.acc(X)
    k2x, k2v = V + 0.5 * hs * k1v, S.acc(X + 0.5 * hs * k1x)
    k3x, k3v = V + 0.5 * hs * k2v, S.acc(X + 0.5 * hs * k2x)
    k4x, k4v = V + hs * k3v, S.acc(X + hs * k3x)
    S.X = X + hs / 6 * (k1x + 2 * k2x + 2 * k3x + k4x); S.V = V + hs / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
    tcur += hs; step += 1
    if tcur >= t_next - 1e-12:
        J = S.J()[near]
        dev = J - J.mean(axis=1, keepdims=True)
        sg = (-1.0) ** np.arange(J.shape[1])
        oe = np.abs((dev * sg).mean(axis=1))                       # odd-even (grid-scale) amplitude per ring
        inner = np.abs(dev[:, 2:-2]).max(); axis = max(np.abs(dev[:, :2]).max(), np.abs(dev[:, -2:]).max())
        i = int(np.argmax(np.abs(dev).max(axis=1))); j = int(np.argmax(np.abs(dev[i])))
        rec.append(dict(t=round(tcur, 5), Jmin=float(J.min()), maxdev=float(np.abs(dev).max()), oddeven=float(oe.max()),
                        dev_interior=float(inner), dev_axis_cells=float(axis), at_a=float(S.am[near][i]), at_j=j,
                        ring_profile=[float(x) for x in dev[i]]))
        print(rec[-1]["t"], f"Jmin {rec[-1]['Jmin']:.4f} maxdev {rec[-1]['maxdev']:.2e} oddeven {rec[-1]['oddeven']:.2e} "
              f"interior {inner:.2e} axis {axis:.2e} at a={rec[-1]['at_a']:.4f} j={j}", flush=True)
        t_next += 0.01
        if J.min() <= 0: break
json.dump(dict(row=row, N=N, rec=rec), open(os.path.join(HERE, f"diag_sph_{row}_{N}.json"), "w"), indent=1)
