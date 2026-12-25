#!/usr/bin/env python3
"""WBM15, gate G4: do the bends foretell the change of motion between DR3 and DR4?   python3 -B wbm15_g4.py   -> wbm15_g4.out
Foretold: a straight path fitted to the visits DR3 had (to 28 May 2017) minus one fitted to all, for a path with the found bend and nothing else.
Measured: WBJ4's DR3 minus DR4 motion, frame corrected. Null: the foretold change turned by 90 degrees."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "closure_2026_12_23", "WBJ4_hidden_share_from_motion_changes")]
from wbm15_count import *
import wbj4 as C4
from wbm15_geo import design, solve
END = (2457901.5 - 2451545.0) / 365.25 - 17.5                       # 28 May 2017, years from 2017.5
RAW = {"U_raw|" + k: Z["U_main|" + k] for k in C4.W.COLS}; p = C4.pairs("U", RAW); ok = p["ok"]; K = W.level(F, F["bin"], F["used"]); idx = np.full(len(ok), -1); idx[ok] = np.arange(ok.sum()); D1 = K["D1"]; low = F["low"] / K["kD1"][F["bin"]]
R = []
for j, n in enumerate("12"):
    dv, cv = p["own"][n]
    for i in np.flatnonzero(ok & (at[:, j] >= 0)):
        s = at[i, j]
        if not D1[s] > 9: continue
        a, b = G["off"][s], G["off"][s + 1]; t, th, fw, sg = (G[k][a:b] for k in ("t", "th", "fw", "s")); A = design(t, th, fw); sg = np.hypot(sg, F["x"][s]); m = t < END
        if m.sum() < 12: continue
        y = A[:, 5] * F["ga"][s] + A[:, 6] * F["gd"][s]; d = solve(A[m][:, :5], sg[m])[0][2:4] @ y[m] - solve(A[:, :5], sg)[0][2:4] @ y; q = idx[i]; R.append([D1[s], low[s], *d, *dv[q], cv[q][0, 0], cv[q][1, 1], i, j])
R = np.array(R)


def slope(m, turn=False, n=2000):
    f, y, c = R[m][:, 2:4], R[m][:, 4:6], np.sqrt((R[m][:, 6] + R[m][:, 7]) / 2); f = np.stack([-f[:, 1], f[:, 0]], 1) if turn else f; w = 1 / (c ** 2 + .01 * (f ** 2).sum(1)); a, b = w * (f * y).sum(1), w * (f * f).sum(1); g = np.random.default_rng(1).integers(0, len(a), (n, len(a))); return a.sum() / b.sum(), (a[g].sum(1) / b[g].sum(1)).std(), len(a)


if __name__ == "__main__":
    np.save(os.path.join(O, "g4.npy"), R); hit, firm = R[:, 0] > LINE, R[:, 1] > 9.21
    for lab, m in (("firm stars, D over 13.8 (the gate)", hit & firm), ("not firm, D over 13.8", hit & ~firm), ("D 9 to 13.8, mostly chance", ~hit), ("firm, D 13.8 to 20", hit & firm & (R[:, 0] < 20)), ("firm, D over 20", hit & firm & (R[:, 0] > 20))):
        a, b = slope(m), slope(m, True); print("%-36s stars %3d: slope %.2f +- %.2f (1 = real bends); turned by 90 degrees %.2f +- %.2f" % (lab, a[2], a[0], a[1], b[0], b[1]))
    a = slope(hit & firm); print("G4", "PASS" if abs(a[0] - 1) <= .25 else "FAIL")
