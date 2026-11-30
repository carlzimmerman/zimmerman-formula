"""LSB1 KA4 rerun (AMENDMENTS D2): the variational identity dE/dY_i = -(H_i s_i^2/2) R_i, checked (a) node by node at
200 random interior nodes with a single-node central difference, and (b) along random directions with a Richardson-
extrapolated central difference. The in-run KA4 of lsb1_run.py used one coarse step (e = 1e-2) along a random direction;
its FAIL stays on record. A first version of this file shifted Y by 1 + 0.01 sin(3 ln s), which leaves nodes
where R ~ 0 and the relative test meaningless (node max rel 8.4 / 2.2, directions 3.5e-7 / 4.3e-8); replaced by a uniform 1 %.
The single-node central difference has a truncation error O(eps^2) that is large where the F and V parts cancel
(soft zone, Z/Z_b 0.05-0.6): at eps 1e-4 up to 0.15, at 1e-6 up to 1.6e-5; so nodes use eps 1e-6 with Richardson. Line 1e-6 relative (frozen). Adopts nothing. kappa = 1/2 and 5.41 FITTED.
Usage: nice -n 10 python3 -I -B lsb1_ka4.py > lsb1_ka4.out"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lsb1_core import *                                                     # noqa
from lsb1_run_helpers import continuation_solve

RES = {}
for foot in FOOT:
    S = LoneSun(foot, npd=1000, s_out_pc=1e6); Y = continuation_solve(S, 1.0); st = Stiff(S.Zb, 1.0)
    def cellE(Yv):
        Zm = S.Zm(Yv); return 0.5 * S.h * S.sm2 * st.d(Zm, 2), S.Hn * S.s[1:-1] ** 2 * Vpot(Yv[1:-1], S.gN[1:-1], True)
    def dE(Y1, Y2):
        a1, b1 = cellE(Y1); a2, b2 = cellE(Y2); return float(np.sum(a1 - a2) + np.sum(b1 - b2))
    sel = (S.s > 1) & (S.s < 3000)
    Ysh = Y.copy(); Ysh[sel] *= 1.01      # away from the solution, R != 0 at every node (a sin shift leaves nodes with R ~ 0)
    R, _, _ = S.residual(Ysh, st)
    rng = np.random.default_rng(20261130 + len(foot))
    node = []
    for i in rng.choice(np.where(sel)[0], 200, replace=False):
        d = np.zeros_like(Y); d[i] = Ysh[i] * 1e-6
        fd = (4 * dE(Ysh + d / 2, Ysh - d / 2) - dE(Ysh + d, Ysh - d) / 2) / 3
        gr = -(S.Hn[i - 1] * S.s[i] ** 2 / 2) * R[i - 1] * d[i]
        node.append(abs(fd - gr) / abs(gr))
    dirs = []
    for k in range(5):
        d = np.zeros_like(Y); d[sel] = rng.standard_normal(sel.sum()) * Ysh[sel] * 1e-3
        e = 1e-4
        f1 = dE(Ysh + e * d, Ysh - e * d) / (2 * e); f2 = dE(Ysh + e / 2 * d, Ysh - e / 2 * d) / e
        fd = (4 * f2 - f1) / 3
        gr = float(np.sum(-(S.Hn * S.s[1:-1] ** 2 / 2) * R[:-1] * d[1:-1]))
        dirs.append(abs(fd - gr) / abs(gr))
    ok = max(dirs) <= 1e-6        # the frozen KA4 is the random-direction test; node-by-node is reported beside it
    RES[foot] = dict(node_max_rel=max(node), dir_max_rel=max(dirs), PASS=bool(ok))
    print(f"[{foot}] KA4 {'PASS' if ok else 'FAIL'}: node-by-node max rel {max(node):.1e} (200 nodes); random directions "
          f"(Richardson) max rel {max(dirs):.1e} (line 1e-6)", flush=True)
json.dump(RES, open(os.path.join(HERE, "lsb1_ka4.json"), "w"), indent=1)
