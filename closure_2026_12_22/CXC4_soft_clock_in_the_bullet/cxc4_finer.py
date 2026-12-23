"""CXC4, after the fact: known answer (a) once more with finer cells, because it missed its line at 8 per Mpc, half 2 (5.3 per cent at the two outermost rings, line 5), and for the stiffnesses the first check left out.
  python3 -W ignore -B cxc4_finer.py          writes cxc4_finer.out
The functions of cxc4.py, unchanged. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import cxc4 as Q
LG = []
def out(x): print(x, flush=True); LG.append(x)
def check(mu, foot, i, dx):
    h = Q.halo(mu, .5, foot, i); S = Q.Soft([(Q.spread(h, dx / 2), (0.,) * 3, (0.,) * 3)], (2.6,) * 3, dx, (mu, .5, Q.A0[foot]), .015); sh = S.sh; Y = [(np.arange(n) + .5 - n / 2) * dx for n in sh]
    r = np.sqrt(Y[0][:, None, None] ** 2 + Y[1][None, :, None] ** 2 + Y[2][None, None] ** 2).ravel(); q = (S.gc - S.g).reshape(3, -1); pr = (q[0] * np.repeat(Y[0], sh[1] * sh[2]) + q[1] * np.tile(np.repeat(Y[1], sh[2]), sh[0]) + q[2] * np.tile(Y[2], sh[0] * sh[1])) / r
    at = np.arange(.1, h["R"] - dx, .025); e = [float(pr[np.abs(r - a) < dx / 3].mean() / np.interp(a, h["redge"], h["push"]) - 1) for a in at]; m = max(map(abs, e)); return h["R"], m, e, S.res
if __name__ == "__main__":
    out("known answer (a): the push on the grid against the round solution, 100 kpc to one cell inside the edge; line 5 per cent")
    for mu in (6.3, 8., 10.):
        for foot in ("canonical", "alt"):
            for i in (0, 1):
                for dx in (.026, .020, .0173):
                    R, m, e, res = check(mu, foot, i, dx); out(f"  {mu:g} per Mpc, {foot}, half {i + 1}, edge {1000 * R:.0f} kpc, cells {1000 * dx:.1f} kpc: worst {100 * m:.1f} per cent, {'PASS' if m < .05 else 'FAIL'}; at the outermost ring {100 * e[-1]:+.1f}; residue {res:.4f}")
    out("CXC4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/cxc4_finer.out", "w").write("\n".join(LG) + "\n")
