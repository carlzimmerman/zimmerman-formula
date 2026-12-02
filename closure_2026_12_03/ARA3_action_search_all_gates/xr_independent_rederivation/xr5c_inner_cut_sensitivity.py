#!/usr/bin/env python3
"""XR item 5, part C (information only) -- how much of Q_zz comes from the region near the Sun
where mu is close to, but not exactly, 1.

A solver that treats the interior r < r_in as exactly Newtonian (mu = 1) drops the sources there.
To first order the dropped amount is the Green-quadrature contribution of r < r_in. This script
solves the canonical primary case (and the canonical 2.32e-10 case) once, then prints
    Q_zz(all),  Q_zz(r > r_in) for r_in = 0.02 .. 0.2 r_M,
so a reader can see how large an inner-boundary placement effect would be. It says nothing about
any particular code; the lane's code is not read here.
"""
import json
import numpy as np
from xr5_cyl import Grid, Problem
from xr_kernel import mu_of_x

A0C = 9.36032483e-11


def main():
    out = {}
    for tag, ge in (("p", 1.778e-10), ("t", 2.32e-10)):
        eta = ge / A0C
        g = Grid(480, 50.0)
        P = Problem(g, eta, "aqual")
        psi, info = P.solve()
        gR, gz = P.face_normal_grads(psi)
        cR, cz = P.cell_grads(gR, gz)
        GR, Gz = P.GN_cell[0] + cR, P.GN_cell[1] + cz
        w = 1 - mu_of_x(np.hypot(GR, Gz))
        UR, Uz = w * GR, w * Gz - (1 - P.far_info["mu_e"]) * eta
        R, z = g.RR, g.ZZ
        r2 = R * R + z * z
        r = np.sqrt(r2)
        r5 = r2 * r2 * r
        K = 0.5 * (6 * Uz * z / r5 + (UR * R + Uz * z) * (3 / r5 - 15 * z * z / (r5 * r2))) * g.V
        tot = K.sum()
        rows = {}
        print(f"canonical g_e = {ge:.3e} (eta = {eta:.4f}), NR = 480, Rout = 50: Q_zz(all) = {tot:+.6f}")
        for rin in (0.02, 0.05, 0.08, 0.1, 0.12, 0.15, 0.2):
            q = K[r > rin].sum()
            rows[rin] = q
            print(f"   r_in = {rin:5.2f} r_M  (1 - mu at |g_N| = 1/r_in^2: {float(1 - mu_of_x(np.array([1 / rin**2]))[0]):.1e})"
                  f"   Q_zz(r > r_in) = {q:+.6f}   change {100 * (q / tot - 1):+.3f} %")
        out[tag] = dict(eta=eta, qzz_all=tot, qzz_outside=rows)
    with open(__file__.replace(".py", ".json"), "w") as f:
        json.dump(out, f, indent=1, default=float)


if __name__ == "__main__":
    main()
