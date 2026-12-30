"""D07 sharp obstruction: the vertical pull at |z| = 1.1 kpc of the BARYONS ALONE under the law.

  python3 -B -W ignore d07_bound.py

The cold component can only ADD to |g_z|, so the baryons-alone AQUAL value is a LOWER BOUND on the
prediction of ANY shape of the cold component.  If that bound already exceeds the measured
66.4 +- 2.2 M_sun/pc^2 (the four star-count rows), no shape of the cold part can fit the vertical
pull: the failure is in the baryon column x mu, not in the cold part's shape.

Also reports the mu the measured pull would need, against the mu the rotation speed gives.
"""
import math
import sys

import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__file__))
import d0708_common as C

OK = []


def run():
    C.banner("D07b | baryons alone: a lower bound on the vertical pull, and the mu it needs",
             "FROZEN_CRITERIA.md K7b; 4 star-count rows 66.4 +- 2.2")
    p = dict(C.DEFAULT)
    gr = C.Grid(Rmax=32.0, Zmax=16.0, dR=0.12, dz=0.05)
    rho = C.rho_cells(gr, p)
    Sig = C.column_baryons(8.122, p) / 1e6
    zf = gr.zf[1:-1]
    i = int(np.argmin(np.abs(gr.Rc - 8.122)))
    print("  Sigma_b(<1.1) = %.2f Msun/pc^2  (= the whole column: sech^2 h=0.30 + gas 0.13)" % Sig)
    for foot in ("canonical", "alt"):
        a0 = C.A0[foot]
        # Newtonian baryons only: the vertical force, then the law's slab identity 1/mu on top
        PhiN, dRN, dzN = C.analytic_newton(gr, p)
        gzN = abs(float(np.interp(1.1, gr.zc, -dzN[i, :])))
        sol = C.solve_aqual(gr, rho, a0=a0, p=p, tol=1e-4, omega=0.7, maxit=80)
        f = C.fields(gr, sol, a0)
        gmag = float(f["gmag"][i, 0])
        mu = float(C.mu_of(gmag / a0))
        gR = float(abs(f["gR"][i, 0]))
        Kn = gzN / (2 * math.pi * C.G) / 1e6
        Kb = Kn / mu                     # AQUAL slab identity: g_z = 2 pi G Sigma_b/mu
        need = 66.4 * 2 * math.pi * C.G * 1e6     # the measured |g_z| in (km/s)^2/kpc
        mu_need = 2 * math.pi * C.G * Sig * 1e6 / need   # mu the measured pull wants
        # mu from the rotation speed (gsun from the full solve is 1.63/1.41 a0; here from gR alone)
        print("  --- %s ---" % foot)
        print("    baryons alone: |g_R| = %.0f, |g_z(1.1)| = %.0f (km/s)^2/kpc -> Newtonian K_z = %.1f"
              % (gR, gzN, Kn))
        print("    |g| = %.1f = %.3f a0 -> mu = %.4f;  AQUAL slab lower bound K_z(1.1) >= %.1f Msun/pc^2"
              % (gmag, gmag / a0, mu, Kb))
        print("    the measured 66.4 needs mu >= %.4f (if the whole pull is the baryon sheet)" % mu_need)
        print("    the rotation speed needs mu = %.4f;  ratio mu_need/mu_speed = %.2f"
              % (mu, mu_need / mu))
        ok = Kb > 66.4
        OK.append(ok)
        print("    %s the baryons-alone bound EXCEEDS the measured pull -> no cold shape can fit it"
              % ("PASS" if ok else "FAIL"))
    print("\nchecks: %d of %d pass" % (sum(OK), len(OK)))
    return 0 if all(OK) else 1


if __name__ == "__main__":
    sys.exit(run())
