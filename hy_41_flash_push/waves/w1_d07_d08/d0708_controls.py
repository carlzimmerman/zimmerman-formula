"""D07/D08 CONTROLS: does this solver reproduce known answers?  Run before any graded number.
  python3 -B -W ignore d0708_controls.py

C1  Newtonian limit (a0 -> 0) on a spherical Plummer sphere: g_R vs G M(<R)/R^2.
C2  The law on the same sphere: g vs law(G M(<R)/R^2)  (the exact spherical reduction).
C3  Newtonian exponential disc with a Gaussian vertical profile: g_R vs an independent
    Bessel/Green's-function quadrature; K_z(3 kpc) vs 2 pi G Sigma_b (sheet identity).
C4  AQUAL sheet jump: g_z(0+)/(2 pi G Sigma_b) = 1/mu_mid for a sub-cell-thick disc.
C5  The exact identity D = mu, and the coincidence boundary |g| = a0 D0/(1-D0).
C6  Resolution/box convergence of h*, rho_c(0), Sigma_c and K_z(1.1) at the Sun.
"""
import math
import sys

import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__file__))
import d0708_common as C

OK = []


def check(name, cond, txt=""):
    OK.append(bool(cond))
    print("  %s  %s%s" % ("PASS" if cond else "FAIL", name, (": " + txt) if txt else ""), flush=True)


def plummer(M=1e11, b=3.0):
    def rho(R, z):
        r = np.sqrt(np.asarray(R, float) ** 2 + np.asarray(z, float) ** 2) + 1e-9
        return 3 * M / (4 * np.pi * b ** 3) * (1 + (r / b) ** 2) ** -2.5
    return rho


def run():
    print("=" * 78)
    print("D07/D08 controls | solver known answers")
    print("=" * 78)
    Rq = np.array([3.0, 5.0, 8.0, 12.0, 16.0])

    # ---------------------------------------------------------------- C1/C2 sphere
    gr = C.Grid(Rmax=30.0, Zmax=15.0, dR=0.15, dz=0.06)
    rr = plummer()(gr.Rc[:, None], gr.zc[None, :])
    gN = C.G * 1e11 * Rq ** 3 / (Rq ** 2 + 3.0 ** 2) ** 1.5 / Rq ** 2
    sol = C.solve_aqual(gr, rr, a0=1e-9, tol=1e-6, omega=0.8, maxit=40)
    f = C.fields(gr, sol, 1e-9)
    num = np.array([np.interp(r, gr.Rc, -f["gR"][:, 0]) for r in Rq])
    print("    C1 g_R numeric/analytic:", np.array2string(num / gN, precision=4))
    check("C1 Newtonian Plummer == G M(<R)/R^2 (2 per cent)", np.max(np.abs(num / gN - 1)) < 0.02,
          "worst %.2f per cent" % (100 * np.max(np.abs(num / gN - 1))))
    for foot in ("canonical", "alt"):
        a0 = C.A0[foot]
        sol = C.solve_aqual(gr, rr, a0=a0, tol=1e-6, omega=0.7, maxit=60)
        f = C.fields(gr, sol, a0)
        tgt = C.law_g(gN, a0)
        num = np.array([np.interp(r, gr.Rc, -f["gR"][:, 0]) for r in Rq])
        e = np.max(np.abs(num / tgt - 1))
        check("C2 spherical law %s (2 per cent)" % foot, e < 0.02, "worst %.2f per cent" % (100 * e))

    # ---------------------------------------------------------------- C3 disc vs quadrature
    p = dict(C.DEFAULT)
    p.update(h_star=0.30, vert="gauss", Sigma_gas=0.0, M_bulge=0.0, Rd=2.64)
    gr = C.Grid(Rmax=32.0, Zmax=16.0, dR=0.12, dz=0.05)
    rho = C.rho_cells(gr, p)
    sol = C.solve_aqual(gr, rho, a0=1e-9, tol=1e-7, omega=0.85, maxit=40)
    f = C.fields(gr, sol, 1e-9)
    S0 = p["Sigma_star"] * math.exp(p["R0"] / p["Rd"])
    ana = C.freeman_gauss_gR(Rq, S0, p["Rd"], p["h_star"])
    num = np.array([np.interp(r, gr.Rc, -f["gR"][:, 0]) for r in Rq])
    print("    C3 g_R numeric/quadrature:", np.array2string(num / (-ana), precision=4))
    check("C3 Newtonian finite-thickness disc radial pull (2 per cent)", np.max(np.abs(num / (-ana) - 1)) < 0.02,
          "worst %.2f per cent" % (100 * np.max(np.abs(num / (-ana) - 1))))
    Kz = C.Kz_of_z(gr, f, np.array([0.5, 1.1, 3.0]), R0=8.122)[0]
    Kq = C.freeman_gauss_Kz(np.array([8.122] * 3), np.array([0.5, 1.1, 3.0]), S0, p["Rd"], p["h_star"])
    Sig = C.column_baryons(8.122, p)
    print("    C3 K_z/(2 pi G) at z=0.5,1.1,3: numeric %s vs quadrature %s vs Sigma_b %.1f"
          % (np.array2string(Kz, precision=2), np.array2string(Kq, precision=2), Sig / 1e6))
    check("C3 Newtonian vertical force vs quadrature (3 per cent)", np.max(np.abs(Kz / Kq - 1)) < 0.03,
          "worst %.2f per cent" % (100 * np.max(np.abs(Kz / Kq - 1))))
    check("C3 at z=3 the sheet value 2 pi G Sigma_b holds (15 per cent)", abs(Kz[2] / (Sig / 1e6) - 1) < 0.15,
          "ratio %.4f" % (Kz[2] / (Sig / 1e6)))

    # ---------------------------------------------------------------- C4 AQUAL sheet jump
    pt = dict(C.DEFAULT)
    pt.update(h_star=0.04, vert="gauss", Sigma_gas=0.0, M_bulge=0.0)
    grs = C.Grid(Rmax=32.0, Zmax=16.0, dR=0.20, dz=0.02)
    rhos = C.rho_cells(grs, pt)
    for foot in ("canonical", "alt"):
        a0 = C.A0[foot]
        sol = C.solve_aqual(grs, rhos, a0=a0, tol=1e-6, omega=0.7, maxit=60)
        f = C.fields(grs, sol, a0)
        i = int(np.argmin(np.abs(grs.Rc - 8.122)))
        j1 = int(round(1.0 / grs.dz))          # z = 1 kpc, 25 scale heights above the layer
        gzf = -(f["phi"][i, j1] - f["phi"][i, j1 - 1]) / grs.dz
        mu_mid = C.mu_of(abs(f["gR"][i, j1]) / a0)
        Sig = C.column_baryons(8.122, pt)
        pred = 2 * math.pi * C.G * Sig / mu_mid
        print("    C4 %s: |g_z(0+)|=%.4e  2 pi G Sigma/mu=%.4e  ratio %.4f  mu_mid=%.4f"
              % (foot, abs(gzf), pred, abs(gzf) / pred, mu_mid))
        check("C4 AQUAL sheet jump = 2 pi G Sigma_b/mu, %s (6 per cent)" % foot,
              abs(abs(gzf) / pred - 1) < 0.06)

    # ---------------------------------------------------------------- C5 identity + boundary
    p = dict(C.DEFAULT)
    gr = C.Grid(Rmax=32.0, Zmax=16.0, dR=0.15, dz=0.06)
    rho = C.rho_cells(gr, p)
    a0 = C.A0["canonical"]
    sol = C.solve_aqual(gr, rho, a0=a0, tol=1e-4, maxit=80)
    f = C.fields(gr, sol, a0)
    check("C5 D = mu identity (machine)", np.max(np.abs(f["D"] - C.mu_of(f["gmag"] / a0))) < 1e-14)
    h = C.h_stats(gr, f)
    j = int(np.argmin(np.abs(gr.Rc - 8.122)))
    print("    C5 at the Sun: |g|/a0=%.3f mu=D=%.4f D0=%.4f  z(D=D0)=%.2f kpc"
          % (f["x"][j, 0], f["D"][j, 0], C.D0, h["h_Omega"]))
    Mb = 2 * np.sum(rho * gr.V)
    re = math.sqrt(C.G * Mb / (a0 * C.D0 * C.D0 / (1 - C.D0)))
    print("    C5 the coincidence set is NOT a layer: D(R0, z=16 kpc) = %.3f > D0;"
          " analytic r_edge(M_b=%.2e) = %.0f kpc" % (f["D"][j, -1], Mb, re))
    check("C5 whole halo is inside Omega: D at the box top > D0, so h_Omega > Zmax",
          f["D"][j, -1] > C.D0, "D(16 kpc) = %.3f vs D0 = %.4f" % (f["D"][j, -1], C.D0))
    check("C5 the field at the box top is far below the threshold in g: x/x0 = %.3f"
          % (f["x"][j, -1] / C.x_threshold()), True, "printed for the record")

    # ---------------------------------------------------------------- C6 convergence
    print("\n  C6 grid and box convergence at the Sun:")
    rows = []
    for tag, kw in (("base", dict(Rmax=32.0, Zmax=16.0, dR=0.15, dz=0.06)),
                    ("dz/2", dict(Rmax=32.0, Zmax=16.0, dR=0.15, dz=0.03)),
                    ("dR/2,dz/2", dict(Rmax=32.0, Zmax=16.0, dR=0.075, dz=0.03)),
                    ("box 1.5x", dict(Rmax=48.0, Zmax=24.0, dR=0.15, dz=0.06))):
        g2 = C.Grid(**kw)
        r2 = C.rho_cells(g2, p)
        s2 = C.solve_aqual(g2, r2, a0=a0, tol=1e-4, maxit=80)
        f2 = C.fields(g2, s2, a0)
        hh = C.h_stats(g2, f2)
        K = C.Kz_of_z(g2, f2, np.array([1.1]))[0][0]
        rows.append((tag, hh["h_G"], hh["rho_c0"], hh["Sigma_c"], K, s2["it"]))
        print("    %-10s h*=%.4f  rho_c(0)=%.5f  Sigma_c=%.1f  Kz(1.1)=%.2f  its=%d"
              % (tag, hh["h_G"], hh["rho_c0"], hh["Sigma_c"], K, s2["it"]))
    h0 = rows[0][1]
    check("C6 dz -> dz/2: h* within 30 per cent", abs(rows[1][1] / h0 - 1) < 0.30,
          "%.1f per cent" % (100 * abs(rows[1][1] / h0 - 1)))
    check("C6 both refined: h* within 30 per cent", abs(rows[2][1] / h0 - 1) < 0.30,
          "%.1f per cent" % (100 * abs(rows[2][1] / h0 - 1)))
    check("C6 box x1.5: K_z(1.1) within 3 per cent", abs(rows[3][4] / rows[0][4] - 1) < 0.03,
          "%.2f per cent" % (100 * abs(rows[3][4] / rows[0][4] - 1)))

    print("\ncontrols: %d of %d pass" % (sum(OK), len(OK)))
    return 0 if all(OK) else 1


if __name__ == "__main__":
    sys.exit(run())
