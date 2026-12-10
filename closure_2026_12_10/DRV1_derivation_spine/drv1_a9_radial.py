#!/usr/bin/env python3
"""DRV1 addendum A9, R2n (FROZEN_CRITERIA_A9.md section 3): the radial face lattice converges to the spherical
continuum, exactly at the faces. Plummer sphere (G = a0 = M = b = 1), uniform radial cells to R = 20, Dirichlet outer
value; Newton on the lattice EL in mpmath (dps 30); face field vs the law nu(g_N/a0) g_N with the exact enclosed
mass: rel <= 1e-12. Twin R2n-M: cell masses taken at cell centres (rho r^2 dr, inexact enclosed mass): must FAIL.
    python3 drv1_a9_radial.py   (writes drv1_a9_radial.out)"""
import os
import mpmath as mp
mp.mp.dps = 30
HERE = os.path.dirname(os.path.abspath(__file__))
out = []
def P(s=""):
    print(s, flush=True); out.append(s)
G = a0 = Mt = b = mp.mpf(1); R = mp.mpf(20); n = 40
rf = [R * i / n for i in range(n + 1)]                 # faces 0..n
rc = [(rf[i] + rf[i + 1]) / 2 for i in range(n)]       # cell centres
Menc = lambda r: Mt * r ** 3 / (r ** 2 + b ** 2) ** mp.mpf(1.5)
nu = lambda y: mp.mpf(1) / 2 + mp.sqrt(mp.mpf(1) / 4 + 1 / y)
mu = lambda x: x / (1 + x)
hflux = lambda nn: mu(abs(nn) / a0) * nn

def run(Mc, tag):
    gR = nu(G * Menc(R) / R ** 2 / a0) * G * Menc(R) / R ** 2
    uR = mp.mpf(0)
    u = [-(R - r) * gR for r in rc]                    # start: a straight line
    d = [None] + [rc[i] - rc[i - 1] for i in range(1, n)] + [R - rc[-1]]   # face i spacing (face n: outer)
    A = [4 * mp.pi * r ** 2 for r in rf]
    def nfaces(u):
        return [None] + [(u[i] - u[i - 1]) / d[i] for i in range(1, n)] + [(uR - u[-1]) / d[n]]
    def res(u):
        nf = nfaces(u)
        J = [0] + [A[i] * hflux(nf[i]) for i in range(1, n + 1)]
        return [(J[c] - J[c + 1]) / (4 * mp.pi * G) + Mc[c] for c in range(n)]
    for it in range(60):
        r = res(u)
        if max(abs(x) for x in r) < mp.mpf(10) ** -27:
            break
        nf = nfaces(u); Jm = mp.matrix(n, n)
        dh = [None] + [mp.diff(hflux, nf[i]) for i in range(1, n + 1)]
        for c in range(n):
            for i, sgn in ((c, 1), (c + 1, -1)):          # face c (inner), face c+1 (outer)
                if i == 0:
                    continue
                coef = sgn * A[i] * dh[i] / d[i] / (4 * mp.pi * G)
                # d n_i / d u_c: +1 if c is the outer cell of face i, -1 if inner
                if i <= n - 1 or i == n:
                    if i == c:      Jm[c, c] += coef; Jm[c, c - 1] -= coef
                    else:
                        Jm[c, c] -= coef
                        if c + 1 < n: Jm[c, c + 1] += coef
        du = mp.lu_solve(Jm, mp.matrix([-x for x in r]))
        u = [u[i] + du[i] for i in range(n)]
    nf = nfaces(u)
    err = max(abs(nf[i] - nu(G * Menc(rf[i]) / rf[i] ** 2 / a0) * G * Menc(rf[i]) / rf[i] ** 2) /
              abs(nf[i]) for i in range(1, n + 1))
    P(f"{tag}: Newton steps {it}, max |residual| {mp.nstr(max(abs(x) for x in res(u)), 3)}, "
      f"max rel |g_face - law| = {mp.nstr(err, 3)}")
    return err

e = run([Menc(rf[i + 1]) - Menc(rf[i]) for i in range(n)], "R2n exact cell masses")
eM = run([4 * mp.pi * rc[i] ** 2 * (rf[i + 1] - rf[i]) * 3 * Mt / (4 * mp.pi * b ** 3) * (1 + rc[i] ** 2 / b ** 2) ** mp.mpf(-2.5)
          for i in range(n)], "R2n-M midpoint cell masses (twin)")
ok = e <= mp.mpf("1e-12")
P(f"R2n radial lattice = continuum law at every face: {'PASS' if ok else 'FAIL'}")
P(f"R2n-M twin: {'FAILS as predicted' if eM > mp.mpf('1e-12') else 'DOES NOT FAIL (twin did not bite)'}")
open(os.path.join(HERE, "drv1_a9_radial.out"), "w").write("\n".join(out) + "\n")
