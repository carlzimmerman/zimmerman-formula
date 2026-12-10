#!/usr/bin/env python3
"""DRV1 addendum A8 regressions (FROZEN_CRITERIA_A8.md section 3): does the record's AQUAL solver implement the
lattice functional of DRV1/Lattice.lean?

Lattice energy on HLZ1's grid (faces f, cells c):  E(u) = sum_f A_f d_f a0^2/(8 pi G) f(|n_f|/a0) + sum_c M_c u_c,
n_f = face-normal difference / d_f (Dirichlet faces use the boundary value), f(t) = t^2 - 2t + 2 log(1+t) = F(t^2).
Its EL equations are sum_f T_f mu(|n_f|/a0)(u_nb - u_c) = 4 pi G M_c: HLZ1's equations in its no_transverse mode.
 R1  HLZ1 no_transverse fixed point: complex-step dE/du_c, scaled by the row's absolute terms: max <= 1e-12
 R2  same point: E(u* + delta) > E(u*) for 20 random delta (a minimiser, as convexity says)
 R3  HLZ1 default (transverse) fixed point: the same scaled gradient (reported) and the field difference to R1
HLZ1's hlz1_core.py is imported read-only.
    python3 drv1_a8_regress.py   (writes drv1_a8_regress.out)
"""
import math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "HLZ1_helmholtz_curl_term"))
import hlz1_core as C  # noqa: E402

out = []; ok_all = True
def P(s=""):
    print(s, flush=True); out.append(s)
def check(tag, ok, detail):
    global ok_all
    ok_all &= ok
    P(f"{tag}: {detail} {'PASS' if ok else 'FAIL'}")

G, a0 = C.G, C.A0["canonical"]
g = C.Grid(dR=0.4, R_u=2.0, dz0=0.4, fmax=40.0, growth=1.35)
M, b = 1e9, 1.0
rho = lambda R, z: 3 * M / (4 * math.pi * b ** 3) * (1 + (R * R + z * z) / b ** 2) ** -2.5
Mc = g.cell_mass(rho)
bc = C.phi_law_point(2 * float(Mc.sum()), a0)
phib = g.bvals(bc)
P(f"grid {g.nR} x {g.nz} cells; M = {M:.1e} Msun Plummer b = {b} kpc; canonical a0 = {a0:.4f} (km/s)^2/kpc")

def fprof(t):
    return t * t - 2 * t + 2 * np.log(1 + t)

def faces(u):
    """(A_f d_f, normal difference n_f, cell index a, cell index b or -1 for Dirichlet)"""
    Rc, zc, Rf, zf, I = g.Rc, g.zc, g.Rf, g.zf, g.idx
    L = []
    d = (Rc[1:] - Rc[:-1])[:, None] * np.ones((1, g.nz))
    L.append((g.ARf[1:-1] * d, (u[1:] - u[:-1]) / d, I[:-1], I[1:]))
    d = (Rf[-1] - Rc[-1]) * np.ones(g.nz)
    L.append((g.ARf[-1] * d, (phib["R"] - u[-1]) / d, I[-1], -np.ones(g.nz, int)))
    d = (zc[1:] - zc[:-1])[None, :] * np.ones((g.nR, 1))
    L.append((g.Azf[:, 1:-1] * d, (u[:, 1:] - u[:, :-1]) / d, I[:, :-1], I[:, 1:]))
    d = (zf[-1] - zc[-1]) * np.ones(g.nR)
    L.append((g.Azf[:, -1] * d, (phib["z"] - u[:, -1]) / d, I[:, -1], -np.ones(g.nR, int)))
    return L

def energy(u):
    E = 0.0
    for Ad, n, _, _ in faces(u):
        sg = np.where(np.real(n) >= 0, 1.0, -1.0)
        E = E + np.sum(Ad * a0 ** 2 / (8 * math.pi * G) * fprof(sg * n / a0))
    return E + np.sum(Mc * u)

def grad_cs(u, h=1e-40):
    gr = np.zeros(u.size)
    for k in range(u.size):
        v = u.astype(complex).ravel(); v[k] += 1j * h
        gr[k] = np.imag(energy(v.reshape(u.shape))) / h
    return gr.reshape(u.shape)

def row_scale(u):
    s = np.abs(Mc).ravel().copy()
    for Ad, n, ia, ib in faces(u):
        d_ = Ad / (g.ARf[1:-1].ravel()[0] if False else 1.0)
        flux = np.abs(Ad * C.mu(np.abs(n) / a0) * n) / (4 * math.pi * G)
        # Ad*mu*n/(4 pi G) / d = T mu (u_nb - u_c)/(4 pi G); recover d from the face set below
        np.add.at(s, ia.ravel(), (flux / dlen(Ad, n, ia)).ravel())
        m = ib.ravel() >= 0
        np.add.at(s, ib.ravel()[m], (flux / dlen(Ad, n, ia)).ravel()[m])
    return s.reshape(u.shape)

_dl = {}
def dlen(Ad, n, ia):
    return _dl[ia.shape + (int(ia.ravel()[0]), int(ia.ravel()[-1]))]

def setup_dlen(u):
    Rc, zc, Rf, zf, I = g.Rc, g.zc, g.Rf, g.zf, g.idx
    for (Ad, n, ia, ib), d in zip(faces(u), [(Rc[1:] - Rc[:-1])[:, None] * np.ones((1, g.nz)),
                                           (Rf[-1] - Rc[-1]) * np.ones(g.nz),
                                           (zc[1:] - zc[:-1])[None, :] * np.ones((g.nR, 1)),
                                           (zf[-1] - zc[-1]) * np.ones(g.nR)]):
        _dl[ia.shape + (int(ia.ravel()[0]), int(ia.ravel()[-1]))] = d

phiN, _ = C.solve_newton(g, Mc, bc)
setup_dlen(phiN)
# R1: no_transverse fixed point
uA, itA, chA = C.solve_aqual(g, Mc, bc, a0, phiN, tol=1e-15, maxit=5000, mut={"no_transverse": True})
P(f"HLZ1 no_transverse: {itA} Picard steps, last relative change {chA:.2e}")
grA = grad_cs(uA); scA = row_scale(uA)
r1 = float(np.max(np.abs(grA) / scA))
check("R1 no_transverse fixed point is a critical point of the lattice energy", r1 <= 1e-12,
      f"max scaled |dE/du| = {r1:.2e}")
rng = np.random.default_rng(20261210)
E0 = energy(uA).real
dE = [energy(uA + 1e-3 * np.abs(uA).max() * rng.standard_normal(uA.shape)).real - E0 for _ in range(20)]
check("R2 E(u* + delta) > E(u*) for 20 random delta", min(dE) > 0, f"min dE = {min(dE):.3e}, max = {max(dE):.3e}")
# R3: default (transverse) fixed point
uT, itT, chT = C.solve_aqual(g, Mc, bc, a0, phiN, tol=1e-15, maxit=5000)
P(f"HLZ1 default (transverse): {itT} Picard steps, last relative change {chT:.2e}")
grT = grad_cs(uT); r3 = float(np.max(np.abs(grT) / row_scale(uT)))
gRA, gzA = g.cell_grad(uA); gRT, gzT = g.cell_grad(uT)
dg = float(np.max(np.abs(np.hypot(gRT, gzT) / np.hypot(gRA, gzA) - 1)))
P(f"R3 default fixed point: max scaled |dE/du| of the lattice energy = {r3:.2e} (NOT its critical point); "
  f"max |g_default/g_lattice - 1| = {dg:.2e} (discretization difference, reported)")
P(f"A8 REGRESS VERDICT: {'ALL PASS' if ok_all else 'FAIL'}")
open(os.path.join(HERE, "drv1_a8_regress.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all else 1)
