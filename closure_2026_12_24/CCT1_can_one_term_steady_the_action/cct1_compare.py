#!/usr/bin/env python3
"""CCT1: why the two ways differ in H5(c) at 1000 Mpc. My density ripple is read on the clock's own slices; the second worker reads another. Here mine is moved to the slices on which matter is at rest:
Delta = delta + 3 H T, T = (a^2 X' - k B)/k (from u_z = 0 there). python3 -B cct1_compare.py -> cct1_compare.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED."""
import os; import numpy as np; import cct1_universe as U
from scipy.interpolate import BarycentricInterpolator; from scipy.integrate import solve_ivp
def grow(lam, ca, k, z0=1000.):
    x0 = -np.log(1 + z0); x1 = -np.log(1001.); xs = x0 * (1 - (U.NODE + 1) / 2); w = np.array([U.W(lam, ca, k, q) for q in xs]); F, G, P, Q = w[:, :2, :2], w[:, :2, 2:], w[:, 2:, 2:], w[:, 2:, :2]; Fi = np.linalg.inv(F); S = -Fi @ G; n = len(xs)
    c = np.ones(n); c[[0, -1]] = 2; c *= (-1.) ** np.arange(n); dX = xs[:, None] - xs[None]; D = np.outer(c, 1 / c) / (dX + np.eye(n)); D -= np.diag(D.sum(1)); last = np.inf
    for _ in range(40):
        new = Fi @ (np.einsum("ij,jkl->ikl", D, S) + S @ (P + Q @ S) - G); step = np.abs(Q @ (new - S)).max()
        if step >= last: break
        S, last = new, step
        if step < 1e-14: break
    R = BarycentricInterpolator(xs, (P + Q @ S).reshape(n, 4)); v, V = np.linalg.eig((P + Q @ S)[0]); y = V[:, np.argmax(v.real)].real; s = solve_ivp(lambda x, y: R(x).reshape(2, 2) @ y, (x0, 0), y, method="DOP853", rtol=1e-12, atol=1e-14 * abs(y[0]), dense_output=True)
    def both(x, y, S_):
        f = S_ @ y; _, H, E0 = U.system(lam, ca, k, x); a = np.exp(x); q = np.array([f[0], H * f[1], y[0], H * y[1]]); B = E0[1] @ q; d = -k * q[2] - 3 * q[0]; return np.array([d, d + 3 * H * (a * a * q[3] - k * B) / k])
    S1 = BarycentricInterpolator(xs, S.reshape(n, 4))(x1).reshape(2, 2); return both(0., s.y[:, -1], S[-1]) / both(x1, s.sol(x1), S1)
THEM = {1: (794.1061, 2.0087), 10: (794.1060, 2.0042), 100: (794.0988, 2.0054), 300: (794.0366, 1.9692), 1000: (793.5051, 1.5259)}          # CCT1B, p7_cosmos.out, c_a = 1e-5
L = ["CCT1, H5(c): growth from z = 1000 to 0 at lam = 0.001, read on two sorts of slices"]
for z0 in (1000., 1e6):
  L += ["started at z = %g%s" % (z0, " in the direction that grows there (cct1_universe.py): long ripples keep a part that fades" if z0 < 1e4 else ", so that the fading part is gone by z = 1000"), "  length/Mpc   on the clock's slices: c_a -> 0, change per unit of c_a      on slices at rest with matter: c_a -> 0, change per unit of c_a     second worker"]
  for Lw in (1, 10, 100, 300, 1000):
    k = 2 * np.pi / Lw; a, b = grow(1e-3, 1e-5, k, z0), grow(1e-3, 1e-6, k, z0); s = (a - b) / 9e-6; g = b - s * 1e-6; L.append("  %-11g  %-12.3f %-10.3g                                           %-12.3f %-10.3g               %-9.3f %.3f" % (Lw, g[0], s[0] / g[0], g[1], s[1] / g[1], *THEM[Lw]))
print("\n".join(L)); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cct1_compare.out"), "w").write("\n".join(L) + "\n")
