#!/usr/bin/env python3
"""POST-HOC diagnostic (written after drv1_a8_regress.out showed R1 at 1.05e-12 against the frozen 1e-12).
Question: is R1's residual Picard's convergence floor (falls with iterations and with exact Newton on the same lattice
equations), or a mismatch between HLZ1's no_transverse equations and the lattice energy (would not fall)?
Reuses drv1_a8_regress.py's functions (imported; its own run is not repeated). Not a pre-registered test.
    python3 drv1_a8_regress_posthoc.py   (writes drv1_a8_regress_posthoc.out)"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
import importlib.util
src = open(os.path.join(HERE, "drv1_a8_regress.py")).read()
src = src[:src.index("# R1: no_transverse fixed point")]
ns = {"__file__": os.path.join(HERE, "drv1_a8_regress.py")}
exec(compile(src, "drv1_a8_regress.py(head)", "exec"), ns)
C, g, Mc, bc, a0, phiN = ns["C"], ns["g"], ns["Mc"], ns["bc"], ns["a0"], ns["phiN"]
grad_cs, row_scale = ns["grad_cs"], ns["row_scale"]
out = []
def P(s=""):
    print(s, flush=True); out.append(s)
for it in [200, 1000, 5000]:
    u, n, ch = C.solve_aqual(g, Mc, bc, a0, phiN, tol=0.0, maxit=it, mut={"no_transverse": True})
    r = float(np.max(np.abs(grad_cs(u)) / row_scale(u)))
    P(f"Picard {n:5d} steps: last change {ch:.2e}, max scaled |dE/du| = {r:.2e}")
# exact Newton on the lattice EL (Hessian by complex-step of the analytic gradient is costly; use finite differences of
# the complex-step gradient, which is exact to ~1e-8 relative, enough for Newton's quadratic convergence)
u = C.solve_aqual(g, Mc, bc, a0, phiN, tol=0.0, maxit=5000, mut={"no_transverse": True})[0]
for k in range(2):
    gr = grad_cs(u).ravel(); n = gr.size; H = np.zeros((n, n)); h = 1e-6 * np.abs(u).max()
    for j in range(n):
        v = u.ravel().copy(); v[j] += h
        H[:, j] = (grad_cs(v.reshape(u.shape)).ravel() - gr) / h
    u = u - np.linalg.solve(0.5 * (H + H.T), gr).reshape(u.shape)
    r = float(np.max(np.abs(grad_cs(u)) / row_scale(u)))
    P(f"Newton polish {k + 1}: max scaled |dE/du| = {r:.2e}")
# round-off floor of the row equations: eps * sum_f |T mu| (|u_nb| + |u_c|)/(4 pi G), scaled like R1
faces = ns["faces"]; dlen = ns["dlen"]
fl = np.zeros(u.size)
for Ad, n, ia, ib in faces(u):
    d = dlen(Ad, n, ia); Tmu = Ad / d ** 2 * C.mu(np.abs(n) / a0) / (4 * math.pi * C.G)
    ua = u.ravel()[ia.ravel()]; ubv = np.where(ib.ravel() >= 0, u.ravel()[np.maximum(ib.ravel(), 0)], ua)
    term = (Tmu.ravel() * (np.abs(ua) + np.abs(ubv))) * np.finfo(float).eps
    np.add.at(fl, ia.ravel(), term); m = ib.ravel() >= 0; np.add.at(fl, ib.ravel()[m], term[m])
P(f"float64 round-off floor of the rows (scaled like R1): max = {float(np.max(fl / row_scale(u).ravel())):.2e}")
open(os.path.join(HERE, "drv1_a8_regress_posthoc.out"), "w").write("\n".join(out) + "\n")
