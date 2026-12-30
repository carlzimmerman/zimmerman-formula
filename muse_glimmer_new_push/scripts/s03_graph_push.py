#!/usr/bin/env python3
"""s03 — Graph push (D3).

TOY: 1-D chain of N nodes, charge rho_i, solve graph Laplacian L y = rho
and compare with continuum Poisson on the same grid.
Kill: max relative error > 2%.
"""
import numpy as np, sys

N, L = 200, 100.0
x = np.linspace(0, L, N)
rho = np.exp(-0.5 * ((x - L / 2) / 10.0) ** 2)
# graph Laplacian (Neumann ends)
Lap = np.zeros((N, N))
for i in range(N):
    if i > 0: Lap[i, i - 1] = -1; Lap[i, i] += 1
    if i < N - 1: Lap[i, i + 1] = -1; Lap[i, i] += 1
Lap[0, 0] = 1.0; Lap[-1, -1] = 1.0   # pin ends to fix null space
y_graph = np.linalg.solve(Lap, rho)
# continuum: integrate twice with y(0)=y(L)=0 (same pinning)
dx = x[1] - x[0]
y_cont = np.zeros(N)
for i in range(1, N):
    y_cont[i] = y_cont[i - 1] - dx * np.cumsum(rho[:i])[-1] * dx
y_cont -= np.linspace(0, y_cont[-1], N)
err = np.max(np.abs(y_graph - y_cont)) / (np.max(np.abs(y_cont)) + 1e-30)
print(f"max rel error graph vs continuum: {err:.4f} (kill > 0.02)")
ok = err <= 0.02
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
