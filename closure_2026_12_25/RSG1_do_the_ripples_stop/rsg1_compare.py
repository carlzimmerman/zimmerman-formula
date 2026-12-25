#!/usr/bin/env python3
"""RSG1, section 5: my times against the second worker's (RSG1B, REPORT.md) at the same shortest ripple, and why 8 cells differ. python3 -B rsg1_compare.py -> rsg1_compare.out
On 8 cells rounding does not matter in ordinary digits (it grows by 1e7 at most before the end). Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True
import numpy as np
from rsg1_plane import Push, stiff
L = []
def say(s=""): L.append(s); print(s, flush=True)
def end(ang, n, shift):
    p = Push(.3, ang, np.float64); X, z = float(p.X), float(p.x0); h = 2 * np.pi / n; Q = float(p.D(np.float64(z))); s = math.sqrt(stiff(np.float64(z), X)) / Q; d = .01 * z * np.cos((np.arange(n) + shift) * h); d -= d.mean(); x, T, t = z + d, Q * s * d, 0.; l1 = 4 * math.sin(h / 2) ** 2 / h ** 2
    def f(x, T): N = Q / p.D(np.maximum(x, 1e-300)); g = N * np.roll(N, -1) * (np.roll(T, -1) - T) / h; return -(g - np.roll(g, 1)) / (Q * h), (np.roll(N, -1) - 2 * N + np.roll(N, 1)) / h ** 2, N
    while x.min() > 1e-4 * z:
        a, b, N = f(x, T); dt = min(.05 / (4 / h ** 2 * np.max(N * N * np.sqrt(stiff(x, X))) / Q), .02 * np.where(a < 0, x / np.maximum(-a, 1e-300), 1e300).min()); a2, b2, _ = f(x + dt / 2 * a, T + dt / 2 * b); a3, b3, _ = f(x + dt / 2 * a2, T + dt / 2 * b2); a4, b4, _ = f(x + dt * a3, T + dt * b3); x, T, t = x + dt / 6 * (a + 2 * a2 + 2 * a3 + a4), T + dt / 6 * (b + 2 * b2 + 2 * b3 + b4), t + dt
    return t * s * l1, t * s
say("time to the end, start of 1 per cent, pull 0.3 a0, in growth times"); mine = {(8, 0): 1.976, (8, 45): 1.930, (16, 0): 1.060, (16, 45): 1.038, (24, 0): .720, (24, 45): .707}; other = {(8, 0): 2.37, (8, 45): 2.33, (16, 0): 1.11, (16, 45): 1.08, (24, 0): .73, (24, 45): .72}
for k in mine: say("  %2d cells to a wave, %2d degrees: here %.3f, second worker %.3g, apart by %.0f per cent" % (*k, mine[k], other[k], 100 * abs(mine[k] / other[k] - 1)))
for a in (0, 45): say("  8 cells, %2d degrees: a cell on the crest %.3f growth times of the grid's ripple; crest between two cells %.3f, or %.3f in growth times of the formula, which is how the second worker has it" % (a, end(a, 8, 0)[0], *end(a, 8, .5)))
say("Termination line: RSG1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "rsg1_compare.out"), "w").write("\n".join(L) + "\n")
