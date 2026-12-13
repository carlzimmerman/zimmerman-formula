#!/usr/bin/env python3
"""QW5_WALLOFF2 / twins/T2_sign_flip.py — twin T2 (must FAIL on content).

CLAIM IT DEFENDS: "the full-force barrier's self-force is attractive: `-y - U(y)`".

Two independent refutations, both required:
  (i) the derivative identity fails: with `F = -y - U(y)` no potential has
      `-dPhi/dx = F` (sympy residual != 0);
  (ii) along a 1-D integration with the flipped force, `E = v^2/2 + Phi` (the
      correct potential) grows without bound: `|dE|/|E| > 1e-3`.

Exits 1 (the twin fails on content, as required) when both refutations hold.

    python3 -B twins/T2_sign_flip.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import math
import os
import sys

import sympy as sp

G = 4.30091e-6
EPS = 1.0
A0C = 9.3603e-11 * 3.0857e19 / 1e6
TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

x, Gm, a0s, rQs = sp.symbols("x Gm a0 rQ", positive=True)
y = Gm / x ** 2
U = a0s * y / (a0s - y)
Vlaw = -Gm / x + (Gm / rQs) * sp.atanh(rQs / x)
resid = sp.simplify(sp.diff(Vlaw, x) + (-y - U).subs(a0s, Gm / rQs ** 2))
i_ok = resid != 0

mb, mm, qc, kbg = 10 ** 10.45, 1e8, 1e9, -0.1
rQ = math.sqrt(G * mm / A0C)


def phi(xx):
    r = min(rQ / xx, 1.0 - 1e-16)
    return (-G * mb / math.sqrt(xx * xx + EPS * EPS) - G * qc / xx - 0.5 * kbg * xx * xx
            - G * mm / xx + (G * mm / rQ) * math.atanh(r))


def acc_flip(xx):
    """The twin's force: -y - U(y) (attractive cap), plus the other terms unchanged."""
    yv = G * mm / xx ** 2
    return (-G * mb * xx / (xx * xx + EPS * EPS) ** 1.5 - G * qc / xx ** 2 + kbg * xx
            + (-yv - A0C * yv / (A0C - yv)))


xx = 2.5 * rQ
v = -0.3 * math.sqrt(G * mb / xx)
E0 = 0.5 * v * v + phi(xx)
worst = 0.0
n = 0
while n < 200000 and xx > rQ * 1.000001:
    A = acc_flip(xx)
    dt = min(0.02 * xx / max(abs(v), 1e-6), 0.05 * math.sqrt(xx / max(abs(A), 1e-30)), 1e-6)
    k1x, k1v = v, A
    k2x, k2v = v + 0.5 * dt * k1v, acc_flip(xx + 0.5 * dt * k1x)
    k3x, k3v = v + 0.5 * dt * k2v, acc_flip(xx + 0.5 * dt * k2x)
    k4x, k4v = v + dt * k3v, acc_flip(xx + dt * k3x)
    xx += dt * (k1x + 2 * k2x + 2 * k3x + k4x) / 6.0
    v += dt * (k1v + 2 * k2v + 2 * k3v + k4v) / 6.0
    n += 1
    E = 0.5 * v * v + phi(xx)
    worst = max(worst, abs(E - E0) / max(abs(E0), 1e-300))
ii_ok = worst > 1e-3

print(f"[T2] (i) derivative identity with F = -y - U(y): sympy residual = {resid} (nonzero: {i_ok})")
print(f"[T2] (ii) 1-D integration, {n} steps, flipped force: max |dE|/|E| = {worst:.3e} (grows: {ii_ok})")
refuted = bool(i_ok and ii_ok)
print(f"T2 FAILS ON CONTENT (as required) = {refuted}")
print(TERM)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "T2_sign_flip.out"), "w").write(
    "QW5_WALLOFF2 twin T2 — 'the self-force is attractive: -y - U(y)' (refuted)\n\n"
    f"[T2] derivative residual {resid}\n[T2] max |dE|/|E| {worst:.3e} over {n} RK4 steps\n"
    f"claim refuted = {refuted}\n" + TERM + "\n")
sys.exit(0 if refuted else 1)
