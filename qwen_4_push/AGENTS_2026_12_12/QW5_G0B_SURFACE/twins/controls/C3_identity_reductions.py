#!/usr/bin/env python3
"""CONTROL C3 (must pass): the identity's reductions on a smooth synthetic witness.

(a) v = 0 reduces the identity to dQ/dt = 4 pi R^2 N Rdot + S (Reynolds at rest).
(b) A comoving boundary (v(R) = Rdot, S = 0) leaves the enclosed charge fixed.
Both to <= 1e-10 relative with a five-point time derivative and quadrature (the same
witness as QW5_G0B_POST's C2). Exit 0 iff so.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import sys

import numpy as np

sys.dont_write_bytecode = True

T = 1.0
Rfun = lambda tt: 1.0 * (1 - 0.25 * tt / T)
Rdot = -0.25 / T
sig = lambda tt: 0.45 * (1 - 0.10 * tt / T)
Nv0 = lambda rr, tt: np.exp(-rr ** 2 / (2 * sig(tt) ** 2)) * (1 + 0.2 * tt)
dNv0 = lambda rr, tt: Nv0(rr, tt) * (rr ** 2 * (-0.1 * 0.45) / sig(tt) ** 3 + 0.2 / (1 + 0.2 * tt))
Nco = lambda rr, tt: (1.0 / Rfun(tt)) ** 3 * np.exp(-rr ** 2 / (2 * Rfun(tt) ** 2))
vco = lambda rr, tt: Rdot * rr / Rfun(tt)


def quad(f, a, b):
    from scipy.integrate import quad as _q
    return float(_q(f, a, b, epsabs=1e-14, epsrel=1e-13, limit=400)[0])


def five(tt, dt, Q):
    return (Q(tt - 2 * dt) - 8 * Q(tt - dt) + 8 * Q(tt + dt) - Q(tt + 2 * dt)) / (12 * dt)


dt = T / 800
mx0, mxc, qv = 0.0, 0.0, []
for tt in np.linspace(0.1, 0.9, 17):
    Rv = Rfun(tt)
    Q0 = lambda ss: quad(lambda x: 4 * np.pi * x ** 2 * Nv0(x, ss), 0, Rfun(ss))
    S = quad(lambda x: 4 * np.pi * x ** 2 * dNv0(x, tt), 0, Rv)
    rhs = 4 * np.pi * Rv ** 2 * Nv0(Rv, tt) * Rdot + S
    mx0 = max(mx0, abs(five(tt, dt, Q0) - rhs) / max(abs(4 * np.pi * Rv ** 2 * Nv0(Rv, tt) * Rdot) + abs(S), 1e-30))
    Qc = lambda ss: quad(lambda x: 4 * np.pi * x ** 2 * Nco(x, ss), 0, Rfun(ss))
    rhs2 = 4 * np.pi * Rv ** 2 * (Nco(Rv, tt) * Rdot - Nco(Rv, tt) * vco(Rv, tt))
    mxc = max(mxc, abs(five(tt, dt, Qc) - rhs2) / max(abs(4 * np.pi * Rv ** 2 * Nco(Rv, tt) * Rdot), 1e-30))
    qv.append(Qc(tt))
drift = float(np.ptp(qv) / abs(np.mean(qv)))
ok = (mx0 <= 1e-10) and (mxc <= 1e-10) and (drift <= 1e-10)
print(f"C3a v=0 (Reynolds at rest): max rel residual = {mx0:.3e} (<= 1e-10)")
print(f"C3c comoving boundary: max rel residual = {mxc:.3e}; Q drift = {drift:.3e} (<= 1e-10 both)")
print(f"C3 synthetic reductions: {'PASS' if ok else 'FAIL'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
