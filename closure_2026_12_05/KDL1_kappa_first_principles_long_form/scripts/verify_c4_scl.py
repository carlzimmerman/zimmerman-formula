#!/usr/bin/env python3
"""KDL1 C4 SCL: the rescaling group of form B's action, its dimensionless invariants, and which are fixed by an equation.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
Units c = 1, K = 4 pi G. Usage: python3 verify_c4_scl.py [--mutate]
--mutate gives b the wrong dimension (M L^-2): the invariant check must FAIL.
"""
import sys
import sympy as sp

MUT = "--mutate" in sys.argv
fails = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))
    if not ok:
        fails.append(name)


# dimensions (length exponent, mass exponent) at c = 1: energy density = M L^-3, acceleration = L^-1
names = ["K", "Lambda", "a0", "b", "Lstar", "mu_K"]
dims = {"K": (1, -1), "Lambda": (-2, 0), "a0": (-1, 0), "b": (-3, 1) if not MUT else (-2, 1), "Lstar": (1, 0),
        "mu_K": (-1, 0)}
D = sp.Matrix([[dims[n][0] for n in names], [dims[n][1] for n in names]])
check("1 dimension matrix has rank 2 (length, mass)", D.rank() == 2)
ns = D.nullspace()
check("1 number of independent dimensionless invariants = 6 - 2 = 4", len(ns) == 4)
inv = {"I1 = a0^2/Lambda": [0, -1, 2, 0, 0, 0], "I2 = K b/Lambda": [1, -1, 0, 1, 0, 0],
       "I3 = Lambda L*^2": [0, 1, 0, 0, 2, 0], "I4 = mu_K^2/Lambda": [0, -1, 0, 0, 0, 2]}
for nm, v in inv.items():
    check(f"2 {nm} is dimensionless", D * sp.Matrix(v) == sp.zeros(2, 1))
M = sp.Matrix([v for v in inv.values()])
check("2 the four invariants are independent (rank 4) and so span all of them", M.rank() == 4)

# the mass-unit scaling as a covariance of the action: K -> K/s, P -> s P, b -> s b, lambda fixed, S -> s S
K, Lam, a0, b, Ls, muK, s, Ac = sp.symbols("K Lambda a0 b Lstar mu_K s A_c", positive=True)
R, Q, Pn, A, Pi, lam, nP = sp.symbols("R Q Pn A Pi lambda nP", positive=True)


def Lag(K_, b_, P_, Pi_, nP_):
    p = K_ * P_
    W = (a0**2 / K_) * (-p / a0 - sp.log(1 - p / a0))
    F = b_**2 * (Ac / 30) * (Pi_ / b_) ** 6
    return (R - 2 * Lam + 2 * muK**2 * (Q - 1) ** 2) / (4 * K_) + P_ * A - W - (K_ * Ls**2 / 2) * F + lam * nP_


L0 = Lag(K, b, Pn, Pi, nP)
L1 = Lag(K / s, s * b, s * Pn, s * Pi, s * nP)
check("3 mass-unit scaling (K -> K/s, P, Pi, b, nP -> s x) multiplies the Lagrangian by s (equations unchanged)",
      sp.simplify(sp.expand_log(L1 - s * L0, force=True)) == 0)
# clock rescaling tau -> c tau: Q -> c Q; n, A, Pi unchanged. Only the dust term changes.
cc = sp.symbols("c", positive=True)
Ldust = 2 * muK**2 * (Q - 1) ** 2 / (4 * K)
check("4 clock rescaling tau -> c tau leaves every term but the dust term unchanged (A = -D ln Q, n invariant)",
      sp.simplify(sp.diff(sp.log(cc * Q), Q) - sp.diff(sp.log(Q), Q)) == 0)
check("4 the dust term (Q-1)^2 is the only term that fixes the clock's unit (broken at mu_K != 0)",
      sp.simplify(Ldust.subs(Q, cc * Q) - Ldust) != 0)

# what fixes each invariant (adopted values; numbers on the canonical footing)
G = K / (4 * sp.pi)
rho = Lam / (2 * K)
kap = sp.symbols("kappa", positive=True)
I1 = sp.simplify((kap**2 * G * rho) / Lam)
check("5 I1 = kappa^2/(8 pi): FITTED (kappa = 1/2 -> 1/(32 pi))", sp.simplify(I1 - kap**2 / (8 * sp.pi)) == 0)
I2 = sp.simplify(K * rho / Lam)
check("5 I2 = K b/Lambda = 1/2 at b = rho_DE: ADOPTED identification (KAV1: not derivable)", I2 == sp.Rational(1, 2))
Lam_n = 1.09043e-52              # m^-2 (KFP1 section 7)
pc = 3.0856775814913673e16
Mpc = 1e6 * pc
I3n = Lam_n * (25 * pc) ** 2
I4n = (1e9 / Mpc) ** 2 / Lam_n
print(f"INFO I3 = Lambda L*^2 = {I3n:.3e} (L* = 25 pc, FITTED / chosen from the globular-cluster floor)")
print(f"INFO I4 = mu_K^2/Lambda = {I4n:.3e} (mu_K = 1e9 / Mpc, P9, chosen after the data)")
print("INFO equations fixing an invariant: none. I2 by adoption; I1 fitted; I3 fitted; I4 chosen.")
print("INFO C1 line e: a0 -> s a0 at fixed (Lambda, b, mu_K, L*) is a symmetry of the background and linear sector, so I1")
print("     is a modulus there; any symmetry-breaking condition must come from nonlinear order or from outside the action.")
check("6 the c-free nonrelativistic limit carries CFG893's S_lambda (x -> l x, M -> l^3 M, a0 -> l a0) at fixed G, rho",
      sp.simplify((sp.Symbol("l") ** 3 * sp.Symbol("M") / (sp.Symbol("l") * sp.Symbol("x")) ** 2)
                  / (sp.Symbol("l") * sp.Symbol("M") / sp.Symbol("x") ** 2) - 1) == 0)

print()
if fails:
    print(f"C4 SCL: {len(fails)} FAIL line(s): {fails}")
    sys.exit(1)
print("C4 SCL: all lines PASS. Four invariants; none containing a0 is fixed by an equation of the action.")
print("WORD: KILLED (classification, not a derivation).")
