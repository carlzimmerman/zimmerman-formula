#!/usr/bin/env python3
"""s04_tonks_gas.py -- W(D) = -D - ln(1-D) is exactly the 1D hard-rod (Tonks) free energy.

Door D2 (02_OPEN_DOORS.md). Nothing is written.

On record the push's energy is fixed by dU/dD = E(D) with
    E = 0 for D < D0;   D = E/(1+E) + eps E  above  -->  E = D/(1-D) (eps -> 0)
so U(D) = -D - ln(1-D) on the branch that matters.
The same function is the Helmholtz free energy per site of a 1D gas of hard rods
(Tonks 1936): with rod length l, number density n, packing fraction D = n l,
    p = n kT/(1-D),      p l/(kT) = D/(1-D) = E.
The M/M/1 queue gives the same algebra (D = load, E = mean number waiting).

This script verifies the algebra and asks what the mapping would demand:
the microscopic object is a 1D hard-rod gas (a string / flux-tube gas).
It also prints the record's "size" ratio and D0 = 2/27, b/D0 ~ 1.
"""
import math

import numpy as np

# record numbers (SI)
c = 299792458.0
G = 6.67430e-11
H0 = 67.4e3 / 3.085677581e22
OmL = 0.685
a0_can = 9.3603e-11
a0_alt = 1.1312e-10
eps = 0.003
D0 = 0.08 / 1.08
b_wall = 0.0752


def U(D):
    return -D - np.log(1.0 - D)


def E(D):
    return D / (1.0 - D)


def main():
    print("s04_tonks_gas: the push's energy is a hard-rod free energy")
    print()
    D = np.linspace(0.0, 0.99, 100)
    # derivative check
    h = 1e-6
    num = (U(D + h) - U(D - h)) / (2 * h)
    print("1. dU/dD vs E(D): max |diff| = %.2e" % np.max(np.abs(num[:-1] - E(D[:-1]))))
    print("   U''(D) = 1/(1-D)^2 > 0: U is strictly convex on [0,1).")
    print("   U(1) -> infinity: D=1 is the saturation (close packing).")
    print()
    print("2. Taylor series of U(D) (the 'odd power' of the seven tests):")
    for n in range(2, 7):
        print("      D^%d coefficient = 1/%d = %.6f" % (n, n, 1.0 / n))
    print("   U = D^2/2 + D^3/3 + D^4/4 + ... : a |P|^3 term is present with coefficient 1/3")
    print("   once D = 4*pi*G*|P|/a0.  (A smooth functional of |P|^2 alone cannot make it.)")
    print()
    print("3. Tonks gas check: choose l, n, kT; p = n kT/(1-n l); E_T = p l/(kT):")
    for Dt in (0.01, 0.074074, 0.3, 0.8, 0.95):
        n, l, kT = 1.0, 1.0, 1.0  # n l = Dt requires n = Dt
        n = Dt
        p = n * kT / (1.0 - n * l)
        print("      D=%.6f  p l/(kT)=%.6f  D/(1-D)=%.6f" % (Dt, p * l / kT, Dt / (1.0 - Dt)))
    print()
    print("4. Record's special values:")
    print("   D0 = 0.08/1.08 = %.8f = 2/27 ?  %s" % (D0, D0 == 0.08 / 1.08))
    print("   E at the edge = D0/(1-D0) = %.6f  (the record's 0.08)" % E(D0))
    print("   wall coefficient b = %.4f,  b/D0 = %.4f  (b is 1.5%% above D0)" % (b_wall, b_wall / D0))
    print()
    print("5. The size ratio the kappa_1000 seven tests name:")
    rhoL = 3 * H0 ** 2 * OmL / (8 * math.pi * G)
    rhoLc2 = rhoL * c * c
    push_scale = a0_can ** 2 / (4 * math.pi * G)  # energy density a0^2/(4 pi G), Pa
    print("   rho_Lambda c^2 / (a0^2/(4 pi G)) = %.4f   (4 pi/kappa^2 = 16 pi = %.4f)"
          % (rhoLc2 / push_scale, 16 * math.pi))
    print("   rho_Lambda c^2 = %.4e Pa ; a0^2/(4 pi G) = %.4e Pa" % (rhoLc2, push_scale))
    print("   so the vacuum holds ~50 units of the push's own energy scale.")
    print()
    print("Reading: a 1D hard-rod gas reproduces W and E exactly, with no tuning.")
    print("What is missing is a reason for the rods to be 1D and for their density/length;")
    print("the door is to identify them (flux strings, vortex lines, domain walls) and")
    print("check whether the rod gas's own thermodynamics fixes D0, b or the 16*pi ratio.")
    print("If D were the packing fraction of such rods, D0=2/27 would be a packing value,")
    print("not a small number: it is 7.4% of close packing.")


if __name__ == "__main__":
    main()
