#!/usr/bin/env python3
"""s06_wall_vs_interface.py -- the 'wall' term b*S(D) is a bulk potential, not a surface energy.

Door D6/D10 (02_OPEN_DOORS.md). Nothing is written.

GRH6's full law (closure_2026_12_27/GRH6.../FROZEN_CRITERIA.md) adds to the energy
     - b S(D_k),   S = t^2 (3 - 2 t),  t = 2 D_k/D0 - 1 clipped to [0,1],   b = 0.0752.
S is the cubic Hermite smoothstep from 0 to 1 across the band D in [D0/2, D0];
its derivative is a bump of height 12/D0 * b = 3.05 (in units where E(D0)=0.08).

This script makes three points, all by direct computation:
  1. the wall term is a volume integral of a local function of D; nothing in it
     involves a gradient or a surface.  For the record's own halo profile D ~ 1/r
     the wall energy scales as r_edge^3, exactly like the push's energy, not as
     r_edge^2 like a surface tension;
  2. in the transition band the wall force dominates the push force by a factor
     ~ 40; b is a leading tuning, not a small correction;
  3. a genuine Ginzburg-Landau interface (gradient term + double well) has a
     surface tension sigma and an interface width xi.  We solve its 1D kink
     numerically and print sigma, xi, and the sigma needed to reproduce the
     record's b; nothing in that model predicts D0 or b.

If one wants a derived 'wall' (Door D6), this is the target to beat.
"""
import math

import numpy as np

D0 = 0.08 / 1.08
b = 0.0752


def S(D):
    t = np.clip(2.0 * D / D0 - 1.0, 0.0, 1.0)
    return t * t * (3.0 - 2.0 * t)


def dS(D):
    t = 2.0 * D / D0 - 1.0
    inside = (t > 0.0) & (t < 1.0)
    return np.where(inside, 12.0 * t * (1.0 - t) / D0, 0.0)


def U(D):
    return -D - np.log(1.0 - D)


def E(D):
    return np.where(D >= D0, D / (1.0 - D), 0.0)


def main():
    print("s06_wall_vs_interface: is the 'wall' a wall?")
    print("D0 = %.8f, b = %.4f" % (D0, b))
    print()
    print("1. values in the transition band")
    print("   %8s %10s %10s %12s %12s %12s %12s" % ("D/D0", "D", "S(D)", "b S(D)", "U(D)", "b dS(D)", "E(D)"))
    for f in (0.50, 0.60, 0.75, 0.90, 1.00):
        D = f * D0
        print("   %8.2f %10.6f %10.6f %12.6f %12.6f %12.6f %12.6f" % (f, D, S(D), b * S(D), U(D), b * dS(D), E(D)))
    print("   max b dS = %.4f  (at D=3D0/4)  vs  E(D0)=%.4f : wall force is %.1f times the push"
          % (np.max(b * dS(D0 * np.linspace(0.5, 1.0, 10001))), E(D0),
             np.max(b * dS(D0 * np.linspace(0.5, 1.0, 10001))) / E(D0)))
    print()
    print("2. a halo profile D(r) = D0 * (r_edge/r), r from r_edge/10 to r_edge (linear, not AQUAL)")
    # In the deep-MOND-ish outer part of a simple-mu halo the enclosed cold mass grows ~r,
    # so D ~ 1/r is a fair zeroth-order shape; the exact index does not change the scaling.
    for re in (1.0, 2.0, 4.0):
        r = np.geomspace(re / 10.0, re, 20000)
        D = D0 * (re / r)
        dV = 4 * np.pi * r * r * np.gradient(r)
        e_push = np.sum(U(D) * dV)
        e_wall = np.sum(b * S(D) * dV)
        print("   r_edge=%4.1f : int U dV = %.6f,  int bS dV = %.6f,  ratio wall/push = %.3f"
              % (re, e_push, e_wall, e_wall / e_push))
    print("   both scale with r_edge^3: the wall is a volume term.")
    print()
    print("3. a real Ginzburg-Landau interface, solved numerically:")
    # free energy  F = int [ (kappa/2) phi'^2 + (lam/4) phi^2 (1-phi)^2 ] dx, kappa=1
    # kink: phi = 1/(1+exp(-x/xi))?  For this quartic the exact kink is not logistic;
    # solve phi'' = dV/dphi with relaxation on a grid.
    lam = 1.0
    N = 4001
    L = 40.0
    x = np.linspace(-L, L, N)
    phi = 0.5 * (1.0 + np.tanh(x * 1.0))  # start from a tanh; relax
    dx = x[1] - x[0]
    dt = 0.2 * dx * dx
    for _ in range(int(4.0 / dt)):
        Vp = 0.5 * lam * phi * (1 - phi) * (1 - 2 * phi)  # d/dphi of (lam/4)phi^2(1-phi)^2
        lap = (np.roll(phi, -1) - 2 * phi + np.roll(phi, 1)) / dx ** 2
        phi = phi + dt * (lap - Vp)
        phi[0], phi[-1] = 0.0, 1.0
    dphi = np.gradient(phi, dx)
    dens = 0.5 * dphi ** 2 + 0.25 * lam * phi ** 2 * (1 - phi) ** 2
    trap = getattr(np, "trapezoid", None) or np.trapz
    sigma = trap(dens, x)
    width = trap(4 * phi * (1 - phi), x)  # standard interface width
    print("   kappa=1, lam=1: surface tension sigma = %.6f, width = %.4f (units of sqrt(kappa/lam))"
          % (sigma, width))
    print("   sigma scales as sqrt(kappa*lam): to fit the record's b=%.4f one needs" % b)
    print("   sqrt(kappa*lam) = %.4f (if sigma is identified with b times the push's energy scale)." % (b / sigma))
    print()
    print("Reading: the smoothstep is a bulk switch with no length; a real interface needs")
    print("two microscopic parameters (kappa, lam) whose ratio gives width and tension.")
    print("A door is to derive b and D0 from a Ginzburg-Landau potential of the calm order")
    print("parameter; as the record stands the word 'wall' is a name only.")


if __name__ == "__main__":
    main()
