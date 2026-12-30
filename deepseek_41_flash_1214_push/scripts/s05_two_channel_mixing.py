#!/usr/bin/env python3
"""s05_two_channel_mixing.py -- the two-sector mixing model behind the law and kappa=1/2.

Door D1 (02_OPEN_DOORS.md), after astra_63_push/day19/THERMAL.md.

The model (written there, not derived from the action):
  * two independent blocks of N three-vectors; fixed drive g mixes N copies of a vector
    of length g by a random orthogonal map in 3N dimensions; an independent vacuum block
    has total squared norm N b^2; the readout is the excess of the two transverse
    channels:  s(g) = E[sqrt(|P A|^2 + g^2 |P Z|^2) - |P A|] / E[|P Z|].
  * In the many-channel limit (N -> infinity) the exact integral is
        s(g) = (3/2) int_0^1 sqrt(b^2(1-t) + g^2 t) dt - b = g^2/(g+b).
  * With the thermal identification E|A| = cH_Lambda/(2 pi), the Gaussian moment
    E|A| = b sqrt(8/(3 pi)) gives a0 = b and kappa = 1/2.
  * At finite N the model predicts TWO transition scales:
        a_high/a_deep = 1 - 1/(3N),     a_deep = a_high/(1 - 1/(3N)).

This script:
  1. checks the exact integral;
  2. Monte-Carlos s(g) at finite N (uniform unit vectors in R^{3N});
  3. prints the finite-N endpoint ratio and the N implied by the two footings;
  4. flags the coincidence N~1.93 ~ 2 (ratio 1.2 vs alt/canonical 1.2085) as a question,
     not a claim.

Nothing is written.
"""
import math

import numpy as np

rng = np.random.default_rng(20261230)


def exact_integral(g, b=1.0, n=20000):
    t = (np.arange(n) + 0.5) / n
    return 1.5 * np.mean(np.sqrt(b * b * (1 - t) + g * g * t)) - b


def mc_kernel(N, b, g, M=60000):
    """A = sqrt(N) b * first 3 coords of a uniform unit vector in R^{3N};
       Z = sqrt(N) * first 3 coords of another; P projects onto coords 1,2."""
    u = rng.normal(size=(M, 3 * N))
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    A = np.sqrt(N) * b * u[:, :3]
    v = rng.normal(size=(M, 3 * N))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    Z = np.sqrt(N) * v[:, :3]
    PA = np.hypot(A[:, 1], A[:, 2])
    PZ = np.hypot(Z[:, 1], Z[:, 2])
    return float(np.mean(np.sqrt(PA * PA + g * g * PZ * PZ) - PA) / np.mean(PZ))


def main():
    print("s05_two_channel_mixing: the two-block random-mixing model")
    print()
    print("1. exact integral vs g^2/(g+b), b=1:")
    worst = 0.0
    for g in (0.1, 0.5, 1.0, 2.0, 10.0):
        num = exact_integral(g)
        ex = g * g / (g + 1.0)
        worst = max(worst, abs(num - ex))
        print("   g=%5.2f  integral=%.8f  g^2/(g+b)=%.8f  diff=%+.2e" % (g, num, ex, num - ex))
    print("   max |diff| = %.2e -> exact identity" % worst)
    print()
    print("2. Monte-Carlo kernel at finite N (b=1):")
    print("   %4s %8s %10s %10s %10s" % ("N", "g", "s(g)", "g^2/(g+b)", "s/exact-1"))
    for N in (1, 2, 4, 16, 64):
        for g in (0.5, 1.0, 3.0):
            s = mc_kernel(N, 1.0, g, M=30000)
            ex = g * g / (g + 1.0)
            print("   %4d %8.2f %10.5f %10.5f %+10.4f" % (N, g, s, ex, s / ex - 1))
    print()
    print("3. finite-N two-scale ratios (table of astra_63 day19/THERMAL.md):")
    for N in (1, 2, 4, 64):
        ratio = 1.0 / (1.0 - 1.0 / (3.0 * N))
        print("   N=%3d  a_deep/a_high = %.6f   (a_high/a_deep = %.6f)" % (N, ratio, 1.0 / ratio))
    rc = 1.1312e-10 / 9.3603e-11
    Nimp = 1.0 / (3.0 * (1.0 - 1.0 / rc))
    print()
    print("4. the two footings as a finite-N ratio:")
    print("   alt/canonical = %.4f" % rc)
    print("   model N=2 gives 1.2000  (difference %.2f%%)" % (100 * (1.2 / rc - 1)))
    print("   N implied by the observed ratio = %.3f  (~2, but not 2)" % Nimp)
    print()
    print("Reading: the model's one free integer N interpolates continuously between")
    print("the simple-mu law (N=inf) and strongly two-scale kernels (N=1,2).  Two")
    print("questions the record never asked: (a) fit the full finite-N kernel to SPARC")
    print("(does N=inf win?); (b) can the two 'footings' be N~2 vs N>64 rather than a")
    print("choice of rho?  Until one of those is done the 1.2 vs 1.2085 match is a")
    print("coincidence, not evidence.  The thermal step E|A|=cH/(2pi) is the other")
    print("unproved input; the script does not test it.")


if __name__ == "__main__":
    main()
