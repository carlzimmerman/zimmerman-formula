#!/usr/bin/env python3
"""s07_medium_numbers.py -- the medium's own numbers: sound speed, 5.41, thresholds.

Door D7 (two-fluid / Landau reading) and audit finding F-I (5.41 is the DM/baryon ratio).
Nothing is written.

From the push's energy W(D) = -D - ln(1-D) and the action's normalization C = a0^2/(4 pi G):
    energy density eps(D) = C W(D),  pressure p(D) = C [D W'(D) - W(D)]
    c_s^2/c^2 = dp/deps = D W''(D)/W'(D) = 1/(1-D) = 1 + g/a0.
It is superluminal for every g >= 0 (NCC1 says the same for any smooth Q giving the law).
Consequences checked here:
  * the linear 'sound speed' of the medium cannot be the breaking speed: w_b/c_s ~ 2.4e-3;
  * a hydrodynamic shock interpretation of 'breaking' is unavailable; a gapped/roton
    or vortex critical velocity would be needed (Door D7);
  * the record's 5.41 is the concordance cold-DM/baryon ratio to <1%, not a
    number tied to rho_Lambda; the medium is a dark-matter density, not vacuum energy.
"""
import math

import numpy as np

c = 299792458.0
a0 = 9.3603e-11
D0 = 0.08 / 1.08
w_b = 750.0  # km/s
v_rest = 1.0 / 6.0  # line of rest, share of circular speed


def main():
    print("s07_medium_numbers: sound speed, 5.41, thresholds")
    print()
    print("1. c_s^2/c^2 = 1/(1-D) = 1 + g/a0 from W = -D - ln(1-D):")
    print("   %10s %10s %12s %12s" % ("D", "g/a0", "c_s/c", "1/c_s"))
    for Dv in (0.0, 0.01, 0.074074, 0.3, 0.8, 0.99):
        g = Dv / (1.0 - Dv)
        print("   %10.6f %10.6f %12.6f %12.6f" % (Dv, g, 1.0 / math.sqrt(1.0 - Dv), math.sqrt(1.0 - Dv)))
    print("   c_s/c >= 1 for every D: the effective medium is superluminal (a known price).")
    print()
    print("2. the breaking speed against the medium's scales:")
    print("   w_b/c = %.3e" % (w_b * 1e3 / c))
    print("   w_b/c_s at D=D0 ~ %.3e" % ((w_b * 1e3 / c) * math.sqrt(1.0 - D0)))
    print("   w_b against the circular speed of a 200 km/s galaxy: %.2f v_c" % (w_b / 200.0))
    print("   w_b against a 800 km/s cluster dispersion: %.2f sigma" % (w_b / 800.0))
    print("   the line of rest is 1/6 of the circular speed; w_b/2 = 375 km/s is not 1/6 of anything local.")
    print()
    print("3. 5.41 against the concordance baryon/dark ratio (Planck-like):")
    for h2b, h2c in ((0.02237, 0.1200), (0.0224, 0.1193), (0.0227, 0.1188)):
        print("   Omega_b h^2=%.5f Omega_c h^2=%.4f -> Omega_c/Omega_b = %.3f  (5.41 is %+.2f%%)"
              % (h2b, h2c, h2c / h2b, 100 * (5.41 / (h2c / h2b) - 1)))
    OmL = 0.685
    Ob = 0.0493
    Oc = 0.265
    print("   with-Omega values: Omega_c/Omega_b = %.3f;  Omega_Lambda/Omega_b = %.2f;  Omega_Lambda/(5.41 Omega_b) = %.2f"
          % (Oc / Ob, OmL / Ob, OmL / (5.41 * Ob)))
    print("   so the medium (5.41 rho_b) is the dark-matter-like density ~0.27 rho_crit,")
    print("   not the vacuum density rho_Lambda ~0.69 rho_crit.  a0 is tied to the latter")
    print("   by postulate; the abundance is tied to the former by a separate fit.")
    print()
    print("4. the two scales in one number: rho_Lambda c^2 / (a0^2/(4 pi G)) = 4 pi/kappa^2")
    print("   = 16 pi = %.4f for kappa=1/2." % (16 * math.pi))
    print("   a single field producing both would have to explain 16*pi.")


if __name__ == "__main__":
    main()
