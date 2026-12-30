#!/usr/bin/env python3
"""s10_roche_mond.py -- the MOND Hill/Roche radius for LTS3's galaxies in their cluster.

Door D-08 (02_OPEN_DOORS.md). Nothing is written.

LTS3/LTF1 put a galaxy of 3e10 or 1e11 Msun on orbits at 500 kpc in a static cluster:
5e14 Msun inside 1600 kpc, NFW, concentration 5, 6/7 of it cold.  GIC3's runs found that
the tide alone does not damage the mass inside 4/3 Re.  This script checks that with the
standard Hill/Roche estimate under the record's own force law.

In the deep-MOND regime the force of a mass m is g = sqrt(a0 G m)/r, i.e. the potential is
sqrt(a0 G m) ln r.  A circular orbit at R in a cluster of enclosed mass M has
Omega^2 = g_cl(R)/R.  The total tidal coefficient (gravity gradient + centrifugal) is
2 g_cl/R for a logarithmic potential (3 g_cl/R for Newton's 1/r^2).  Setting the galaxy's
own deep-MOND pull equal to the tide gives
        r_H(MOND) = R (m/M)^{1/4} / sqrt(2),
to be compared with Newton's Hill radius R (m/(3M))^{1/3}.
"""
import math

G = 4.30197e-6  # kpc (km/s)^2 / Msun
a0 = 3490.54  # (km/s)^2/kpc (alt; the difference from canonical is absorbed in X)

R200 = 1600.0
C = 5.0
rs = R200 / C


def nfw_mass(R, M200=5e14):
    x = R / rs
    norm = math.log(1 + C) - C / (1 + C)
    return M200 * (math.log(1 + x) - x / (1 + x)) / norm


def g_cluster(R):
    """Record's spherical law g = (g_N + sqrt(g_N^2 + 4 a0 g_N))/2."""
    gN = G * nfw_mass(R) / R ** 2
    return (gN + math.sqrt(gN * gN + 4 * a0 * gN)) / 2


def main():
    print("s10_roche_mond: MOND Hill/Roche radius vs the LTS3 held radii")
    print("cluster: 5e14 Msun inside 1600 kpc, NFW c=5, rs=%.0f kpc" % rs)
    for R in (500.0, 300.0, 150.0):
        M = nfw_mass(R)
        g = g_cluster(R)
        print("   R=%5.0f kpc : M(<R)=%.3e Msun, g_cluster=%.4g (km/s)^2/kpc = %.3f a0"
              % (R, M, g, g / a0))
        for m in (3e10, 1e11):
            rH1 = R * (m / M) ** 0.25
            rH_rot = rH1 / math.sqrt(3.0)  # Newton: gravity gradient 2g/R + Omega^2 = 3 g/R
            rH_mond = rH1 / math.sqrt(2.0)  # logarithmic potential: g/R + Omega^2 = 2 g/R
            rHill_N = R * (m / (3 * M)) ** (1.0 / 3.0)
            print("       m=%.0e Msun : MOND r_H = %.1f kpc (flat-curve tide, coeff 2); Newton Hill = %.2f kpc;"
                  " 4/3 Re = %.1f kpc"
                  % (m, rH_mond, rHill_N, (4 / 3) * (3.0 if m < 5e10 else 5.0)))
    print()
    print("LTS3's own hand statement: the heavier galaxy's push and wall are nil outside")
    print("about 205 kpc with all its charge, 145 kpc with half.  The MOND Hill radius is")
    print("~%.0f kpc at 500 kpc (heavier, flat-curve tide), i.e. ~4x smaller than 205 kpc." % (500 * (1e11 / nfw_mass(500)) ** 0.25 / math.sqrt(2)))
    print("The held radius is a binding radius, not a tidal one; the tide truncates the halo")
    print("well beyond 4/3 Re (the GIC3 reading), so 'tide alone keeps the inner mass' is consistent.")
    print("Caveat: in AQUAL the field is not a superposition; this is the flat-curve spherical estimate.")


if __name__ == "__main__":
    main()
