#!/usr/bin/env python3
"""MEMKEY common: constants, the frozen class bands, the screen shape, the memory kernels.

Every input here is a committed record value or a named assumption:
  - class bands: closure_2026_12_08/ALT1_screen_alternation_g2_g6/RESULT.md (table)
  - T* = 4.22e-26 s^-2 and n = 0.7: deepseek_push/DR4_CLOSURE_2026_12_09/TVS1_RESULT.md,
    TSS1 addendum 1 (both footings meet all at n=0.7, T*=4.22e-26)
  - a0 canonical 9.3603e-11, alt 1.1312e-10 m/s^2: CONTEXT_BRIEF.md
  - Pal 4 r_h = 23 pc (brief), PAL1 mass Plummer a_m = s * r_h,l, s = 1 (PAL1_CRITERIA.md)
No fetch. No new data. This module computes; it grades nothing.
"""
import numpy as np

G = 6.67430e-11
MSUN = 1.989e30
KAU = 1.495978707e14  # 1 kAU in m
AU = 1.495978707e11   # 1 AU in m
PC = 3.0856775814913673e16

A0_CAN = 9.3603e-11
A0_ALT = 1.1312e-10

# The frozen template (TSS1 addendum 1, both footings at the same point)
N_TEMPLATE = 0.7
TSTAR = 4.22e-26  # s^-2

# ALT1's band table, log10 SI. (size/m, mass/kg, T=2GM/r^3 s^-2); state N=screen, L=boost
# SS: Mercury-Saturn; WB: 2-30 kAU, 0.5-2.5 Msun; Pal4; dwarfs (24); SPARC outermost
BANDS = {
    "SS":     dict(x=(10.76, 12.16), m=(30.30, 30.30), T=(-16.05, -11.86), state="N"),
    "WB":     dict(x=(14.48, 15.65), m=(30.00, 30.70), T=(-26.83, -22.61), state="L"),
    "Pal4":   dict(x=(17.61, 17.69), m=(34.34, 34.92), T=(-28.60, -27.78), state="N"),
    "dwarfs": dict(x=(18.57, 19.81), m=(35.77, 38.61), T=(-31.81, -29.03), state="L"),
    "SPARC":  dict(x=(19.52, 21.52), m=(38.00, 41.86), T=(-32.90, -29.83), state="L"),
}
ORDER = ["SPARC", "dwarfs", "Pal4", "WB", "SS"]  # increasing T (ALT1's table)


def t_of(x, m):
    """T = 2 G M / r^3 in log10, from log10 r/m and log10 M/kg."""
    return np.log10(2 * G) + m - 3 * x


def sigmoid(logT, logTstar, n):
    """S = 1 / (1 + (T/T*)^n), evaluated through logs to avoid overflow."""
    return 1.0 / (1.0 + 10.0 ** (n * (logT - logTstar)))


def gap_ratio(screen_logT, boost_logT):
    """Ratio of the key at a screen point to a boost point, in dex."""
    return screen_logT - boost_logT


def required_ratio(n, lo=0.02, hi=0.98):
    """Key ratio (screen/boost) that a sigmoid of exponent n needs, in dex."""
    # S<=lo needs y/y* >= (1/lo - 1)^(1/n); S>=hi needs y/y* <= (1/hi - 1)^(1/n)
    r = ((1.0 / lo - 1.0) / (1.0 / hi - 1.0)) ** (1.0 / n)
    return np.log10(r)


def transition_width(n, lo=0.02, hi=0.98):
    """log10 width of the 0.02..0.98 swing of a sigmoid of exponent n, dex."""
    return required_ratio(n, lo, hi)


def plummer_tidal_ceiling(logM, loga):
    """max over r of 2G M(<r)/r^3 for a Plummer of scale a: 2GM/a^3 (log10)."""
    return np.log10(2 * G) + logM - 3 * loga


def plummer_fmax(logM, loga):
    """Central coarse-grained phase-space density of a Plummer, log10 kg m^-3 (m/s)^-3.

    rho0 = 3M/(4 pi a^3); sigma0^2 = G M/(6 a) (Plummer's central 1-D? use the
    3-D central dispersion: sigma0^2 = G M/(6 a) is the 1-D variance; the
    3-D dispersion squared is 3x that.  We use the isotropic 3-D
    f0 = rho0 / (2 pi sigma_3d^2)^(3/2), sigma_3d^2 = G M/(2 a).
    Assumption: isotropic Plummer (PAL1's own model for Pal 4).
    """
    rho0 = np.log10(3.0) + logM - np.log10(4 * np.pi) - 3 * loga
    s2 = np.log10(G) + logM - np.log10(2) - loga   # sigma_3d^2 = GM/(2a)
    return rho0 - 1.5 * (np.log10(2 * np.pi) + s2)


def orbit_average_factor(e):
    """<T>/T_circ for a Kepler orbit: (1-e^2)^(-3/2)."""
    return (1 - e * e) ** -1.5


def pericentre_factor(e):
    """T_peri/T_circ = 1/(1-e)^3."""
    return (1 - e) ** -3.0


def main():
    print("MEMKEY common self-check")
    print(f"T* = {TSTAR:.3e} s^-2 ; n_template = {N_TEMPLATE}")
    for k in ORDER:
        b = BANDS[k]
        # cross-check the T band against the size/mass corners
        tlo = min(t_of(x, m) for x in b["x"] for m in b["m"])
        thi = max(t_of(x, m) for x in b["x"] for m in b["m"])
        print(f"{k:7s} state {b['state']}  T band {b['T']}  from corners ({tlo:.2f},{thi:.2f})")
    print("\nT/T* per class (band):")
    for k in ORDER:
        lo, hi = BANDS[k]["T"]
        print(f"  {k:7s} {10**(lo-np.log10(TSTAR)):.2e} .. {10**(hi-np.log10(TSTAR)):.2e}")
    print("\nrequired screen/boost key ratio (dex) and transition width:")
    for n in (0.7, 1.0, 1.5, 2.0, 3.0, 6.0, 8.0, 10.0, 16.0):
        print(f"  n={n:5.2f}  ratio {required_ratio(n):.3f} dex  width {transition_width(n):.3f} dex")
    print("\neccentric-orbit enhancements (WB):")
    for e in (0.0, 0.3, 0.5, 0.7, 0.9):
        print(f"  e={e:.1f}  <T>/T_circ {orbit_average_factor(e):8.3f}  T_peri/T_circ {pericentre_factor(e):10.1f}")


if __name__ == "__main__":
    main()
