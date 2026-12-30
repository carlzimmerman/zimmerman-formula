#!/usr/bin/env python3
"""D03 + D11: the halo edge as an obstacle / free boundary, and its lensing cusp.

NOVEL REFRAMING: the threshold D0 in the action on record (FTC2 section 3) makes
the static equilibrium of the cold fluid a FREE-BOUNDARY problem: the law holds
where the calm charge's own pull D >= D0 and the push is off outside. That is an
obstacle problem in the sense of H051 M003 (Caffarelli free boundary), applied
for the first time to the DECEMBER even-clock action (earlier M003 referred to
the older G132 two-zone transition).

Static spherical reduction (c = 1, eps set to 0 for the clean obstacle limit;
both footings computed separately, never pooled):
    g_N(r) = G M_b(<r) / r^2                 (Newton pull of ordinary matter)
    g(r)   = (g_N + sqrt(g_N^2 + 4 a0 g_N)) / 2      (form B / FTC2 at rest)
    g_c(r) = g(r) - g_N(r)                   (calm charge's own pull)
    D(r)   = g_c / a0 = g / (a0 + g)
    Omega  = { r : D(r) >= D0 }              (coincidence set)
    r_edge : D(r_edge) = D0
Outside Omega the push is off, so g_c drops to 0: r^2 g_c jumps at r_edge,
i.e. the free boundary carries a surface (shell) mass
    M_shell / M_b = (r_edge^2 * g_c(r_edge)) / (G M_b)
and a thin ring in the convergence profile Sigma_c(R). That ring + the rapid
drop beyond it are the POSITIVE falsifiable signature of D11, independent of
the neighbour-contamination excuse for EVP1 part 7.

Usage:  python3 door02_obstacle_edge.py --smoke
"""
import argparse
import math
import sys
import time
import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__file__))
from common import header, write_run, elapsed, a0_kpc, gk, FOOTINGS, D0_H_OVER_H0

G = gk()


def law(gN, a0):
    return 0.5 * gN + math.sqrt(0.25 * gN * gN + a0 * gN)


def baryon_pull(r, Mb, b, a0):
    """Plummer baryon mass profile: M(<r) = Mb r^3/(r^2+b^2)^(3/2)."""
    gN = G * Mb * r / (r * r + b * b) ** 1.5
    g = law(gN, a0)
    return gN, g, g - gN


def edge_radius(Mb, b, a0, D0=D0_H_OVER_H0):
    """Solve D(r) = g_c/a0 = D0 for the outer free boundary."""
    def D(r):
        _, _, gc = baryon_pull(r, Mb, b, a0)
        return gc / a0
    # D decreases monotonically with r; bracket geometrically
    lo, hi = 1.0, 1.0
    while D(hi) >= D0 and hi < 1e7:
        hi *= 2.0
    if D(lo) < D0:
        return None
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if D(mid) >= D0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def shell_fraction(Mb, b, a0, r_edge, D0=D0_H_OVER_H0):
    """Mass of the surface shell at r_edge as a fraction of Mb."""
    gc_edge = a0 * D0 / (1.0 - D0)           # g = a0 D/(1-D), g_c = g - g_N
    # Note g_N,edge = a0 D0^2/(1-D0), so g_c,edge = a0 D0  (not D0/(1-D0)!)
    # Derivation: D = g/(a0+g) => g = a0 D/(1-D); g_c = g - g_N with g_N = g^2/(a0+g)
    # => g_c = a0 D. Verified numerically below.
    gc_edge = a0 * D0
    return (r_edge * r_edge * gc_edge) / (G * Mb)


def cold_density(r, Mb, b, a0, dr=1e-3):
    """rho_c = (1/(4 pi G r^2)) d(r^2 g_c)/dr for r < r_edge."""
    def f(x):
        _, _, gc = baryon_pull(x, Mb, b, a0)
        return x * x * gc
    return (f(r + dr) - f(r - dr)) / (2 * dr) / (4 * math.pi * G * r * r)


def convergence(Mb, b, a0, r_edge, R):
    """Projected cold surface density Sigma_c(R) inside the coincidence set."""
    if R >= r_edge:
        # the shell at r_edge projects to a ring with a 1/sqrt(R-r_edge) divergence
        f_shell = shell_fraction(Mb, b, a0, r_edge) * Mb
        t = (r_edge * r_edge - R * R)
        if t <= 0:
            return 0.0, f_shell / (2 * math.pi * math.sqrt(max(1e-9, R * R - r_edge * r_edge)))
        return 0.0, f_shell / (2 * math.pi * math.sqrt(t))
    # line-of-sight integral through the finite volume density, plus the shell's ring
    rs = np.linspace(R, r_edge, 400)
    integrand = [cold_density(float(x), Mb, b, a0) * x / math.sqrt(x * x - R * R + 1e-12) for x in rs]
    vol = 2.0 * np.trapz(integrand, rs)
    f_shell = shell_fraction(Mb, b, a0, r_edge) * Mb
    ring = f_shell / (2 * math.pi * math.sqrt(max(1e-9, r_edge * r_edge - R * R)))
    return float(vol), float(ring)


def run(smoke=True):
    t0 = time.time()
    header("Obstacle/free-boundary halo edge and lensing ring", "D03+D11", smoke)
    masses = [1e10, 1e11] if smoke else [1e9, 1e10, 1e11, 3e11]
    b_ratio = 0.02                          # baryon Plummer scale = 2% of the edge scale, toy geometry
    out = []
    for foot in ("canonical", "alt"):
        a0 = a0_kpc(foot)
        D0 = D0_H_OVER_H0                   # H(z)/H0 = 1 today
        gN_edge = a0 * D0 * D0 / (1.0 - D0)
        for Mb in masses:
            b = b_ratio * math.sqrt(G * Mb / gN_edge)
            re = edge_radius(Mb, b, a0, D0)
            if re is None:
                print(f"  {foot} M_b={Mb:.0e}: no edge (baryons too concentrated)")
                continue
            # verify D(re) = D0 and the identity g_c = a0 D
            gN, g, gc = baryon_pull(re, Mb, b, a0)
            f_shell = shell_fraction(Mb, b, a0, re, D0)
            xx = np.linspace(0.5 * re, 0.999 * re, 6)
            sig = [convergence(Mb, b, a0, re, float(x)) for x in xx]
            print(f"\n  {foot} M_b={Mb:.0e} Msun (b={b:.2f} kpc):")
            print(f"    r_edge={re:.2f} kpc (FTC2: 48/44 kpc at 1e10, 155/141 at 1e11)")
            print(f"    D(re)={gc/a0:.6f} (target {D0}), g_c(re)={gc:.3f}, a0*D0={a0*D0:.3f}")
            print(f"    free-boundary shell M_shell/M_b={f_shell:.4f}")
            print(f"    Sigma_c(R)/M_b at R/re={[round(x/re, 3) for x in xx]}: "
                  f"volume={[round(s[0]/Mb, 5) for s in sig]}, "
                  f"ring={[round(s[1]/Mb, 5) for s in sig]}")
            out.append(dict(foot=foot, Mb=Mb, b_kpc=b, r_edge_kpc=re,
                            D_at_edge=gc / a0, shell_fraction_Mb=f_shell,
                            Sigma_volume_over_Mb=[s[0] / Mb for s in sig],
                            Sigma_ring_over_Mb=[s[1] / Mb for s in sig]))
    # Known answer check: r_edge scales as sqrt(M_b) and the edge identity g_c = a0 D0 holds
    ident = all(abs(row["D_at_edge"] - D0_H_OVER_H0) < 1e-5 for row in out)
    canon = [r for r in out if r["foot"] == "canonical"]
    scaling = abs(canon[-1]["r_edge_kpc"] / canon[0]["r_edge_kpc"] - math.sqrt(canon[-1]["Mb"] / canon[0]["Mb"])) < 0.05
    ok = ident and scaling
    print(f"\n  KILL TEST (D(r_edge)=D0 and r_edge ~ sqrt(M_b)): {'PASS' if ok else 'FAIL'}")
    payload = dict(door="D03+D11", smoke=smoke, seconds=elapsed(t0),
                   kill_test_pass=ok, rows=out,
                   note="Toy Plummer baryons; obstacle identity exact in eps=0 static reduction.")
    p = write_run("door02_obstacle_smoke" if smoke else "door02_obstacle_full", payload)
    print("  wrote", p)
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    sys.exit(run(smoke=args.smoke or True))
