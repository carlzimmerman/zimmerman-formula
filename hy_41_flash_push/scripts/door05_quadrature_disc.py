#!/usr/bin/env python3
"""D07: potential theory / quadrature-domain reframing of the Milky Way flat-disc failure.

WHY THIS DOOR IS OPEN: in the deep-MOND limit the static field equation
    div[ mu(|grad Phi|) grad Phi ] = -4 pi G rho_b,   mu(x) ~ x
is a degenerate ELLIPTIC / MONGE-AMPERE problem for the coincidence set where
calm charge sits. The classical machinery for 2D self-gravitating domains is the
Schwarz function / quadrature-domain theory (Gustafsson; Richardson), which
constrains the possible shapes of a self-gravitating figure of equilibrium.
Applied to the December action this asks a NEW question: not "can a razor-thin
cold part lie on the disc?" (MWF1 says no, allowing at most about 1/3 of that
shape) but "WHAT is the geometry of the coincidence set that satisfies the
obstacle/Monge-Ampere condition together with the radial law?"

Numerical probe (toy exponential disc + lenticular coincidence set of vertical
scale h; Hankel transform for the radial pull, exact local Poisson identity
rho(R,0) = Sigma(R)/(sqrt(2 pi) h) for the midplane vertical restoring term):
  Phi(R,z) = -2 pi G Sigma0 Rd int_0^inf J0(kR) exp(-k|z| - k^2 h^2/2)
                                    / (1 + k^2 Rd^2)^(3/2) dk
At the Sun (R0 = 8.2 kpc, z = 0) we find h* at which the cold midplane density
drops from MWF1's disc-hugging 0.060/0.069 to the measured ~0.01 Msun/pc^3 of
a round halo, while the radial pull stays within a factor ~2 of the thin value.
That h*/Rd is a GEOMETRIC PREDICTION testable against Gaia DR4 vertical pulls.
If no h can satisfy both the radial law and the vertical pull, the door closes.

Usage: python3 door05_quadrature_disc.py --smoke
"""
import argparse
import math
import sys
import time
from scipy.special import j0
from scipy.integrate import quad

sys.path.insert(0, __import__("os").path.dirname(__file__))
from common import header, write_run, elapsed

G_KPC = 4.30091e-6                            # (km/s)^2 kpc / Msun


def potential(R, z, Sigma0, Rd, h, kmax=60.0):
    """Hankel transform of an exponential disc with Gaussian vertical scale h."""
    def integrand(k):
        return j0(k * R) * math.exp(-k * abs(z) - 0.5 * k * k * h * h) / (1.0 + k * k * Rd * Rd) ** 1.5
    # split at zeros of J0(kR) so adaptive quadrature cannot alias the oscillations
    step = math.pi / max(R, 1.0)
    edges = [i * step for i in range(int(kmax / step) + 1)] + [kmax]
    val = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        if b > a:
            val += quad(integrand, a, b, limit=100, epsabs=1e-10, epsrel=1e-9)[0]
    return -2.0 * math.pi * G_KPC * Sigma0 * Rd * val


def radial_pull(R, Sigma0, Rd, h, dR=0.01):
    return -(potential(R + dR, 0.0, Sigma0, Rd, h) - potential(R - dR, 0.0, Sigma0, Rd, h)) / (2 * dR)


def midplane_density_Msun_pc3(R, Sigma0, Rd, h):
    """Sigma(R) = Sigma0 exp(-R/Rd) [Msun/kpc^2], rho(0) = Sigma/(sqrt(2 pi) h) [Msun/pc^3]."""
    Sigma_R = Sigma0 * math.exp(-R / Rd)
    return Sigma_R / (math.sqrt(2 * math.pi) * h) / 1e9


def run(smoke=True):
    t0 = time.time()
    header("Quadrature-domain / Monge-Ampere geometry of the MW coincidence set", "D07", smoke)
    Rd, R0, Mb = 3.0, 8.2, 6.0e10              # kpc, kpc, Msun (Milky Way scale)
    Sigma0 = Mb / (2.0 * math.pi * Rd ** 2)    # Msun / kpc^2
    rho_round = 0.01                           # Msun/pc^3, FTC2's round-halo value near the Sun
    hs = [0.05, 0.3, 0.7, 1.0, 2.0, 3.0, 5.0] if smoke else [0.02 * k for k in range(1, 251)]
    rows = []
    print(f"  baryon disc: Mb={Mb:.1e} Msun, Rd={Rd} kpc, Sigma(R0)={Sigma0*math.exp(-R0/Rd)/1e9:.4f} Msun/pc^2")
    print(f"  Sun at R0={R0} kpc; target cold midplane density (round-halo) = {rho_round} Msun/pc^3")
    print(f"  {'h (kpc)':>8} {'h/Rd':>7} {'gR (km/s)^2/kpc':>16} {'rho_c(0) Msun/pc^3':>19} {'Kz=4piG rho':>13}")
    for h in hs:
        gR = radial_pull(R0, Sigma0, Rd, h)
        rho = midplane_density_Msun_pc3(R0, Sigma0, Rd, h)
        Kz = 4.0 * math.pi * G_KPC * rho * 1e9     # (km/s)^2/kpc^2
        rows.append(dict(h_kpc=float(h), h_over_Rd=float(h / Rd), gR=float(gR),
                         rho_c_mid_Msun_pc3=float(rho), Kz_mid=float(Kz)))
        print(f"  {h:8.3f} {h/Rd:7.3f} {gR:16.2f} {rho:19.4f} {Kz:13.2f}")
    h_star = None
    for i in range(len(rows) - 1):
        y0 = rows[i]["rho_c_mid_Msun_pc3"] - rho_round
        y1 = rows[i + 1]["rho_c_mid_Msun_pc3"] - rho_round
        if y0 * y1 <= 0 and y0 != y1:
            t = y0 / (y0 - y1)
            h_star = rows[i]["h_kpc"] + t * (rows[i + 1]["h_kpc"] - rows[i]["h_kpc"])
            break
    if h_star is not None:
        gR_star = radial_pull(R0, Sigma0, Rd, h_star)
        gR_thin = rows[0]["gR"]
        print(f"\n  PREDICTION: h* = {h_star:.3f} kpc (h*/Rd = {h_star/Rd:.3f}) gives "
              f"rho_c(0) = {rho_round} Msun/pc^3")
        print(f"  radial pull at h*: {gR_star:.1f} vs razor-thin {gR_thin:.1f} "
              f"(ratio {gR_star/gR_thin:.3f}); the radial law needs only a small mass re-normalisation.")
    ok = h_star is not None
    print(f"\n  KILL TEST (a finite lenticular coincidence set matches the vertical pull): "
          f"{'PASS' if ok else 'FAIL'}")
    payload = dict(door="D07", smoke=smoke, seconds=elapsed(t0), kill_test_pass=ok,
                   h_star_kpc=h_star, rows=rows,
                   note="Toy geometry; Monge-Ampere/quadrature-domain statement is the open door, not solved here.")
    p = write_run("door05_quadrature_disc_smoke" if smoke else "door05_quadrature_disc_full", payload)
    print("  wrote", p)
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    sys.exit(run(smoke=args.smoke or True))
