#!/usr/bin/env python3
"""Shared machinery for the D03 + D11 wave-1 lane.

The exact FTC2 static law, in the exact form FTC2 section 3 writes it:
    g_N = g^2/(a0+g) - eps g          (baryon-only pull, on the calm branch)
    D   = g_c/a0 = g/(a0+g) + eps g/a0
    g_c = a0 g/(a0+g) + eps g
Solved for g given g_N by   (1-eps) g^2 - (eps a0 + g_N) g - a0 g_N = 0.

The exact in-plane field of a razor-thin axisymmetric disc:
    g_R(R) = -2 pi G int_0^inf k J1(kR) Stilde(k) dk,   Stilde(k) = int_0^inf J0(kR) Sigma(R) R dR
which for an exponential disc equals the Freeman (1970) closed form
    v_c^2(R) = 4 pi G Sigma0 Rd y^2 [I0(y)K0(y) - I1(y)K1(y)],  y = R/(2 Rd),  g_R = v_c^2/R.
Both are checked against a 2-D FFT convolution with the point-mass kernel (x,y)/r^3 in the
scripts; the three agree to 1e-6 where the grid resolves the disc.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* are FITTED;
footings canonical / alt are never pooled; cold dark energy is a gravitating field component,
never a particle.
"""
import json
import math
import os

import numpy as np
from scipy.special import ellipe, ellipk, i0, i1, ive, k0, k1, kve, j0, j1

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- constants
C = 299792458.0
G_SI = 6.67430e-11
KPC = 3.0856775814913673e19          # m
MPC = 1000.0 * KPC
GK = 4.30091e-6                      # 4 pi G in (km/s)^2 kpc / Msun
H0 = 67400.0 / MPC                   # s^-1, H0 = 67.4 km/s/Mpc
OMEGA_M = 0.315
OMEGA_L = 0.685

A0 = {"canonical": 9.360324825e-11 * KPC / 1e6,     # (km/s)^2 / kpc
      "alt": 1.131203541e-10 * KPC / 1e6}

D0 = 0.0741                          # D0 = 0.0741 H(z)/H0, today
EPS = 0.003
FOOTINGS = ("canonical", "alt")

RUNS = os.path.join(HERE, "runs")


def a0_kpc(foot):
    return A0[foot]


# ---------------------------------------------------------------- the law
def g_from_gN(gN, a0, eps=0.0):
    """Total pull g from the baryon-only pull gN on the calm branch."""
    if gN <= 0.0:
        return 0.0
    A = 1.0 - eps
    B = -(eps * a0 + gN)
    Cq = -a0 * gN
    return (-B + math.sqrt(B * B - 4.0 * A * Cq)) / (2.0 * A)


def D_of_g(g, a0, eps=0.0):
    return g / (a0 + g) + eps * g / a0


def gc_of_g(g, a0, eps=0.0):
    return a0 * g / (a0 + g) + eps * g


def g_from_D(D, a0, eps=0.0):
    """Invert D = g/(a0+g) + eps g/a0  ->  g."""
    if eps == 0.0:
        return a0 * D / (1.0 - D) if D < 1.0 else float("inf")
    A = eps
    B = 1.0 + eps - D
    Cq = -D
    u = (-B + math.sqrt(B * B - 4.0 * A * Cq)) / (2.0 * A)
    return a0 * u


def gN_of_D(D, a0, eps=0.0):
    """Baryon pull required at a point where the calm charge sits at D."""
    g = g_from_D(D, a0, eps)
    return g - a0 * D


def E_of_D(D, eps=0.0):
    """Invert D = E/(1+E) + eps E  for E (the correct inverse, not a perturbation)."""
    if D <= 0.0:
        return 0.0
    if eps == 0.0:
        return D / (1.0 - D) if D < 1.0 else float("inf")
    B = 1.0 + eps - D
    return (-B + math.sqrt(B * B + 4.0 * eps * D)) / (2.0 * eps)


def D_of_E(E, eps=0.0):
    return E / (1.0 + E) + eps * E


def E_lambda(D, lam, w=0.01, D0v=D0):
    """Smoothed branch (Addendum A0): E_lam(D0) = D0 + lam (E0 - D0)."""
    E0 = D0v / (1.0 - D0v)
    if D < D0v:
        return 0.0
    sharp = D / (1.0 - D)
    return sharp - (1.0 - lam) * (E0 - D0v) * math.exp(-(D - D0v) / w)


# ---------------------------------------------------------------- thin-disc fields
def disc_gN_exact(R, Mb, Rd):
    """Exact in-plane field of a razor-thin exponential disc (Freeman 1970).

    Evaluated with the exponentially scaled Bessel functions ive/kve so that i0*K0 does not
    overflow/underflow to NaN at large y.
    """
    y = R / (2.0 * Rd)
    Sig0 = Mb / (2.0 * math.pi * Rd * Rd)
    f = ive(0, y) * kve(0, y) - ive(1, y) * kve(1, y)
    return 4.0 * math.pi * GK * Sig0 * Rd * y * y * f / R


def disc_gN_ringsum(R, Mb, Rd):
    """Same field from the Hankel representation (independent of the Freeman closed form).

    g_R(R) = -2 pi G int_0^inf k J1(kR) Stilde(k) dk,  Stilde(k) = (M/2pi)(1+(k Rd)^2)^(-3/2),
    integrated in segments of half a Bessel period so the oscillations cannot alias.
    """
    from scipy.integrate import quad

    def St(k):
        return (Mb / (2.0 * math.pi)) * (1.0 + (k * Rd) ** 2) ** -1.5

    step = math.pi / max(R, 1e-9) * 0.5
    kmax = 3000.0
    n = int(min(kmax / step, 4000))
    edges = np.linspace(0.0, kmax, n + 1)
    tot = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        tot += quad(lambda k: k * j1(k * R) * St(k), a, b, limit=50,
                    epsabs=1e-14, epsrel=1e-11)[0]
    return -2.0 * math.pi * GK * tot


def disc_gN_hankel(R, Mb, Rd, kmax=None, nseg=None):
    """Same field from the Hankel representation, for the cross-check."""
    from scipy.integrate import quad
    Sig_tilde = lambda k: (Mb / (2.0 * math.pi)) * (1.0 + (k * Rd) ** 2) ** -1.5
    step = math.pi / max(R, 1e-6) * 0.5
    kmax = kmax or min(4000.0, 60.0 / Rd + 40.0 / max(R, 1e-6))
    n = int(min(kmax / step, 6000))
    edges = np.linspace(0.0, kmax, n + 1)
    tot = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        tot += quad(lambda k: k * j1(k * R) * Sig_tilde(k), a, b, limit=60,
                    epsabs=1e-14, epsrel=1e-10)[0]
    return -2.0 * math.pi * GK * tot


def disc_field_fft(Sig, L, N):
    """Exact in-plane field of a razor-thin disc on a Cartesian grid.

    g = -G * conv(Sigma, (x,y)/r^3);  in 2-D Fourier space the kernel symbol is
    -2 pi i (k/|k|), so  ghat = -2 pi G i (k/|k|) Sigmahat.
    Returns (x, gx, gy).
    """
    x = np.arange(N) * 2.0 * L / N - L
    dx = x[1] - x[0]
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    kmag = np.sqrt(KX * KX + KY * KY)
    kmag[0, 0] = 1.0
    Sg = np.fft.fft2(Sig)
    pref = -2.0 * math.pi * GK * 1j
    gx = np.real(np.fft.ifft2(pref * KX / kmag * Sg))
    gy = np.real(np.fft.ifft2(pref * KY / kmag * Sg))
    return x, gx, gy


# ---------------------------------------------------------------- free boundaries
def find_roots_D(Rfun, lo, hi, n=4000):
    """All geometric-grid sign changes of Rfun(R) (which must return D(R) - Dtarget)."""
    Rs = np.geomspace(lo, hi, n)
    roots = []
    prev = None
    for i, R in enumerate(Rs):
        v = Rfun(R)
        if prev is not None and v * prev < 0:
            a, b = Rs[i - 1], R
            for _ in range(90):
                m = math.sqrt(a * b)
                if Rfun(m) * Rfun(a) < 0:
                    b = m
                else:
                    a = m
            roots.append(math.sqrt(a * b))
        prev = v
    return roots


def bisect_D(Rfun, lo, hi, n=200):
    for _ in range(n):
        mid = math.sqrt(lo * hi)
        if Rfun(mid) > 0:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


# ---------------------------------------------------------------- output helpers
def write_json(name, payload):
    os.makedirs(RUNS, exist_ok=True)
    p = os.path.join(RUNS, name + ".json")
    def conv(o):
        if hasattr(o, "tolist"):
            return o.tolist()
        if isinstance(o, (np.floating, np.integer)):
            return float(o)
        return str(o)
    with open(p, "w") as f:
        json.dump(payload, f, indent=2, sort_keys=True, default=conv)
    return p


def header(title, door, smoke=True):
    print("=" * 78)
    print(f"{door} | {title} | {'SMOKE' if smoke else 'FULL'}")
    print("Information only; kappa=1/2, 5.41 FITTED; footings never pooled; no door adopted.")
    print("=" * 78)
