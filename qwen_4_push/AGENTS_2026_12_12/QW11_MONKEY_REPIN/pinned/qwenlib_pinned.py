#!/usr/bin/env python3
"""qwenlib_pinned -- the pinned successor of qwenlib's constants and kernel for QW11_MONKEY_REPIN.

WHY THIS FILE EXISTS
  qwen_4_push/QW_MONKEY_LAB/qwenlib.py pins A0_CAN = 9.3619e-11 and A0_ALT = 1.1279e-10
  (AUDIT_2026_12_13.md defect 1).  The record's footings are 9.360324825027975e-11 and
  1.1312035414413022e-10 (CLS2 FROZEN_CRITERIA §44; QW8_KERNEL_ATTR §32).  This module is the
  pinned copy: it imports NOTHING from qwenlib and hardcodes only the record's values, with
  provenance.  Identification control (FROZEN_CRITERIA §1): the record's frozen EFE
  asymptote gamma_v = 1.177377080 / 1.212800198 is reproduced at these footings to <= 1e-9,
  and is NOT reproduced at the stale pair or at the banks' rounded pair.

Adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.
"""
import sys

import numpy as np

# ---- constants, with provenance -----------------------------------------------------
G = 6.6743e-11                       # CODATA (qwenlib)
C = 2.99792458e8                     # exact
KPC = 3.0856775814913673e19
MPC = 1e3 * KPC
MSUN = 1.989e30
AU = 1.495978707e11
H0 = 67.4e3 / MPC

A0_CAN = 9.360324825027975e-11       # RECORD canonical (CLS2 FROZEN_CRITERIA §44; QW8_KERNEL_ATTR §32)
A0_ALT = 1.1312035414413022e-10      # RECORD alt
A0_STALE = {'canonical': 9.3619e-11, 'alt': 1.1279e-10}      # qwenlib.py, excluded by C1
A0_BANKED = {'canonical': 9.36e-11, 'alt': 1.13e-10}         # banks' rounded pair, reads 1.177371121/1.212584087
A0 = {'canonical': A0_CAN, 'alt': A0_ALT}
FOOTINGS = ['canonical', 'alt']

GEXT_X = 1.9                         # GEXT_PHYS = 1.9 a0_can (QW8_DR4_KERNEL §3)
GAMMA_FROZEN = {'canonical': 1.177377080, 'alt': 1.212800198}   # QW8_EFE_ASYMPTOTE W1, w = 1/3
GAMMA_BAND = {'canonical': (1.1614, 1.1814), 'alt': (1.1917, 1.2267)}  # Amendment-10 band (frozen)
GAMMA_KAQUAL_FLOOR = {'canonical': 1.161400, 'alt': 1.189200}   # QW8_BAND_KAQUAL, beside (not substituted)
GAMMA_KAQUAL_TOP = {'canonical': 1.181400, 'alt': 1.224200}

SINT = 0.10                          # dex, intrinsic scatter floor (frozen, lab criteria)
LAMBDA = 0.01                        # complexity penalty per node (frozen, lab criteria)

# ---- form B: the record's closing law (QW8_DR4_KERNEL §3, K-AQUAL) -------------------
def nu_B(y):
    """nu(y) = (1 + sqrt(1 + 4/y))/2, the AQUAL/form-B closure."""
    y = np.asarray(y, dtype=float)
    return 0.5 * (1.0 + np.sqrt(1.0 + 4.0 / y))


def mu_B(z):
    """mu(z) = sqrt(z)/(1+sqrt(z)) (AQUAL mu; z = x^2)."""
    x = np.sqrt(np.asarray(z, dtype=float))
    return x / (1.0 + x)


def y_of_x(x):
    """Newtonian y from observed x = y nu(y) for form B: x = (y + sqrt(y^2+4y))/2, so y = x^2/(1+x)."""
    x = np.asarray(x, dtype=float)
    return x * x / (1.0 + x)


def _y_bisect(x):
    lo = np.full_like(np.asarray(x, float), -14.0); hi = np.full_like(np.asarray(x, float), 14.0)
    for _ in range(220):
        mid = 0.5 * (lo + hi); v = 10 ** mid * nu_B(10 ** mid)
        up = v > x; hi = np.where(up, mid, hi); lo = np.where(up, lo, mid)
    return 10 ** (0.5 * (lo + hi))


def gamma_v(a0_footing, a0_base=None):
    """The record's EFE asymptote: gamma_v = sqrt((B_par + 2 B_perp)/3),
    B_par = nu_e, B_perp = nu_e/sqrt(1+L0), L0 = nu/(dx/dy) - 1, x_e = 1.9 a0_can/a0_footing.
    w = <cos^2 psi> = 1/3 (Amendment 10).  Returns (gamma_v, y_e, nu_e, L0, x_e)."""
    base = A0_CAN if a0_base is None else a0_base
    xe = GEXT_X * base / a0_footing
    ye = float(_y_bisect(np.array([xe]))[0]); ne = float(nu_B(ye))
    h = 1e-6
    dxdy = ((ye + h) * float(nu_B(ye + h)) - (ye - h) * float(nu_B(ye - h))) / (2 * h)
    L0 = ne / dxdy - 1.0
    Bp = ne
    Bperp = ne / np.sqrt(1.0 + L0)
    return float(np.sqrt((Bp + 2 * Bperp) / 3.0)), ye, ne, L0, xe


def band_R(footing):
    """The frozen G2 band mapped to the lab's R = (gamma/anchor)^2 space, anchor = floor.
    Returns (R_lo, R_hi, half_width_dex).  R in [R_lo, R_hi] <=> gamma_v in the band."""
    lo, top = GAMMA_BAND[footing]
    rhi = (top / lo) ** 2
    return 1.0, float(rhi), float(np.log10(rhi) / 2.0)


def band_chi(x_log10R, footing):
    """Frozen band score for the two-row encoding: 1 + ((x - centre)/half)^2.
    <= 2 inside the band, > 2 outside (FROZEN_CRITERIA §2b)."""
    _, rhi, half = band_R(footing)
    x = np.asarray(x_log10R, dtype=float)
    return 1.0 + ((x - half) / half) ** 2


# ---- the check harness (same shape as qwenlib) --------------------------------------
FAIL, NCHK = [], [0]

def check(cond, label, detail=""):
    NCHK[0] += 1
    ok = bool(cond)
    print(f"  [{'ok' if ok else 'FAIL'}] {label}" + (f"   {detail}" if detail else ""))
    if not ok:
        FAIL.append(label)
    return ok


def info(label, detail=""):
    print(f"  [info] {label}" + (f"   {detail}" if detail else ""))


def finish(stage_name):
    n_fail = len(FAIL)
    print("=" * 90)
    print(f"{stage_name}: {NCHK[0] - n_fail}/{NCHK[0]} checks passed"
          + ("" if not n_fail else f"; FAILED: {FAIL}"))
    sys.exit(1 if n_fail else 0)
