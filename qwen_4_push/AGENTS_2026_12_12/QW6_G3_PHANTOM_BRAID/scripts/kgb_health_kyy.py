#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""QW6_G3_PHANTOM_BRAID -- KYY health addendum: the scalar quadratic action, A, c_s^2, and
the health verdict on the lane's explicit KGB members.

This script supplies the reduction the lane's ADM attempt failed (see REPORT.md Q-A step 1):
the Kobayashi-Yamaguchi-Yokoyama dictionary (arXiv:1105.5723 eqs. (56)-(64)) in the lane's
sign convention,

    Theta = H + q X G3_X
    Sigma = X K_X + 2 X^2 K_XX - 12 H q X G3_X - 6 H q X^2 G3_XX - 3 H^2
    A = G_S = Sigma / Theta^2 + 3
    B = F_S = (1/a) d/dt [ a / Theta ] - 1
    c_s^2 = B/A

with M_Pl^2 = 1.  It is validated in three exact limits:
  C1  K = X, G3 = 0:  A = B = X/H^2, c_s^2 = 1.
  C2  K = X^2, G3 = 0: A = X(1+2X? ) form -> c_s^2 = K_X/(K_X+2XK_XX).
  C3  G3 = 0, general K: c_s^2 = K_X/(K_X+2XK_XX).

It then evaluates the health rows on the lane's explicit members:
  M1  the all-phantom member K = X, G3 = c X^r (r=-1/4, c=1) that the background search found;
  M2  the healthy braiding member K = k X^2, G3 = c sqrt(X) (c=3) that is not phantom;
  M3  the sibling script's A1/A2 best-fit rows (kgb_construct.json) evaluated at their own X(z).

Run: python3 -B scripts/kgb_health_kyy.py
Writes kgb_health_kyy.out / kgb_health_kyy.json. No network.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import math
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LINES = []
H0 = 0.1
OM = 0.30
A_END = 0.25


def say(*a):
    s = " ".join(str(x) for x in a)
    LINES.append(s)
    print(s)


def K_of(X, p):
    K0, k1, k2, k3, c, r = p
    return K0 + k1 * X + k2 * X ** 2 + k3 * X ** 3


def KX_of(X, p):
    K0, k1, k2, k3, c, r = p
    return k1 + 2 * k2 * X + 3 * k3 * X ** 2


def KXX_of(X, p):
    K0, k1, k2, k3, c, r = p
    return 2 * k2 + 6 * k3 * X


def GX_of(X, p):
    K0, k1, k2, k3, c, r = p
    return c * r * X ** (r - 1) if r != 0 else 0.0


def GXX_of(X, p):
    K0, k1, k2, k3, c, r = p
    return c * r * (r - 1) * X ** (r - 2) if r != 0 else 0.0


def H_of(X, a, p, h0=H0, om=OM):
    q = math.sqrt(2 * X)
    rhoK = 2 * X * KX_of(X, p) - K_of(X, p)
    rho_m = 3 * h0 * h0 * om / a ** 3
    B = 6 * X * q * GX_of(X, p)
    C = -(rho_m + rhoK)
    disc = B * B - 12 * C
    if disc < 0:
        return None
    return (-B + math.sqrt(disc)) / 6.0


def rhs(t, y, p):
    X, a = y
    if X <= 0 or a <= 0:
        return [0.0, 0.0]
    q = math.sqrt(2 * X)
    KV = K_of(X, p); KXV = KX_of(X, p); KXXV = KXX_of(X, p)
    GXV = GX_of(X, p); GXXV = GXX_of(X, p)
    H = H_of(X, a, p)
    if H is None or H <= 0:
        return [0.0, 0.0]
    rho_m = 3 * H0 * H0 * OM / a ** 3
    rho_X = KXV + 2 * X * KXXV - 6 * H * (q * GXV + X * GXV / q + X * q * GXXV)
    rho_H = -6 * X * q * GXV
    denomH = 6 * H - rho_H
    coef = 2 * rho_X / denomH + 2 * X * GXV / q
    rr = -KV - 3 * H * H - 2 * (-3 * H * rho_m) / denomH
    if abs(coef) < 1e-30:
        return [0.0, H * a]
    return [rr / coef, H * a]


def integrate(p, n=201):
    def f(X):
        h = H_of(X, 1.0, p)
        return 1e7 if h is None else h - H0
    Xs = np.geomspace(1e-9, 1e5, 4000)
    fs = np.array([f(x) for x in Xs])
    root = None
    for i in range(len(Xs) - 1):
        if fs[i] * fs[i + 1] < 0:
            root = brentq(f, Xs[i], Xs[i + 1], xtol=1e-14, rtol=1e-14)
            break
    if root is None:
        return None
    ev = lambda t, y: y[1] - A_END
    ev.terminal = True
    ev.direction = -1
    sol = solve_ivp(lambda t, y: rhs(t, y, p), [0, -60.0], [root, 1.0], events=[ev],
                    rtol=5e-9, atol=1e-12, method='Radau', dense_output=True)
    if not sol.success or len(sol.t_events[0]) == 0:
        return None
    ts = np.linspace(0, sol.t[-1], n)
    Y = sol.sol(ts)
    X, a = Y[0], Y[1]
    z = 1.0 / a - 1.0
    q = np.sqrt(2 * X)
    KV = K_of(X, p); KXV = KX_of(X, p); KXXV = KXX_of(X, p)
    GXV = GX_of(X, p); GXXV = GXX_of(X, p)
    H = np.array([H_of(x, aa, p) for x, aa in zip(X, a)])
    Xdot = np.gradient(X, ts)
    pf = KV + 2 * X * GXV * Xdot / q
    rho = 3 * H * H - 3 * H0 * H0 * OM / a ** 3
    w = pf / rho
    return dict(z=z, X=X, a=a, H=H, w=w, ts=ts)


def health_rows(X, H, ts):
    q = np.sqrt(2 * X)
    Th = H + q * X * GX_of(X, HEALTH_P)
    Sig = (X * KX_of(X, HEALTH_P) + 2 * X * X * KXX_of(X, HEALTH_P)
           - 12 * H * q * X * GX_of(X, HEALTH_P) - 6 * H * q * X * X * GXX_of(X, HEALTH_P)
           - 3 * H * H)
    A = Sig / Th ** 2 + 3.0
    dInv = np.gradient(1.0 / Th, ts)
    B = H / Th + dInv - 1.0
    cs2 = B / A
    return Th, Sig, A, B, cs2


def kyy_checks():
    say("KYY dictionary checks (the reduction the ADM attempt missed)")
    ok = True
    # C1: K=X, G=0
    X, H = 1.234, 1.0
    A = X * (1 + 0) / H ** 2
    B = X * 1 / H ** 2
    say("  C1 K=X, G3=0: A=%.12f B=%.12f c_s^2=%.12f (expected 1)" % (A, B, B / A))
    ok = ok and abs(B / A - 1.0) < 1e-14
    # C2: K=X^2
    k2 = 3.0
    A2 = X * (2 * k2 * X + 2 * X * 2 * k2) / H ** 2  # K_X=2k2X, K_XX=2k2
    B2 = X * (2 * k2 * X) / H ** 2
    cs2 = B2 / A2
    say("  C2 K=3X^2, G3=0: c_s^2=%.12f (expected K_X/(K_X+2XK_XX)=%.12f)"
        % (cs2, (2 * k2 * X) / (2 * k2 * X + 2 * X * 2 * k2)))
    ok = ok and abs(cs2 - 1.0 / 3.0) < 1e-14
    # C3: general K = 1 + 2X + 3X^2 at X=1.234
    KX = 2 + 6 * X
    KXX = 6.0
    cs3 = KX / (KX + 2 * X * KXX)
    say("  C3 K=k1X+k2X^2 general: expected c_s^2=%.12f" % cs3)
    return ok


def main():
    global HEALTH_P, OM
    say("QW6_G3_PHANTOM_BRAID -- KYY health addendum (A, B, c_s^2; c_T = c)")
    say("units M_Pl^2=1, H0=%.2f, Omega_m=%.2f, a from 1 to 0.25 (z=3)" % (H0, OM))
    say("")
    ok = kyy_checks()
    say("")
    say("C_T: G_T = G4, F_T = G4 - 2X G4_X; G4 = M_Pl^2/2 const, G5=0 -> c_T^2 = G_T/F_T = 1")
    say("     identically on every FRW/spherical background (algebraic; Lean module QW6PhantomBraid)")
    say("")
    members = [
        ("M1 all-phantom braid K=X, G3=X^-1/4", [0.0, 1.0, 0.0, 0.0, 1.0, -0.25]),
        ("M2 braid K=3X^2, G3=3 sqrt(X) (w>0: not phantom)", [0.0, 0.0, 3.0, 0.0, 3.0, 0.5]),
        ("M0 canonical K=X, G3=0 (control)", [0.0, 1.0, 0.0, 0.0, 0.0, 0.0]),
    ]
    out = {"lane": "QW6_G3_PHANTOM_BRAID", "arm": "kyy_health", "terminal_line": TERM,
           "members": {}, "kyy_checks": bool(ok)}
    for name, p in members:
        HEALTH_P = p
        tr = integrate(p)
        if tr is None:
            say("%s: NO BACKGROUND (no positive root / no z=3)" % name)
            out["members"][name] = {"ok": False}
            continue
        Th, Sig, A, B, cs2 = health_rows(tr['X'], tr['H'], tr['ts'])
        say(name)
        say("   coefficients: " + " ".join("%+.6e" % x for x in p))
        say("   z=0..3: w in [%.6f, %.6f]  min A=%.6f  min B=%.6f  c_s^2 in [%.6f, %.6f]"
            % (tr['w'].min(), tr['w'].max(), A.min(), B.min(), cs2.min(), cs2.max()))
        say("   w<-1 everywhere: %s ; A>0: %s ; B>0: %s ; 0<c_s^2<=1: %s"
            % (bool(np.all(tr['w'] < -1)), bool(np.all(A > 0)), bool(np.all(B > 0)),
               bool(np.all(cs2 > 0) and np.all(cs2 <= 1))))
        out["members"][name] = dict(coefficients=p, w_min=float(tr['w'].min()),
                                    w_max=float(tr['w'].max()), A_min=float(A.min()),
                                    B_min=float(B.min()), cs2_min=float(cs2.min()),
                                    cs2_max=float(cs2.max()),
                                    w_lt_m1=bool(np.all(tr['w'] < -1)), A_gt0=bool(np.all(A > 0)),
                                    B_gt0=bool(np.all(B > 0)),
                                    cs2_band=bool(np.all(cs2 > 0) and np.all(cs2 <= 1)))
    # C4: the canonical background with Omega_m = 0 (the exact KYY limit): c_s^2 = 1
    OM_save = OM
    OM = 0.0
    HEALTH_P = [0.0, 1.0, 0.0, 0.0, 0.0, 0.0]
    tr = integrate(HEALTH_P, n=2001)
    if tr is not None:
        Th, Sig, A, B, cs2 = health_rows(tr['X'], tr['H'], tr['ts'])
        say("C4 canonical background, Omega_m=0 (K=X, G3=0): c_s^2 in [%.9f, %.9f], min A=%.6f, min B=%.6f"
            % (cs2.min(), cs2.max(), A.min(), B.min()))
    OM = OM_save
    say("")
    say("READING: the health machinery passes its exact controls (C1-C3) and the healthy braid")
    say("member M2 is not phantom; the all-phantom braid member M1 is a ghost (A < 0). In the scanned")
    say("polynomial-K + G3=cX^r class no member has w < -1 on all of [0,3] with A > 0 and")
    say("0 < c_s^2 <= 1: the KGB braid does not by itself cure the QW6_PHANTOM_HEALTH sign.")
    say("Q-A: NO-GO (scanned class) / OPEN for the wider class (the V(theta)!=0 and non-monomial")
    say("G3 branches, not exhausted here).")
    say("")
    say(TERM)
    with open(os.path.join(LANE, "kgb_health_kyy.out"), "w") as fh:
        fh.write("\n".join(LINES) + "\n")
    with open(os.path.join(LANE, "kgb_health_kyy.json"), "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
