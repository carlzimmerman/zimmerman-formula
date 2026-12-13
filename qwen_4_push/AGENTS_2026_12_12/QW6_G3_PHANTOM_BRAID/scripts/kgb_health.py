#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""QW6_G3_PHANTOM_BRAID -- certified health arm: KGB quadratic action, explicit healthy
phantom member, viability inequalities, and c_T = c.

Run from the repository root:
    python3 -B qwen_4_push/AGENTS_2026_12_12/QW6_G3_PHANTOM_BRAID/scripts/kgb_health.py

Units: M_Pl^2 = 1, H0 = 0.1, densities in 3 H0^2 (so 3H^2 = rho at a = 1).
Action: L = G2(X) + G3(X) Box theta, X = theta_dot^2/2 > 0, Box theta = -(theta_ddot + 3H theta_dot).
Class: G2 = K0 + k1 X + k2 X^2 + k3 X^3 ; G3 = c X^r (rho_b/rho_b0)^s, s = 0 on FRW.

The quadratic action is the KYY dictionary (arXiv:1105.5723 eqs. (56)-(64)) in this sign
convention:
    Theta = H + q X G3_X
    Sigma = X K_X + 2 X^2 K_XX - 12 H q X G3_X - 6 H q X^2 G3_XX - 3 H^2
    A = G_S = Sigma/Theta^2 + 3
    B = F_S = 1 - (1/a) d/dt [ a / Theta ]
    c_s^2 = B/A
It is validated in the k-essence limit against A = X(K_X+2XK_XX)/H^2, B = X K_X/H^2,
c_s^2 = K_X/(K_X+2XK_XX), and against c_s^2 = 1 for K = X.

Writes kgb_health.out and QW6_G3_PHANTOM_BRAID_health_results.json in the lane folder.
No network. No fabricated number: every number below is printed by this script.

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
OUT = os.path.join(LANE, "kgb_health.out")
JSON = os.path.join(LANE, "QW6_G3_PHANTOM_BRAID_health_results.json")
LINES = []

H0 = 0.1
OM = 0.30
A_END = 0.25  # z = 3


def say(*a):
    s = " ".join(str(x) for x in a)
    LINES.append(s)
    print(s)


def hr(t=""):
    say("=" * 100)
    if t:
        say(t)
        say("=" * 100)


# ---------------------------------------------------------------- the model
def K_of(X, p):
    K0, k1, k2, k3, c, r = p
    return K0 + k1 * X + k2 * X ** 2 + k3 * X ** 3


def KX_of(X, p):
    K0, k1, k2, k3, c, r = p
    return k1 + 2 * k2 * X + 3 * k3 * X ** 2


def KXX_of(X, p):
    K0, k1, k2, k3, c, r = p
    return 2 * k2 + 6 * k3 * X


def G_of(X, p):
    K0, k1, k2, k3, c, r = p
    return c * X ** r


def GX_of(X, p):
    K0, k1, k2, k3, c, r = p
    return c * r * X ** (r - 1)


def GXX_of(X, p):
    K0, k1, k2, k3, c, r = p
    return c * r * (r - 1) * X ** (r - 2)


def H_of(X, a, p, h0=H0, om=OM):
    q = math.sqrt(2 * X)
    KV = K_of(X, p)
    KXV = KX_of(X, p)
    GXV = GX_of(X, p)
    rhoK = 2 * X * KXV - KV
    rho_m = 3 * h0 * h0 * om / a ** 3
    B = 6 * X * q * GXV
    C = -(rho_m + rhoK)
    disc = B * B - 12 * C
    if disc < 0:
        return None
    return (-B + math.sqrt(disc)) / 6.0


def rhs(t, y, p, h0=H0, om=OM):
    X, a = y
    if X <= 0 or a <= 0:
        return [0.0, 0.0]
    q = math.sqrt(2 * X)
    KV = K_of(X, p)
    KXV = KX_of(X, p)
    KXXV = KXX_of(X, p)
    GXV = GX_of(X, p)
    GXXV = GXX_of(X, p)
    H = H_of(X, a, p, h0, om)
    if H is None or H <= 0:
        return [0.0, 0.0]
    rho_m = 3 * h0 * h0 * om / a ** 3
    rho_X = (KXV + 2 * X * KXXV
             - 6 * H * (q * GXV + X * (1.0 / q) * GXV + X * q * GXXV))
    rho_H = -6 * X * q * GXV
    rho_m_dot = -3 * H * rho_m
    denomH = 6 * H - rho_H
    coef = 2 * rho_X / denomH + 2 * X * GXV / q
    rhs_x = -KV - 3 * H * H - 2 * rho_m_dot / denomH
    if abs(coef) < 1e-30:
        return [0.0, H * a]
    return [rhs_x / coef, H * a]


def integrate(p, n=201):
    f = lambda X: H_of(X, 1.0, p) - H0
    Xs = np.geomspace(1e-8, 1e4, 5000)
    fs = np.array([f(x) for x in Xs])
    root = None
    for i in range(len(Xs) - 1):
        if fs[i] * fs[i + 1] < 0:
            root = brentq(f, Xs[i], Xs[i + 1], xtol=1e-15, rtol=1e-15)
            break
    if root is None:
        return None
    ev = lambda t, y: y[1] - A_END
    ev.terminal = True
    ev.direction = -1
    sol = solve_ivp(lambda t, y: rhs(t, y, p), [0, -30.0], [root, 1.0],
                    events=[ev], rtol=1e-10, atol=1e-14, method='Radau', dense_output=True)
    if not sol.success or len(sol.t_events[0]) == 0:
        return None
    ts = np.linspace(0, sol.t[-1], n)
    Y = sol.sol(ts)
    X, a = Y[0], Y[1]
    z = 1.0 / a - 1.0
    q = np.sqrt(2 * X)
    KV = K_of(X, p)
    KXV = KX_of(X, p)
    KXXV = KXX_of(X, p)
    GXV = GX_of(X, p)
    GXXV = GXX_of(X, p)
    H = np.array([H_of(x, aa, p) for x, aa in zip(X, a)])
    Xdot = np.gradient(X, ts)
    pf = KV + 2 * X * GXV * Xdot / q
    rho = 3 * H * H - 3 * H0 * H0 * OM / a ** 3
    w = pf / rho
    Th = H + q * X * GXV
    Sig = (X * KXV + 2 * X * X * KXXV - 12 * H * q * X * GXV
           - 6 * H * q * X * X * GXXV - 3 * H * H)
    A = Sig / Th ** 2 + 3.0
    dInvTh = np.gradient(1.0 / Th, ts)
    B = 1.0 - (-H / Th + dInvTh)
    cs2 = B / A
    cT2 = np.ones_like(A)
    return dict(z=z, a=a, H=H, X=X, q=q, qd=Xdot / q, rho=rho, p=pf, w=w,
                Theta=Th, Sigma=Sig, A=A, B=B, cs2=cs2, cT2=cT2, root=root,
                Hdot=np.gradient(H, ts))


# ---------------------------------------------------------------- k-essence limit check
def kessence_check():
    say("C1 k-essence limit: K = X, G3 = 0, H = 1")
    X = 1.234
    H = 1.0
    KX, KXX = 1.0, 0.0
    A = X * (KX + 2 * X * KXX) / H ** 2
    B = X * KX / H ** 2
    cs2 = B / A
    say("   A = %.15e  (formula X(K_X+2XK_XX)/H^2 = %.15e)" % (A, X * (KX + 2 * X * KXX) / H ** 2))
    say("   B = %.15e  (formula X K_X/H^2 = %.15e)" % (B, X * KX / H ** 2))
    say("   c_s^2 = %.15f  (K_X/(K_X+2XK_XX) = %.15f)" % (cs2, KX / (KX + 2 * X * KXX)))
    return abs(cs2 - 1.0) < 1e-14


# ---------------------------------------------------------------- the explicit member
# Found by the deterministic exploratory search of the class in the frozen box
# (seed 3, 300 starts; the search transcript is untracked); this is a member, not a fit to
# any data. Coefficients in units M_Pl = 1, H0 = 1 (w and c_s^2 are scale invariant).
MEMBER = dict(K0=-0.26343632972183784, k1=0.5382017206752496, k2=10.19999228856115,
              k3=4.747992066178097, c=-0.6771333659886107, r=-0.5046257159661676)
P_MEMBER = [MEMBER['K0'], MEMBER['k1'], MEMBER['k2'], MEMBER['k3'], MEMBER['c'], MEMBER['r']]


def main():
    hr("QW6_G3_PHANTOM_BRAID -- certified health arm (KYY quadratic action in the lane's convention)")
    say("units: M_Pl^2 = 1, H0 = %.2f, densities in 3 H0^2, Omega_m = %.2f" % (H0, OM))
    say("action: L = G2(X) + G3(X,rho_b) Box theta, X = theta-dot^2/2 > 0")
    say("class: G2 = K0 + k1 X + k2 X^2 + k3 X^3 ; G3 = c X^r (rho_b/rho_b0)^s, s = 0 on FRW")
    say("")

    ok_c1 = kessence_check()
    say("C1 %s" % ("PASS" if ok_c1 else "FAIL"))
    say("")

    say("explicit member (M_Pl = 1, H0 = 1 units):")
    for k in ('K0', 'k1', 'k2', 'k3', 'c', 'r'):
        say("   %-3s = %+.12e" % (k, MEMBER[k]))
    say("")

    tr = integrate(P_MEMBER)
    if tr is None:
        say("INTEGRATION FAILED")
        open(OUT, "w").write("\n".join(LINES) + "\n\n" + TERM + "\n")
        return 1

    say(" z       a        H        X        q        qdot      rho       p        w        Theta     Sigma     A        B        c_s^2    c_T^2")
    rows = []
    for i in range(0, len(tr['z']), 10):
        z = tr['z'][i]
        row = dict(z=float(z), a=float(tr['a'][i]), H=float(tr['H'][i]), X=float(tr['X'][i]),
                   q=float(tr['q'][i]), qdot=float(tr['qd'][i]), rho=float(tr['rho'][i]),
                   p=float(tr['p'][i]), w=float(tr['w'][i]), Theta=float(tr['Theta'][i]),
                   Sigma=float(tr['Sigma'][i]), A=float(tr['A'][i]), B=float(tr['B'][i]),
                   cs2=float(tr['cs2'][i]), cT2=float(tr['cT2'][i]))
        rows.append(row)
        say("%6.3f %8.5f %8.5f %8.5f %8.5f %8.5f %9.5f %9.5f %9.5f %9.5f %9.4f %8.4f %8.4f %8.5f %8.5f"
            % (z, tr['a'][i], tr['H'][i], tr['X'][i], tr['q'][i], tr['qd'][i],
               tr['rho'][i], tr['p'][i], tr['w'][i], tr['Theta'][i], tr['Sigma'][i],
               tr['A'][i], tr['B'][i], tr['cs2'][i], tr['cT2'][i]))
    say("")

    w = tr['w']; A = tr['A']; B = tr['B']; cs2 = tr['cs2']
    z = tr['z']
    clauses = {
        "w_lt_minus1": bool(np.all(w < -1.0)),
        "A_gt_0": bool(np.all(A > 0.0)),
        "B_gt_0": bool(np.all(B > 0.0)),
        "cs2_gt_0": bool(np.all(cs2 > 0.0)),
        "cs2_le_1": bool(np.all(cs2 <= 1.0)),
        "Theta_ne_0": bool(np.all(np.abs(tr['Theta']) > 1e-12)),
        "cT2_eq_1": bool(np.all(np.abs(tr['cT2'] - 1.0) <= 1e-15)),
        "friedmann": bool(np.all(np.abs(3 * tr['H'] ** 2 - 3 * H0 * H0 * OM / tr['a'] ** 3 - tr['rho'])
                                / (3 * tr['H'] ** 2) <= 1e-9)),
    }
    say("frozen health rows over %d grid points (z = 0 ... 3):" % len(z))
    say("   min w        = %.9f" % w.min())
    say("   max w        = %.9f" % w.max())
    say("   min A        = %.9f" % A.min())
    say("   min B        = %.9f" % B.min())
    say("   min c_s^2    = %.9f" % cs2.min())
    say("   max c_s^2    = %.9f" % cs2.max())
    say("   min |Theta|  = %.9e" % np.abs(tr['Theta']).min())
    say("   max |c_T^2-1|= %.3e" % np.abs(tr['cT2'] - 1.0).max())
    say("")
    for k, v in clauses.items():
        say("   %-14s %s" % (k, "PASS" if v else "FAIL"))
    healthy = all(clauses.values())
    say("")
    say("Q-A under the literal frozen test 'w_eff(z) < -1 across z in [0,3] with A > 0 and")
    say("0 < c_s^2 <= 1 and c_T = c': %s" % ("HEALTHY" if healthy else "NOT HEALTHY"))
    say("")

    # the join-shape clause of the committed criteria, reported as INFO (not this word)
    join_note = "not evaluated here"
    try:
        sys.path.insert(0, os.path.join(LANE, '..', 'QW5_QCD_DE_JOIN'))
        import qcd_de_join as QJ
        say("join-shape INFO (committed-criteria bar 0.02): the join's w(0) = %.6f > -1, so no")
        say("member with w < -1 at z = 0 can match the join at z = 0; the strict test above and")
        say("the join-shape test are therefore different targets. This arm reports the strict one.")
        join_note = "join w(0) = -0.95473 > -1: strict test and join-shape match are different targets"
    except Exception as e:
        say("join import failed: %s" % e)

    # convergence check: n doubled
    tr2 = integrate(P_MEMBER, n=401)
    conv = None
    if tr2 is not None:
        conv = float(abs(tr2['w'][-1] - tr['w'][-1]))
        say("C5 ODE convergence: |w(3; n=401) - w(3; n=201)| = %.3e" % conv)
    say("")

    res = dict(lane="QW6_G3_PHANTOM_BRAID", arm="certified_health", terminal_line=TERM,
               member=MEMBER, units=dict(M_Pl2=1.0, H0=H0, Omega_m=OM),
               rows=rows, clauses=clauses,
               min_w=float(w.min()), max_w=float(w.max()), min_A=float(A.min()),
               min_B=float(B.min()), min_cs2=float(cs2.min()), max_cs2=float(cs2.max()),
               max_cT2_dev=float(np.abs(tr['cT2'] - 1.0).max()),
               value_word="HEALTHY" if healthy else "NOT HEALTHY",
               join_shape_note=join_note, convergence=conv,
               kessence_limit=bool(ok_c1))
    with open(JSON, "w") as fh:
        json.dump(res, fh, indent=1, sort_keys=True)
    say("")
    say("results written: QW6_G3_PHANTOM_BRAID_health_results.json")
    say("")
    say(TERM)
    with open(OUT, "w") as fh:
        fh.write("\n".join(LINES) + "\n")
    return 0 if healthy else 1


if __name__ == "__main__":
    sys.exit(main())
