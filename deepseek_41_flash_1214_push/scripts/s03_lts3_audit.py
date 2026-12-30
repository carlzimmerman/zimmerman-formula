#!/usr/bin/env python3
"""s03_lts3_audit.py -- two arithmetic faults in the LTS3/LTF1 shape code, reproduced.

Audit finding F-C, after reviews/framework_audit_2026_12_30/README.md sections 2.1-2.2.

1. Shape-energy guard (lts2.py's GUARD, inherited by lts3.py/second.py):
   the written rule (LTS2 FROZEN_CRITERIA M2) resets a bit whose shape energy
   S^2 passes 100.  S^2 is the SUM of two terms:
       S^2 = Q/(8 dt_) + qq/(2 s_)
   while the code trips when EITHER term alone passes 100:
       Q > 800*dt_   or   qq > 200*s_.
   The matrix [[122,0,11],[0,400,0],[11,0,1]] gives terms 49.7503125 and 60.5:
   sum 110.25 > 100, each term < 100 -> written rule resets, code does not.

2. `hold` iteration cap (lts3.py, 60 iterations):
   61 equal masses at r=1, G=1, H=0, e=.5 u^2 = 1.25,2.25,...,61.25.
   With n retained the potential is -n, so the largest retained e is n+0.25 > n:
   one leaves per pass.  A true fixed point has 0 retained.  The function stops
   after 60 passes with one bit left, net energy +0.25.  A 60-mass control
   returns 0, which hides the cap in that test.

Nothing is written.  Run from anywhere.
"""
import numpy as np

G = 1.0


def terms(F):
    """The two pieces of S^2 exactly as coded in ltsj.py / lts2.py GUARD."""
    F00 = F[0, 0]
    a1, a2, a3 = F[1, 1], F[2, 2], F[1, 2]
    k1, k2 = F[0, 1], F[0, 2]
    dt_ = a1 * a2 - a3 * a3
    Q = (a1 - a2) ** 2 + 4 * a3 * a3
    p1 = (a2 * k1 - a3 * k2) / dt_
    p2 = (a1 * k2 - a3 * k1) / dt_
    qq = k1 * p1 + k2 * p2
    s_ = F00 - qq
    return Q / (8 * dt_), 0.5 * qq / s_, Q, dt_, qq, s_


def hold(r, u2, m, H, cap=60):
    """lts3.py hold(), letter for letter, with the cap as a parameter."""
    o = np.argsort(r)
    q = np.maximum(r[o], 0.3)
    w = m[o]
    e = (0.5 * u2 + H)[o]
    k = np.ones(len(r), bool)
    npass = 0
    for _i in range(cap):
        npass += 1
        t = w * k
        a = t / q
        z = k & (e - G * (np.cumsum(t) / q + a.sum() - np.cumsum(a)) < 0)
        if (z == k).all():
            break
        k = z
    b = np.empty(len(r), bool)
    b[o] = k
    return b, npass


def main():
    print("s03_lts3_audit: two faults of the LTS3/LTF1 shape code")
    print()
    F = np.array([[122.0, 0.0, 11.0], [0.0, 400.0, 0.0], [11.0, 0.0, 1.0]])
    t1, t2, Q, dt_, qq, s_ = terms(F)
    print("1. guard example F = [[122,0,11],[0,400,0],[11,0,1]]")
    print("   leading minors: %.1f, %.1f, %.1f  (positive definite)" % (122.0, 122.0 * 400.0, np.linalg.det(F)))
    print("   Q/(8 dt_) = %.7f   qq/(2 s_) = %.7f   sum = %.7f" % (t1, t2, t1 + t2))
    print("   written rule  (sum > 100): %s" % ("RESET" if t1 + t2 > 100 else "keep"))
    print("   code guard    (Q > 800 dt_ or qq > 200 s_): Q=%.1f vs %.1f ; qq=%.1f vs %.1f -> %s"
          % (Q, 800 * dt_, qq, 200 * s_, "RESET" if (Q > 800 * dt_ or qq > 200 * s_) else "KEEP (misses the written rule)"))
    print()
    n = 61
    r = np.ones(n)
    m = np.ones(n)
    H = np.zeros(n)
    u2 = 2.0 * np.arange(1, n + 1) + 0.5  # .5 u^2 = 1.25, 2.25, ..., 61.25
    e = 0.5 * u2
    k_cap, passes = hold(r, u2, m, H, cap=60)
    k_true, passes_true = hold(r, u2, m, H, cap=200)
    print("2. hold() on 61 equal masses at r=1, G=1, H=0, e=1.25..61.25")
    print("   capped at 60 passes: retained %d, passes used %d, net energy of the retained bit %+.2f"
          % (k_cap.sum(), passes, (e - G * k_cap.sum())[k_cap][0] if k_cap.any() else float("nan")))
    print("   no cap (200 passes): retained %d, passes used %d" % (k_true.sum(), passes_true))
    n = 60
    r = np.ones(n)
    m = np.ones(n)
    H = np.zeros(n)
    u2 = 2.0 * np.arange(1, n + 1) + 0.5
    k_cap, passes = hold(r, u2, m, H, cap=60)
    print("   60-mass control: retained %d in %d passes (the cap is invisible here)" % (k_cap.sum(), passes))
    print()
    print("Consequences: (i) the first program can keep stretched shapes the written rule")
    print("does not allow -- size unknown from the saved runs; the audit found no evidence")
    print("it changed a graded word. (ii) A held-set routine that stops at a cap can return")
    print("positive-energy bits; LTS3/LTF1 hold() uses 60, LTF1's second.py 500. Report")
    print("convergence separately from a cap in any future run.")


if __name__ == "__main__":
    main()
