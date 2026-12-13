#!/usr/bin/env python3
"""CONTROL C4 -- the discrete shell ledger, exact in rational arithmetic.

Four shells of charge m_i at radii r_i(t); a surface at R(t). At every step
Q_k = sum of m_i inside (r_i < R). The ledger identity  Q_{k+1} - Q_k = q_in - q_out  must
hold EXACTLY (Fractions, residual 0). One shell makes a tangential (fold) contact with the
surface and returns: it never crosses, contributes no atom, and the ledger must still close.
This is the QW5_CAUSTIC_TRANSPORT content on a witness of this lane's own.

Exit 0 iff every ledger step closes exactly and the fold shell contributes 0.

Run from the repository root:
    python3 -B .../twins/controls/C4_ledger.py

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import sys
from fractions import Fraction as F

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

R = [F(2)] * 6
SHELLS = [
    ("in", F(1, 3), [F(3), F(3), F(5, 2), F(3, 2), F(3, 2), F(3, 2)]),
    ("out", F(1, 5), [F(1), F(1), F(3, 2), F(3, 2), F(3), F(3)]),
    ("stay-out", F(1, 7), [F(6), F(6), F(6), F(6), F(6), F(6)]),
    ("fold", F(1, 11), [F(3), F(5, 2), F(2), F(2), F(5, 2), F(3)]),
]


def main():
    bad = 0
    print("surface R(t) =", [str(v) for v in R], "(fixed)")
    for lab, m, r in SHELLS:
        print("  shell %-9s m = %-5s r = %s" % (lab, m, [str(v) for v in r]))
    prevQ = None
    for k in range(len(R)):
        Q = sum(m for _, m, rs in SHELLS if rs[k] < R[k])
        line = "t=%d  Q=%s" % (k, Q)
        if prevQ is not None:
            q_in = sum(m for _, m, rs in SHELLS if rs[k - 1] > R[k - 1] and rs[k] < R[k])
            q_out = sum(m for _, m, rs in SHELLS if rs[k - 1] < R[k - 1] and rs[k] > R[k])
            resid = (Q - prevQ) - (q_in - q_out)
            line += "   dQ = %s ; q_in = %s ; q_out = %s ; residual = %s" % (
                Q - prevQ, q_in, q_out, resid)
            if resid != 0:
                bad += 1
        print(line)
        prevQ = Q
    _, mf, rf = SHELLS[3]
    touch = [k for k in range(len(R)) if rf[k] == R[k]]
    contrib = sum(mf for k in range(1, len(R)) if rf[k - 1] > R[k - 1] and rf[k] < R[k])
    print("fold shell: sits exactly on the surface at t =", touch,
          "; crossing contribution =", contrib)
    if contrib != 0:
        bad += 1
    print()
    print("C4 %s" % ("PASS" if bad == 0 else "FAIL"))
    print(TERM)
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
