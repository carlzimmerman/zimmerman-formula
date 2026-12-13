"""QW5 J DERIVE — the two instrument checks behind DEPARTURES D8 (no graded number here).

(a) The determinant polynomial built by the 24-permutation expansion is compared with a direct 4x4 determinant
    evaluation of M0 + lam M1 + lam^2 M2 at several lam.
(b) The polynomial's odd-in-lam coefficients are reported relative to the largest coefficient (an observation about
    this frozen model, used to describe the root finder, not graded).
(c) The null-vector routine is checked by the adjugate identity: on a random invertible 4x4, the best column of the
    adjugate v satisfies A v = det(A) e_j.
(d) At a true root the same routine gives a null vector whose residual is reported.

Run: python3 qw5j_checks.py    (writes qw5j_checks.out)
Information only: adopts nothing, changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.
"""
import sys, random
import sympy as sp
import mpmath as mp

from qw5j_pencil import build_symbols, Pencil

LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


F = sp.Rational
SYM = build_symbols()
say("== instrument checks (a)-(d): determinant polynomial, odd coefficients, adjugate identity, root residual")
par = {SYM["a"]: F(1, 2), SYM["Hl"]: F(2), SYM["Ht"]: F(1), SYM["gam"]: F(2), SYM["P0"]: F(7, 10), SYM["A0"]: F(0),
       SYM["Q0"]: F(4, 5), SYM["th"]: sp.Integer(1), SYM["sE"]: sp.Integer(1), SYM["K"]: sp.Integer(1),
       SYM["mL"]: sp.Integer(0), SYM["er"]: F(2, 10)}
P = Pencil(SYM, par)
mp.mp.dps = 80
s = mp.mpf(50)
eta = mp.mpf(100)
p = P.det_lampoly(s, eta)
say("   degree in lam: %d; coefficients (high -> low): %s" % (len(p) - 1, [mp.nstr(c, 8) for c in p]))
Mm = P.mats(s, eta)
worst = mp.mpf(0)
for lam in (mp.mpf(1), mp.mpf(-3), mp.mpf(-100), mp.mpf('0.5'), mp.mpc(2, 1)):
    A = [[Mm[0][r][c] + lam*Mm[1][r][c] + lam*lam*Mm[2][r][c] for c in range(4)] for r in range(4)]
    d_direct = P._det_n(A)
    d_poly = mp.polyval(p, lam)
    rel = abs(d_direct - d_poly)/max(abs(d_direct), mp.mpf(10)**-300)
    worst = max(worst, rel)
    say("   (a) lam = %-10s direct %s  poly %s  relative difference %s"
        % (mp.nstr(lam, 6), mp.nstr(d_direct, 10), mp.nstr(d_poly, 10), mp.nstr(rel, 3)))
say("   (a) worst relative difference polynomial vs direct determinant: %s (working precision 80 digits)" % mp.nstr(worst, 3))
n = len(p) - 1
odd = max((abs(p[i]) for i in range(len(p)) if (n - i) % 2 == 1), default=mp.mpf(0))
mx = max(abs(c) for c in p)
say("   (b) largest odd-in-lam coefficient / largest coefficient: %s" % mp.nstr(odd/mx, 3))
random.seed(3)
K = [[mp.mpf(random.randint(1, 9)) + (mp.mpf(1) if i == j else 0) for j in range(4)] for i in range(4)]
detK = P._det_n(K)
v, nrm = P._nullvec(K)
mv = [sum(K[i][k]*v[k] for k in range(4)) for i in range(4)]
ratios = [mv[i]/detK for i in range(4)]
say("   (c) adjugate identity on a random 4x4: det = %s; (A v)/det = %s -> a unit vector e_j: %s"
    % (mp.nstr(detK, 8), [mp.nstr(z, 6) for z in ratios],
       all(abs(abs(z) - 1) < mp.mpf('1e-60') or abs(z) < mp.mpf('1e-60') for z in ratios)))
roots, deg = P.roots(s, eta, 60)
stable = [z for z in roots if mp.re(z) < 0]
say("   (d) at (S*, e = 0.2, s = 50, eta = 100): %d stable roots %s" % (len(stable), [mp.nstr(z, 12) for z in stable]))
for z in stable:
    A = [[Mm[0][r][c] + z*Mm[1][r][c] + z*z*Mm[2][r][c] for c in range(4)] for r in range(4)]
    v, nrm = P._nullvec(A)
    v = [c/nrm for c in v]
    mv = [sum(A[i][k]*v[k] for k in range(4)) for i in range(4)]
    sc = max(max(abs(A[i][k]) for k in range(4)) for i in range(4))
    say("      (d) root %s: residual %s" % (mp.nstr(z, 12), mp.nstr(max(abs(x) for x in mv)/(sc*max(abs(x) for x in v)), 3)))
open("qw5j_checks.out", "w").write("\n".join(LOG) + "\n")
say("done")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
