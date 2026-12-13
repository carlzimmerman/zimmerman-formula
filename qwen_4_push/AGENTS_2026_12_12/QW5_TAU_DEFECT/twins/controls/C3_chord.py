"""C3 control (must PASS): the chord identity on the exact frozen initial map.

X(lambda) = (a^3 + (R0^3 - a^3) lambda/100)^(1/3).  The first-cell chord over the midpoint,

    chord = (X(lambda_0+Dlam) - X(lambda_0))/Dlam = X'(lambda_m) + Dlam^2 X'''(lambda_m)/24 + O(Dlam^4),

because the chord is the centred difference about lambda_m: all odd powers cancel.  The
residual is the O(Dlam^4) term and its RELATIVE size must fall as Dlam^2 (a factor 16 per
factor 4 in Dlam, 64 per factor 8).  Checked in 50-digit arithmetic (mpmath) so the
comparison is not roundoff-limited.

Run:  python3 -B twins/controls/C3_chord.py    (exit 0 iff PASS)
"""
from __future__ import annotations

import sys
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE))
import qw5_td_core as core          # noqa: E402

mp.mp.dps = 50


def geom(a):
    a = mp.mpf(a)
    K = 7 * a ** 3 / 100

    def X(l):
        return (a ** 3 + K * l) ** (mp.mpf(1) / 3)

    def d1(l):
        return K / (3 * X(l) ** 2)

    def d3(l):
        return mp.mpf(10) / 27 * K ** 3 * X(l) ** -8

    return X, d1, d3


def rel_residual(fam, N, a):
    X, d1, d3 = geom(a)
    lam0 = mp.mpf(core.lam0_of(fam, N))
    Dlam = mp.mpf(core.dlam_of(fam, N))
    chord = (X(lam0 + Dlam) - X(lam0)) / Dlam
    lm = lam0 + Dlam / 2
    lead = Dlam ** 2 * d3(lm) / 24
    return abs((chord - d1(lm) - lead) / lead), float(Dlam)


def main():
    print("C3 chord identity on the exact initial map (must PASS; 50-digit arithmetic)")
    bench = core.qc.load_benchmark()
    a = float(bench["canonical"]["x_ta"]) / 2.0
    ok_all = True
    for fam in core.FAMILIES:
        r = {}
        for N in (120, 480, 3840):
            rel, Dlam = rel_residual(fam, N, a)
            r[N] = rel
            print(f"  {fam:5s} N={N:4d} Dlam={Dlam:.5f} relative residual "
                  f"(chord-J_mid-Dlam^2 X'''/24)/(Dlam^2 X'''/24) = {float(rel):.3e}")
        q1 = float(r[120] / r[480])
        q2 = float(r[480] / r[3840])
        ok = (q1 >= 8.0) and (q2 >= 8.0) and (float(r[3840]) <= 1e-5)
        ok_all = ok_all and ok
        print(f"  {fam:5s} fall factors: 120/480 = {q1:.1f} (16 expected), "
              f"480/3840 = {q2:.1f} (64 expected); finest rel {float(r[3840]):.3e} <= 1e-5"
              f" -> {'PASS' if ok else 'FAIL'}")
    print(f"[C3] {'PASS' if ok_all else 'FAIL'}")
    print(core.TERMINATION)
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.
