"""QW4_MOVING_ACTION: exact rational enclosures for the transcendental inputs of the
snapshot certificate (astra_63_push/CHAIN.md step 4: replace unheld.py's floating inputs
with rational enclosures for the grid values, the NFW log and the SI conversion).

Method (frozen in FROZEN_CRITERIA.md section 3): every transcendental is enclosed by an
exact rational series with a PROVEN truncation bound; no floating point may enter a proved
inequality. Functions returning (lo, hi) : Fraction pairs satisfy lo <= true_value <= hi by
construction, with the bound proved inside the module (tail estimates are rational).

- ln via dyadic argument reduction and the artanh series:
    ln 2 = 2 artanh(1/3);  ln(1+y) = n ln 2 + ln(t), t = (1+y)/2^n in [1,2),
    ln t = 2 artanh((t-1)/(t+1)),  artanh(w) = sum_{k>=0} w^(2k+1)/(2k+1), 0 <= w < 1.
  Tail of the artanh partial sum through k = N-1: 0 <= T_N <= w^(2N+1)/((2N+1)(1-w^2)).
- exp / cosh via the power series with a geometric tail bound:
    e^z = sum_{k>=0} z^k/k!;  after N terms (N >= z) the remainder obeys
    0 <= R_N <= z^N/N! * N/(N - z)   (each further term is at most z/(N+1) times the last).
  cosh(z) = (e^|z| + e^-|z|)/2 with e^-|z| enclosed by reciprocal monotonicity.

Verification-only helpers (never part of a proof) live at the bottom and are gated behind
--selftest; they compare against math.* and a second truncation level.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""
from fractions import Fraction as F

PRECISION_BITS = 200  # every tail bound is driven below 2**-200


def _tail_ok(tail: F) -> bool:
    return tail < F(1, 2 ** PRECISION_BITS)


def artanh_enclose(w: F):
    """(lo, hi) with lo <= artanh(w) <= hi, for 0 <= w < 1, exact rational tails."""
    if not (0 <= w < 1):
        raise ValueError("artanh needs 0 <= w < 1")
    w2 = w * w
    denom = 1 - w2
    s = F(0)
    pw = w  # w^(2k+1)
    k = 0
    while True:
        term = pw / (2 * k + 1)
        s += term
        # tail through this term: sum_{j>=k+1} w^(2j+1)/(2j+1) <= w^(2k+3)/((2k+3)(1-w^2))
        tail = pw * w2 / ((2 * k + 3) * denom)
        if _tail_ok(tail):
            return s, s + tail
        pw *= w2
        k += 1
        if k > 5000:
            raise RuntimeError("artanh series did not converge")


def ln2_enclose():
    lo, hi = artanh_enclose(F(1, 3))
    return 2 * lo, 2 * hi


def _n_dyadic(y1: F):
    """n and t with (1+y) = 2^n * t, t in [1,2), exact."""
    n = 0
    t = y1
    while t >= 2:
        t /= 2
        n += 1
    while t < 1:
        t *= 2
        n -= 1
    return n, t


def ln_enclose(y: F):
    """(lo, hi) enclosing ln(1+y) for rational y > 0."""
    if y <= 0:
        raise ValueError("ln needs y > 0")
    y1 = 1 + y
    n, t = _n_dyadic(y1)
    assert 1 <= t < 2
    w = (t - 1) / (t + 1)
    alo, ahi = artanh_enclose(w)
    l2lo, l2hi = ln2_enclose()
    return n * l2lo + 2 * alo, n * l2hi + 2 * ahi


def mnfw_enclose(y: F):
    """(lo, hi) enclosing m_nfw(y) = ln(1+y) - y/(1+y) (RGK1's NFW mass function)."""
    if y <= 0:
        raise ValueError("NFW argument must be positive")
    lo, hi = ln_enclose(y)
    shift = y / (1 + y)
    return lo - shift, hi - shift


def exp_enclose(z: F, cap_terms: int = 4000):
    """(lo, hi) enclosing e^z for rational z >= 0, exact rational tail bound."""
    if z < 0:
        raise ValueError("exp_enclose needs z >= 0; use reciprocal for negatives")
    s = F(1)
    term = F(1)
    n = 0
    while True:
        n += 1
        term = term * z / n
        s += term
        if n >= 1 and z <= n:
            # remainder after including term n: R <= term_n * n/(n - z)  (geometric ratio z/(n+1) <= z/n)
            if n == int(n) and (n - z) > 0:
                tail = term * F(n, 1) / (n - z) if z != n else None
            if z < n:
                tail = term * F(n) / (n - z)
            elif z == n:
                tail = term * F(2)  # crude safe bound: remaining terms <= term_n * sum (z/(n+1))^k <= 2 term_n
            else:
                raise RuntimeError("exp tail branch error")
            if _tail_ok(tail):
                return s, s + tail
        if n > cap_terms:
            raise RuntimeError("exp series cap reached")


def cosh_enclose(z: F):
    """(lo, hi) enclosing cosh(z) for any rational z (uses |z| and reciprocals)."""
    az = abs(z)
    elo, ehi = exp_enclose(az)
    # e^{-az} in [1/ehi, 1/elo]
    return (elo + 1 / ehi) / 2, (ehi + 1 / elo) / 2


# ---------------- verification-only selftest (never part of a proof) ----------------

def _selftest():
    import math
    print("selftest: verification only, not part of any proof")
    # ln / NFW log against math.log at several scales
    worst = 0.0
    for y in (F(1, 4), F(1), F(5), F(109, 4), F(26), F(289, 10), F(300), F(1234, 5)):
        lo, hi = mnfw_enclose(y)
        fl = math.log(float(1 + float(y))) - float(y) / (1 + float(y))
        mid = (float(lo) + float(hi)) / 2
        worst = max(worst, abs(mid - fl))
        assert lo <= hi
        # containment of the float reference (reference has its own ~1e-16 error)
        assert float(lo) - 1e-12 <= fl <= float(hi) + 1e-12, (y, lo, hi, fl)
        print(f"  y={float(y):12.4f}  m_nfw enc=[{float(lo):.12f},{float(hi):.12f}]  ref={fl:.12f}")
    print("  worst |mid-ref| over samples:", worst)
    # ln2 spot check
    l2lo, l2hi = ln2_enclose()
    assert float(l2lo) <= math.log(2) <= float(l2hi)
    print("  ln2 enc ok:", float(l2lo), float(l2hi))
    # cosh against math.cosh
    for zz in (F(0), F(1), F(198, 25), F(203179, 25000), F(8)):
        lo, hi = cosh_enclose(zz)
        fc = math.cosh(float(zz))
        assert float(lo) - 1e-9 <= fc <= float(hi) + 1e-9, (zz, lo, hi, fc)
        print(f"  z={float(zz):8.4f}  cosh enc=[{float(lo):.10f},{float(hi):.10f}]  ref={fc:.10f}")
    # exp tail sanity at larger argument
    lo, hi = exp_enclose(F(40))
    assert float(lo) <= math.exp(40) <= float(hi)
    print("  exp(40) enc ok")
    print("SELFTEST PASS")


if __name__ == "__main__":
    import sys
    if "--selftest" in sys.argv:
        _selftest()

"""
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""
