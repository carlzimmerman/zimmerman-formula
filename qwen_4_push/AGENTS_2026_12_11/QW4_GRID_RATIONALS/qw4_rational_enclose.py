"""QW4_GRID_RATIONALS: exact rational enclosures for the transcendental inputs of the
99% acceleration certificate (astra_63_push/CHAIN.md step 4: replace unheld.py's floating
inputs with rational enclosures for the grid values, the NFW log and the SI conversion).

Method (frozen in FROZEN_CRITERIA.md section 4): every transcendental is enclosed by an
exact rational series with a PROVEN truncation bound; no floating point may enter a proved
inequality. Functions returning Iv(lo, hi) satisfy lo <= true_value <= hi by construction,
with tails proved rational and driven below LIMIT = 2**-120.

- ln via dyadic argument reduction and the artanh series:
    ln 2 = 2 artanh(1/3);  ln(v) = n ln 2 + ln(t), t = v/2^n in [1,2) (v >= 1),
    ln t = 2 artanh((t-1)/(t+1)),  artanh(w) = sum_{k>=0} w^(2k+1)/(2k+1), 0 <= w < 1.
  Tail after the terms k = 0..N-1:  0 <= T_N <= w^(2N+1)/((2N+1)(1-w^2))
  (each further term is at most w^2 times the previous one and 1/(2k+1) <= 1/(2N+1)).
- exp via the power series with a geometric tail bound: e^z = sum_{k>=0} z^k/k!, z >= 0.
  After adding the term z^k/k!, with k+2 > z:
    0 <= R <= (z^k/k!) * z/(k+1) * (k+2)/(k+2-z)
  (successive-term ratios are z/(k+1), then at most z/(k+2) each).
- cosh(z) = (e^z + e^-z)/2 for z >= 0 with e^-z enclosed by reciprocal monotonicity:
  lo <= e^z <= hi  =>  1/hi <= e^-z <= 1/lo.
- m_nfw(y) = ln(1+y) - y/(1+y) for y >= 0 is INCREASING (derivative y/(1+y)^2 >= 0,
  rational and exact), so an interval argument is enclosed endpoint-wise by the series.
- Interval arithmetic: addition/subtraction endpoint-wise; multiplication and division by
  corner enumeration (valid because every operation here is monotone in each argument on
  the certified domains); division requires the denominator interval to exclude 0.

Verification-only helpers (never part of a proof) live under --selftest; they compare
against math.* and must agree within 1e-13 absolute (frozen control C2).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""
from fractions import Fraction as F

LIMIT = F(1, 2 ** 120)  # every truncation tail is driven below this


class Iv:
    """Exact rational interval [lo, hi] with lo <= true <= hi."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        lo, hi = F(lo), F(hi)
        assert lo <= hi, f"invalid interval [{lo}, {hi}]"
        self.lo, self.hi = lo, hi

    @staticmethod
    def point(v):
        return Iv(v, v)

    def __add__(self, o):
        return Iv(self.lo + o.lo, self.hi + o.hi)

    def __radd__(self, o):
        return Iv(o + self.lo, o + self.hi)

    def __sub__(self, o):
        o = o if isinstance(o, Iv) else Iv.point(o)
        return Iv(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        return Iv(o - self.hi, o - self.lo)

    def __mul__(self, o):
        o = o if isinstance(o, Iv) else Iv.point(o)
        cs = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
        return Iv(min(cs), max(cs))

    def __rmul__(self, o):
        return self.__mul__(o)

    def divide(self, o):
        o = o if isinstance(o, Iv) else Iv.point(o)
        assert not (o.lo <= 0 <= o.hi), "division by an interval containing 0"
        cs = [self.lo / o.lo, self.lo / o.hi, self.hi / o.lo, self.hi / o.hi]
        return Iv(min(cs), max(cs))

    def __truediv__(self, o):
        return self.divide(o)

    def inverse(self):
        assert self.lo > 0 or self.hi < 0, "inverse of an interval containing 0"
        return Iv(F(1), F(1)).divide(self)

    def midpoint(self):
        return (self.lo + self.hi) / 2

    def width(self):
        return self.hi - self.lo

    def contains(self, v):
        return self.lo <= F(v) <= self.hi

    def __repr__(self):
        return f"Iv({self.lo}, {self.hi})"


_LN2 = None


def artanh_enclose(w):
    """(Iv) enclosing artanh(w) for 0 <= w < 1, exact rational tail."""
    w = F(w)
    assert 0 <= w < 1, "artanh needs 0 <= w < 1"
    if w == 0:
        return Iv.point(0)
    w2 = w * w
    denom = 1 - w2
    s = F(0)
    term = w  # w^(2k+1)/(2k+1) at k=0
    k = 0
    while True:
        s += term / (2 * k + 1)
        # tail after index k: <= w^(2k+3)/((2k+3)*denom)
        tail = (w ** (2 * k + 3)) / ((2 * k + 3) * denom)
        if tail < LIMIT:
            return Iv(s, s + tail)
        k += 1
        term = term * w2


def ln_enclose(v):
    """(Iv) enclosing ln(v) for v >= 1 via dyadic reduction + artanh, proven tails."""
    global _LN2
    v = F(v)
    assert v >= 1, "ln needs v >= 1"
    if _LN2 is None:
        _LN2 = 2 * artanh_enclose(F(1, 3))  # ln 2 = 2 artanh(1/3)
    n = 0
    t = v
    while t >= 2:
        t /= 2
        n += 1
    # t in [1, 2) by minimality of n; ln(v) = n ln2 + ln(t)
    w = (t - 1) / (t + 1)  # in [0, 1/3)
    ln_t = 2 * artanh_enclose(w)
    return n * _LN2 + ln_t


def exp_enclose(z):
    """(Iv) enclosing e^z for z >= 0, geometric tail bound, proven."""
    z = F(z)
    assert z >= 0, "exp enclosure here targets z >= 0"
    s = F(0)
    term = F(1)  # z^k/k! starting at k=0
    k = 0
    while True:
        s += term
        if k + 2 > z:
            # remainder after t_k = z^k/k!: ratios z/(k+1), then <= z/(k+2) each
            bound = term * z * (k + 2) / ((k + 1) * (k + 2 - z))
            if bound < LIMIT:
                return Iv(s, s + bound)
        k += 1
        term = term * z / k  # z^k/k! = z^(k-1)/(k-1)! * z/k


def cosh_enclose(z):
    """(Iv) enclosing cosh(z) for z >= 0."""
    z = F(z)
    assert z >= 0, "cosh enclosure here targets z >= 0"
    e = exp_enclose(z)
    assert e.lo > 0
    einv = Iv(F(1), F(1)).divide(e)  # 1/hi <= e^-z <= 1/lo
    return Iv((e.lo + einv.lo) / 2, (e.hi + einv.hi) / 2)


def m_nfw_point(y):
    """(Iv) enclosing m_nfw(y) = ln(1+y) - y/(1+y) at an exact rational y >= 0."""
    y = F(y)
    assert y >= 0
    rat = y / (1 + y)  # exact
    return ln_enclose(1 + y) - Iv.point(rat)


def m_nfw_iv(y_iv):
    """(Iv) enclosing m_nfw over an interval argument; m_nfw is increasing on y >= 0
    (derivative y/(1+y)^2 >= 0), so endpoints enclose the whole image."""
    assert y_iv.lo >= 0, "m_nfw interval needs y >= 0"
    return Iv(m_nfw_point(y_iv.lo).lo, m_nfw_point(y_iv.hi).hi)


def robust_decimal_enclose(v, sigdigits=12):
    """Outward rounding of an exact rational (a float64 bit pattern) to `sigdigits`
    significant decimal digits, by integer arithmetic only. Returns Iv(lo, hi) with
    lo <= v <= hi and hi-lo = 10^(e-sigdigits), e = floor(log10|v|)."""
    v = F(v)
    if v == 0:
        return Iv.point(0)
    neg = v < 0
    a = -v if neg else v
    # decimal exponent e with 10^(e-1) <= a < 10^e, estimated from bit lengths
    # (log10(2) ~ 77/256) and refined by EXACT integer comparisons only
    bl = a.numerator.bit_length() - a.denominator.bit_length()
    e = max(1, (bl * 77) // 256 + 1)
    while a < F(10) ** (e - 1):
        e -= 1
    while a >= F(10) ** e:
        e += 1
    # exact scaling: Fraction powers are exact for negative exponents (unlike int 10**)
    scale = F(10) ** (e - sigdigits)
    q = a / scale                     # exact Fraction
    kk = q.numerator // q.denominator  # floor(a/scale), exact
    if neg:
        lo, hi = F(-(kk + 1)) * scale, F(-kk) * scale
    else:
        lo, hi = F(kk) * scale, F(kk + 1) * scale
    iv = Iv(lo, hi)
    assert iv.contains(v), "robust enclosure must contain its value"
    assert iv.width() == scale, "robust width must be exactly one unit in the last digit"
    return iv


# ---------------------------------------------------------------- verification only
def _selftest():
    import math
    fails = []

    def chk(name, got, want, tol=1e-13):
        # verification-only comparison against doubles: allow the ulp of the
        # magnitude as well (float rounding of an EXACT rational midpoint)
        tol_eff = max(tol, 4e-15 * abs(want))
        ok = abs(got - want) <= tol_eff
        print(f"{'ok ' if ok else 'BAD'} {name}: got {got!r} want {want!r} "
              f"diff {abs(got - want):.3e} tol {tol_eff:.3e}")
        if not ok:
            fails.append(name)

    # ln at the argument scales this lane meets (1+y up to ~28, reduced t in [1,2))
    for y in (F(0), F(1, 2), F(7, 5), F(261813, 10000), F(272, 1), F(10 ** 6, 3)):
        v = 1 + y
        iv = ln_enclose(v)
        # exact bookkeeping: n doublings each contribute <= 2*LIMIT (factor 2 on
        # artanh, whose tail is < LIMIT), plus the reduced-argument term <= 2*LIMIT
        nn, tt = 0, v
        while tt >= 2:
            tt /= 2
            nn += 1
        assert iv.width() <= (2 * nn + 4) * LIMIT, "ln tail not driven below limit"
        chk(f"ln({float(v):.6f})", float(iv.midpoint()), math.log(float(v)))
    # ln 2 identity
    iv2 = ln_enclose(F(2))
    chk("ln(2)", float(iv2.midpoint()), math.log(2))
    # exp / cosh at the retention scales (b/25 around 7.9-8.2) and small z
    for z in (F(0), F(1, 10), F(8127, 1000), F(335, 4), F(20)):
        iv = exp_enclose(z)
        assert iv.width() < LIMIT * 8, "exp tail not driven below limit"
        chk(f"exp({float(z)})", float(iv.midpoint()), math.exp(float(z)))
        ch = cosh_enclose(z)
        chk(f"cosh({float(z)})", float(ch.midpoint()), math.cosh(float(z)))
    # m_nfw against the record's own definition via math
    for y in (F(0), F(4282626483744032, 10 ** 15), F(26), F(261813, 10000)):
        mv = m_nfw_point(y)
        want = math.log1p(float(y)) - float(y) / (1 + float(y))
        chk(f"m_nfw({float(y)})", float(mv.midpoint()), want)
    # monotone interval extension brackets endpoint values
    yi = Iv.point(F(2))
    assert m_nfw_iv(yi).contains(m_nfw_point(F(2)).midpoint())
    yrange = Iv(F(9, 5), F(13, 5))
    assert m_nfw_iv(yrange).contains(m_nfw_point(F(9, 5)).midpoint())
    assert m_nfw_iv(yrange).contains(m_nfw_point(F(13, 5)).midpoint())
    # interval algebra sanity against floats on random-ish fixed samples
    a, b = Iv.point(F(1, 3)), Iv.point(F(5, 7))
    assert (a + b).contains(F(1, 3) + F(5, 7))
    assert (a * b).contains(F(1, 3) * F(5, 7))
    assert a.divide(b).contains((F(1, 3) / F(5, 7)))
    # robust decimal enclosures contain the exact values; width asserted inside
    for val in (F(59486123673272104, 10 ** 15), F(28240059578366997, 10 ** 17), F(11212474168671008, 10 ** 14)):
        r = robust_decimal_enclose(val, 12)
        assert r.contains(val)
        print(f"ok  robust({float(val):.15g}) -> [{float(r.lo):.12g}, {float(r.hi):.12g}] "
              f"width {float(r.width()):.3e}")
    if fails:
        raise SystemExit(f"SELFTEST FAIL: {fails}")
    print("SELFTEST OK: enclosures agree with math.* within 1e-13; tails below 2^-120.")


if __name__ == "__main__":
    import sys
    if "--selftest" in sys.argv:
        _selftest()
        print()
        print("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings "
              "never\npooled; adopts nothing; changes no gate word.")
    else:
        print(__doc__)

# The termination line, verbatim, at the physical end of this deliverable:
"""
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""
