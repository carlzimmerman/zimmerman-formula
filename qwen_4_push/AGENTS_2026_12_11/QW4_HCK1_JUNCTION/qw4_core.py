"""QW4 HCK1 JUNCTION core: the record's junction pencil (HCK1 A5 L2), exact Gaussian-rational
arithmetic, exact root counts (certified isolation, Schur-Cohn, Routh cross-check) and the
high-precision Lopatinskii determinant on the stable subspace.

Written by the QW4_HCK1_JUNCTION lane. The model is the record's (closure_2026_12_10/
HCK1_held_clock_p18/hck1_a5.py); nothing here changes it. Information only: adopts nothing.
"""
import itertools
from fractions import Fraction as F

import sympy as sp
from sympy.calculus.euler import euler_equations
import mpmath as mp

# ============================================================ exact Gaussian rationals
class GR:
    __slots__ = ("re", "im")
    def __init__(self, re, im=0):
        self.re = F(re); self.im = F(im)
    @staticmethod
    def of(x): return x if isinstance(x, GR) else GR(x)
    def __add__(self, o):
        o = GR.of(o); return GR(self.re + o.re, self.im + o.im)
    __radd__ = __add__
    def __neg__(self): return GR(-self.re, -self.im)
    def __sub__(self, o):
        o = GR.of(o); return GR(self.re - o.re, self.im - o.im)
    def __rsub__(self, o): return GR.of(o) - self
    def __mul__(self, o):
        o = GR.of(o)
        return GR(self.re*o.re - self.im*o.im, self.re*o.im + self.im*o.re)
    __rmul__ = __mul__
    def __truediv__(self, o):
        o = GR.of(o); d = o.re*o.re + o.im*o.im
        if d == 0: raise ZeroDivisionError
        return GR((self.re*o.re + self.im*o.im)/d, (self.im*o.re - self.re*o.im)/d)
    def conj(self): return GR(self.re, -self.im)
    def abs2(self): return self.re*self.re + self.im*self.im
    def __eq__(self, o):
        o = GR.of(o); return self.re == o.re and self.im == o.im
    def __ne__(self, o): return not self.__eq__(o)
    def __bool__(self): return self.re != 0 or self.im != 0
    def __repr__(self): return f"({self.re}{'+' if self.im >= 0 else '-'}{abs(self.im)}i)"
    def __hash__(self): return hash((self.re, self.im))

ZERO = GR(0); ONE = GR(1)

def ptrim(p):
    while p and not p[-1]: p.pop()
    return list(p)

def padd(a, b):
    n = max(len(a), len(b)); r = [ZERO]*n
    for i in range(n):
        r[i] = (a[i] if i < len(a) else ZERO) + (b[i] if i < len(b) else ZERO)
    return ptrim(r)

def psub(a, b): return padd(a, [-x for x in b])

def pmul(a, b):
    if not a or not b: return []
    r = [ZERO]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if not x: continue
        for j, y in enumerate(b):
            if not y: continue
            r[i+j] = r[i+j] + x*y
    return ptrim(r)

def pscale(a, c): return ptrim([x*c for x in a])

def pdivmod(a, b):
    a = ptrim(list(a)); b = ptrim(list(b))
    if not b: raise ZeroDivisionError
    if len(a) < len(b): return [], a
    q = [ZERO]*(len(a)-len(b)+1); r = list(a); lead = b[-1]
    for k in range(len(a)-len(b), -1, -1):
        v = r[k+len(b)-1]
        if not v: continue
        c = v / lead; q[k] = c
        for j in range(len(b)): r[k+j] = r[k+j] - c*b[j]
    return ptrim(q), ptrim(r)

def pgcd(a, b):
    a = ptrim(list(a)); b = ptrim(list(b))
    while b:
        _, r = pdivmod(a, b); a, b = b, r
    return pscale(a, ONE / a[-1]) if a else []

def pdiff(a): return ptrim([a[k]*k for k in range(1, len(a))])

def peval(p, z):
    r = ZERO
    for c in reversed(p): r = r*z + c
    return r

def _isqrt(n):
    if n < 0: raise ValueError
    import math
    return math.isqrt(n)   # exact integer square root (floor)

DIG = 40   # digits for |.| bounds

def upper_abs(c):
    s = c.abs2(); num, den = s.numerator, s.denominator
    return F(_isqrt(num*10**(2*DIG)//den) + 1, 10**DIG)

def lower_abs(c):
    s = c.abs2(); num, den = s.numerator, s.denominator
    return F(_isqrt(num*10**(2*DIG)//den), 10**DIG)

# ============================================================ Schur-Cohn (exact count)
def reciprocity(p):
    n = len(p) - 1
    return [p[n-k].conj() for k in range(n+1)]

def _sc(p):
    p = ptrim(p); n = len(p) - 1
    if n <= 0: return 0, 0, False
    if not p[0]:
        i, c, d = _sc(p[1:]); return i + 1, c, d
    a0, an = p[0], p[-1]
    m0, mn = a0.abs2(), an.abs2()
    if m0 == mn: return 0, 1, False
    ps = reciprocity(p)
    c = a0 / an.conj()
    num = psub(p, pscale(ps, c))
    if not num or num[0]: return 0, 0, True
    i1, c1, d1 = _sc(ptrim(num[1:]))
    if d1: return 0, c1, True
    if m0 < mn: return i1 + 1, c1, False
    return n - 1 - i1, c1, False

def mobius_left_halfplane(p):
    n = len(p) - 1
    wp1 = [ONE, ONE]; wm1 = [GR(-1), ONE]
    powp = [[ONE]]; powm = [[ONE]]
    for k in range(n):
        powp.append(pmul(powp[-1], wp1)); powm.append(pmul(powm[-1], wm1))
    q = []
    for k in range(n+1):
        if not p[k]: continue
        q = padd(q, pscale(pmul(powp[k], powm[n-k]), p[k]))
    return ptrim(q)

def schur_count(p):
    """Mobius + Schur-Cohn; returns (N_left, degenerate)."""
    i, c, d = _sc(mobius_left_halfplane(p))
    return i, (d or c > 0)

def pshift(p, c):
    n = len(p) - 1
    out = [ZERO]*(n+1); cpow = [ONE]
    for k in range(1, n+1): cpow.append(cpow[-1]*c)
    from math import comb
    for k in range(n+1):
        if not p[k]: continue
        for j in range(k+1):
            out[j] = out[j] + p[k]*GR(comb(k, j))*cpow[k-j]
    return ptrim(out)

def count_shifts(p, c):
    q = pshift(p, GR(c))
    return schur_count(q)

def count_left_halfplane_exact(p, eps_list=(F(1,10**8), F(1,10**16), F(1,10**24), F(1,10**32))):
    """Exact (#roots Re<0, counting multiplicity, strip-certified, eps_used, certified)."""
    for eps in eps_list:
        nm, dm = count_shifts(p, -eps)     # Re < -eps
        np_, dp = count_shifts(p, +eps)    # Re < +eps
        if not (dm or dp) and nm == np_:
            return nm, eps, True
    nm, dm = count_shifts(p, -eps_list[-1])
    np_, dp = count_shifts(p, +eps_list[-1])
    return nm, eps_list[-1], False

# ============================================================ Routh-Hurwitz (cross-check)
def routh_rhp(coeffs):
    c = [F(x) for x in coeffs]
    while c and c[-1] == 0: c.pop()
    n = len(c) - 1
    if n <= 0: return 0, False
    rows = [[c[n-2*k] for k in range((n//2)+1)], [c[n-1-2*k] for k in range(((n-1)//2)+1)]]
    while len(rows) <= n:
        prev, cur = rows[-2], rows[-1]
        if cur[0] == 0: return 0, True
        new = []
        for j in range(max(len(prev), len(cur))):
            x = prev[j+1] if j+1 < len(prev) else F(0)
            y = cur[j+1] if j+1 < len(cur) else F(0)
            new.append((cur[0]*x - prev[0]*y)/cur[0])
        while new and new[-1] == 0: new.pop()
        if not new: return 0, True
        rows.append(new)
    signs = [1 if r[0] > 0 else -1 for r in rows]
    return sum(1 for i in range(len(signs)-1) if signs[i] != signs[i+1]), False

def real_norm_poly(p):
    n = len(p) - 1
    pc = [p[k].conj() for k in range(n+1)]
    P = pmul(p, pc)
    out = []
    for c in P:
        if c.im != 0: raise ValueError("norm polynomial not real")
        out.append(c.re)
    return out

# ============================================================ certified isolation (Method A)
def squarefree_split(p):
    """p = p_sf * g^? ; returns list [(factor, extra_multiplicity)] of simple-root factors."""
    p = ptrim(list(p)); g = pgcd(p, pdiff(p)) if len(p) > 1 else [ONE]
    if len(g) <= 1:
        return [(p, 0)]
    parts = []
    q, r = pdivmod(p, g)
    if r: raise ValueError("gcd did not divide p")
    parts.append((ptrim(q), 0))          # roots once
    # g itself may have repeated roots: recurse
    for fac, _ in squarefree_split(g):
        parts.append((fac, 1))
    return parts

def certify(p, seed, dps=80, rmin=F(1, 10**60)):
    """One simple root of p in a rational disc D(zc, r) (Rouche with the linear part):
    |p(zc)| < r|p'(zc)| and r|p'| - |p(zc)| > (1/2) M2 r^2, M2 bounding |p''| on the disc."""
    scale = 10**50
    # Newton polish in mp arithmetic, then round to a rational
    mp.mp.dps = dps + 20
    z = mp.mpc(seed)
    for _ in range(12):
        pz = _peval_mp(p, z); pz1 = _peval_mp(pdiff(p), z)
        if pz1 == 0: break
        z = z - pz/pz1
    zr = F(int(mp.floor(z.real*scale)), scale)
    zi = F(int(mp.floor(z.imag*scale)), scale)
    zc = GR(zr, zi)
    p0 = peval(p, zc); p1 = peval(pdiff(p), zc)
    A0 = upper_abs(p0); L1 = lower_abs(p1)
    if L1 == 0:
        return dict(ok=False, reason="p'=0 at the seed")
    r = max(rmin, 8*A0/L1)
    zabs = upper_abs(zc)
    M2 = F(0)
    for k in range(2, len(p)):
        if not p[k]: continue
        M2 += k*(k-1)*upper_abs(p[k])*((zabs + r)**(k-2))
    for _ in range(200):
        lhs = r*L1 - A0
        if lhs > M2*r*r/2:
            return dict(ok=True, z=(zr, zi), r=r, re_sign=(1 if zr > r else (-1 if zr < -r else 0)),
                        p0=str(A0), p1=str(L1))
        r = 2*r
        if r > zabs:      # the disc would swallow the whole scale: fail
            break
    return dict(ok=False, reason="Rouche inequality not met")

def _peval_mp(p, z):
    r = mp.mpc(0)
    for c in reversed(p):
        r = r*z + mp.mpc(mp.mpf(c.re.numerator)/c.re.denominator, mp.mpf(c.im.numerator)/c.im.denominator)
    return r

def count_method_A(p, dps=80):
    """Certified isolation (Method A): p = q * gcd(p,p') with N_-(p) = N_-(q) + N_-(g), recursively.
    Returns (N_left_certified, all_certified, detail with the ambiguous roots)."""
    p = ptrim(list(p))
    g = pgcd(p, pdiff(p)) if len(p) > 1 else [ONE]
    if len(g) <= 1:                      # squarefree: certify every root
        seeds = mp_polyroots(p, dps)
        cnt = 0; amb = 0; ok = True
        for s in seeds:
            c = certify(p, s, dps)
            if not c["ok"]:
                ok = False; amb += 1; continue
            if c["re_sign"] < 0: cnt += 1
            elif c["re_sign"] == 0: amb += 1; ok = False
        return cnt, ok, dict(ambiguous=amb)
    q, r = pdivmod(p, g)
    if r: raise ValueError("gcd did not divide p")
    c1, o1, d1 = count_method_A(q, dps)
    c2, o2, d2 = count_method_A(g, dps)
    return c1 + c2, (o1 and o2), dict(ambiguous=d1["ambiguous"] + d2["ambiguous"])

def mp_polyroots(p, dps=60):
    old = mp.mp.dps; mp.mp.dps = dps + 20
    try:
        return mp.polyroots(list(reversed([gr_to_mp(c) for c in p])), maxsteps=500, extraprec=10*dps)
    finally:
        mp.mp.dps = old

def gr_to_mp(c):
    return mp.mpc(mp.mpf(c.re.numerator)/c.re.denominator, mp.mpf(c.im.numerator)/c.im.denominator)

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
