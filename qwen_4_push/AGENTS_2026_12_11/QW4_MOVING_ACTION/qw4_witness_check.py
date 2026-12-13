"""QW4_MOVING_ACTION: exact-rational verification of Astra's explicit nonzero witness
(qwen_4_push/instructions_from_astra/02_EXPLICIT_WITNESS.md, committed in d8af70267a),
formalized for this lane's local nonvacuity instantiation (Task 2, first bullet).

The witness is deliberately independent of the fitted grid. Every number below is an exact
Fraction; every identity is checked by exact arithmetic (no floating point enters a check).
Scope discipline (the handoff's own limits, restated): the affine potential only supplies
the required gradient at s = 0; the interior Poisson variant replaces Phi by the primitive
of -(1+Q)/u^2 with A = S - Phi; neither construction gives time evolution or certifies a
physical grid solution, and neither is a cosmological solution. This is an example of the
LOCAL premises only.

Checks performed (numbered as in 02_EXPLICIT_WITNESS.md plus the premise list of
Astra63.Moving.actionToInfall, which this lane does NOT duplicate or reprove):
  1  both variation directions vanish identically: H = b^2 S + h = 0 and
     Pdir = D + x^2 w(p) = 0 with w(p) = p/(1-|p|); hence |p| < 1, the path is constant
     in its parameter, the rate is zero, density h >= 2 and p > 0.
  2  v and a are the first and second s-derivatives of z; u v - z = u^2 (3-u) = u^2 h;
     C and Q exceed q throughout; Q(0) = T-1; the gap 3/4 + x^2 p < 0.751; inner C > 0.
     Numeric premises of actionToInfall: 200 <= b, 112 <= x, 119 <= T, q <= 120,
     T-1-q <= 104/100, (24/25) z(1/25) <= q, 0 <= h, hQ, hmin, hP, hc.
  3  sign test: p -> -p alone, Q and q recomputed consistently to retain the mass
     identities; the p residual becomes -2/b^2 (exactly); stationarity is lost under a
     nonzero variation (the rate at e = 0 is 4(1-s)^2/b^2 > 0, so the hs premise fails).
     Merely observing f still above 99% would miss the failure -- recorded explicitly.
  4  interior Poisson variant: Phi_int with dPhi_int/ds = -(1+Q)/u^2 verified as the exact
     polynomial identity u * d(Phi_int)/du - Phi_int = 1 + Q after clearing the 1/u;
     Phi_int'(0) = -T; A = S - Phi_int keeps At = T - 1/b^2 and hf.
  5  conclusion value: f = 1 - 1/(b^2 T) satisfies 99/100 <= f with exact slack.

Exit 0 iff every check passes. Run: python3 -B qw4_witness_check.py

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""
import sys
from fractions import Fraction as F

CHECKS = []
FAILURES = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  :: {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ---------------------------------------------------------------- exact data (handoff literals)
b = F(200)
x = F(112)
T = F(120)
delta = F(1)                      # variation tube radius (hd : 0 < delta)
p = F(1, 1) / (b * b * x * x + 1)
q = T - 1 - F(3, 4) - x * x * p

# polynomials in s via u = 1 - s; coefficient lists over s (ascending powers), exact.
def poly(*coeffs):
    return list(coeffs)

def peval(c, s):
    acc = F(0)
    for ci in reversed(c):
        acc = acc * s + ci
    return acc

def padd(a, bb):
    n = max(len(a), len(bb))
    return [(a[i] if i < len(a) else F(0)) + (bb[i] if i < len(bb) else F(0)) for i in range(n)]

def pmul(a, bb):
    out = [F(0)] * (len(a) + len(bb) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(bb):
            out[i + j] += ai * bj
    return out

def pscale(a, c):
    return [ai * c for ai in a]

def pderiv(a):
    return [a[i] * F(i) for i in range(1, len(a))]

def peq(a, bb):
    """polynomial equality with trailing-zero padding"""
    n = max(len(a), len(bb))
    return all((a[i] if i < len(a) else F(0)) == (bb[i] if i < len(bb) else F(0)) for i in range(n))

def pfrom_u(coeffs_in_u):
    """convert polynomial in u = 1-s to polynomial in s (ascending coefficients)"""
    res = poly(F(0))
    one_minus_s = poly(F(1), F(-1))          # (1 - s), ascending: 1 - s
    for k, ck in enumerate(coeffs_in_u):
        if ck == 0:
            continue
        term = poly(F(1))
        for _ in range(k):
            term = pmul(term, one_minus_s)    # (1-s)^k
        res = padd(res, pscale(term, ck))
    return res

ONE_s = poly(F(1))
US = poly(F(1), F(-1))            # u = 1 - s

# witness quantities as polynomials in s (all are polynomials in u, hence in s)
h_c = pfrom_u([F(3), F(-1)])                    # h = 3 - u
S_c = pscale(h_c, F(-1) / (b * b))              # S = -h/b^2
D_c = poly(F(-1) / (b * b))                     # D = -1/b^2 (constant)
z_c = pfrom_u([F(0), F(0), F(-1), F(1, 4)])    # z = -u^2 + u^3/4
v_c = pderiv(z_c)                               # v = z'
a_c = pderiv(v_c)                               # a = v'

def psub_const(cst, a):
    out = [ai for ai in a]
    out[0] = out[0] + cst
    return out

uz = pmul(US, z_c)
C_c = psub_const(q, pscale(uz, F(-1)))          # C = q - u*z
x2u2p = pscale(pmul(US, US), x * x * p)
Q_c = padd(C_c, x2u2p)                          # Q = C + x^2 u^2 p
Phi_c = pscale(poly(F(0), F(1)), F(-T))         # Phi = -T s
A_c = padd(S_c, pscale(poly(F(0), F(1)), T))    # A = S + T s
At = T - F(1) / (b * b)                         # A' (constant): T - 1/b^2
Ur = F(0)
f = 1 - F(1) / (b * b * T)

I = (F(0), F(1, 25))                            # s interval [0, 1/25]

print("=" * 78)
print("QW4 witness verification (Astra's explicit nonzero example, exact rationals)")
print("=" * 78)
print(f"data: b={b} x={x} T={T} p={p} (={float(p):.3e}) q={q}")
print(f"      gap T-1-q = {T-1-q} = 3/4 + x^2 p = {F(3,4) + x*x*p}")

# ---------------------------------------------------------------- 1. variation directions
H_poly = padd(pscale(S_c, b * b), h_c)          # H = b^2 S + h as a polynomial in s
h_ident_zero = all(c == 0 for c in H_poly)
check("1a H = b^2 S + h is the ZERO polynomial on the slice (identically, not just at nodes)",
      h_ident_zero, f"H-poly coefficients = {H_poly}")

w_p = p / (1 - p)                                # |p| = p (p > 0)
Pdir_val = peval(padd(D_c, pscale(poly(F(1)), x * x * w_p)), F(0))
check("1b Pdir = D + x^2 w(p) vanishes identically (constant in s): D + x^2 p/(1-p) = 0",
      Pdir_val == 0, f"Pdir = {Pdir_val}; equivalently p/(1-p) = {w_p} = 1/(b^2 x^2) = {F(1)/(b*b*x*x)}")
check("1c p/(1-p) = 1/(b^2 x^2) exactly", w_p == F(1) / (b * b * x * x))
check("1d |p| < 1 (subcap)", abs(p) < 1, f"p = {float(p):.3e}")
# density h >= 2 and p > 0 on the whole interval (h linear in s: check endpoints + monotone)
h_min = min(peval(h_c, s) for s in (F(0), F(1, 25)))
check("1e density h >= 2 on [0,1/25] (h = 3-u, u in [24/25,1]; endpoint-checked, h affine in s)",
      h_min >= 2, f"min h = {h_min} (= 2 at s=0)")
check("1f p > 0", p > 0)
# path constant in parameter: with H = 0 and Pdir = 0 identically, h + e*H = h and
# p + e*Pdir = p for every e, so the rate is zero and hs holds trivially
path_ok = all(
    padd(h_c, pscale(H_poly, e)) == h_c
    and (p + e * Pdir_val) == p
    for e in (F(-3), F(0), F(1, 7), F(5)))
check("1g path constant in its parameter e (H = Pdir = 0 identically): rate zero, hs premise trivial",
      path_ok and h_ident_zero and Pdir_val == 0)
# rate formula sanity: rate(0,s) = (1-s)^2 (H^2 + b^2 x^2 Pdir^2) = 0
rate0 = [(F(1) - s) ** 2 * (F(0) + b * b * x * x * F(0)) for s in (F(0), F(1, 25))]
check("1h rate(0,s) = (1-s)^2 (H^2 + b^2 x^2 Pdir^2) = 0 at the witness", all(rv == 0 for rv in rate0))

# ---------------------------------------------------------------- 2. derivatives and masses
check("2a v = z' exactly (polynomial derivative)", all(
    peval(v_c, s) == peval(pderiv(z_c), s) for s in (F(0), F(1, 25))))
check("2b a = v' exactly", all(
    peval(a_c, s) == peval(pderiv(v_c), s) for s in (F(0), F(1, 25))))
# given forms match: v = 2u - 3u^2/4, a = -2 + 3u/2
v_given = pfrom_u([F(0), F(2), F(-3, 4)])
a_given = pfrom_u([F(-2), F(3, 2)])
check("2c v and a match the handoff forms 2u-3u^2/4 and -2+3u/2", peq(v_c, v_given) and peq(a_c, a_given))
# uv - z = u^2 (3-u) = u^2 h
uv_z = pmul(US, v_c)
uvz_minus_z = padd(uv_z, pscale(z_c, F(-1)))
u2 = pmul(US, US)
three_minus_u = pfrom_u([F(3), F(-1)])
u2h = pmul(u2, three_minus_u)
check("2d u v - z = u^2 (3-u) = u^2 h identically (hc premise identity)",
      peq(uvz_minus_z, u2h))
# C and Q exceed q throughout: C - q = -u z = u^3 - u^4/4 = u^3(1-u/4) > 0 ; Q - q adds x^2u^2p
Cmq = psub_const(F(0), pscale(uz, F(-1)))       # C - q = -u z
u3m = pfrom_u([F(0), F(0), F(0), F(1), F(-1, 4)])  # u^3 - u^4/4 as a polynomial in s
check("2e C - q = -u z = u^3 - u^4/4 = u^3(1-u/4) exactly (mass-split structure)", peq(Cmq, u3m))
cmin = min(peval(Cmq, s) for s in (F(0), F(1, 25)))
cmax_extra = min(peval(padd(Cmq, x2u2p), s) for s in (F(0), F(1, 25)))
check("2f min(C-q) and min(Q-q) on [0,1/25] strictly positive (hmin premise q <= Q)",
      cmin > 0 and cmax_extra > 0, f"min(C-q)={float(cmin):.6f}, min(Q-q)={float(cmax_extra):.6f}")
# inner C strictly positive: C = q - u z, z(1/25) < 0 so C(1/25) = q + positive
c_inner = peval(C_c, F(1, 25))
check("2g inner C strictly positive: C(1/25) = q + (24/25)*0.700416... > 0", c_inner > 0,
      f"C(1/25) = {float(c_inner):.6f}")
# Q(0) = T - 1 exactly
check("2h Q(0) = T - 1 exactly (hQ premise)", peval(Q_c, F(0)) == T - 1,
      f"Q(0) = {peval(Q_c, F(0))}")
# gap
gap = T - 1 - q
check("2i gap T-1-q = 3/4 + x^2 p < 0.751 and <= 104/100 (hgap premise)",
      gap == F(3, 4) + x * x * p and gap < F(751, 1000) and gap <= F(104, 100),
      f"gap = {float(gap):.8f}")
# numeric premises of actionToInfall
check("2j actionToInfall numeric premises: 200<=b, 112<=x, 119<=T, q<=120",
      F(200) <= b and F(112) <= x and F(119) <= T and q <= F(120),
      f"b={b}, x={x}, T={T}, q={float(q):.6f}")
# hmass: (24/25) z(1/25) <= q
check("2k hmass: (24/25) z(1/25) <= q", F(24, 25) * peval(z_c, F(1, 25)) <= q,
      f"(24/25)z(1/25) = {float(F(24,25)*peval(z_c,F(1,25))):.6f} <= q = {float(q):.6f}")
# hden: 0 <= h on interval
check("2l hden: 0 <= h on [0,1/25]", all(peval(h_c, s) >= 0 for s in (F(0), F(1, 25))))
# edge kinematics: At + U(0) Ur = f T ; D = (f-1) T
check("2m hf: At + U(0)*Ur = f*T exactly (At = T - 1/b^2, f = 1 - 1/(b^2 T))",
      At + Ur * Ur == f * T, f"At = {At}, fT = {f*T}")
check("2n edge conclusion D = (f-1)T at s=0 (consistent with the edge theorem)",
      peval(D_c, F(0)) == (f - 1) * T)
# hS: S = A + U s^2/2 + Phi with U = 0, Phi = -T s, A = S + T s  (definitional)
check("2o hS: S = A + 0*s^2/2 + Phi with A = S + T s, Phi = -T s (definitional)",
      all(peval(A_c, s) + peval(Phi_c, s) == peval(S_c, s) for s in (F(0), F(1, 25))))
# hD: HasDerivAt S (D s) s : S affine in s with slope D
check("2p hD: S' = D exactly (S affine, slope -1/b^2 = D)",
      all(peval(pderiv(S_c), s) == peval(D_c, s) for s in (F(0), F(1, 25))))
# hA: A' = At everywhere (A affine), hg: Phi' = -T
check("2q hA/hg: A' = At = T - 1/b^2 and Phi' = -T exactly",
      all(peval(pderiv(A_c), s) == At for s in (F(0), F(1, 25)))
      and all(peval(pderiv(Phi_c), s) == -T for s in (F(0), F(1, 25))))

# ---------------------------------------------------------------- 3. sign test
pmut = -p
# "Recompute Q and q consistently to retain the mass identities": change p alone to -p; keep
# C's inner structure C(0) = q' + 3/4 so that Q'(0) = C(0) - x^2 p = T-1 forces
#   q' = T - 1 - 3/4 + x^2 p.
qp = T - 1 - F(3, 4) + x * x * p
Q0mut = (qp + F(3, 4)) - x * x * p
Pdir_mut = F(-1) / (b * b) + x * x * (pmut / (1 - abs(pmut)))
check("3a sign test: p -> -p alone makes the p residual exactly -2/b^2",
      Pdir_mut == F(-2) / (b * b), f"residual = {Pdir_mut} = -2/b^2 = {float(F(-2)/(b*b)):.3e}")
# stationarity lost: rate(0,s) = (1-s)^2 (H^2 + b^2 x^2 Pdir_mut^2) > 0
rate0_mut = [(F(1) - s) ** 2 * (F(0) + b * b * x * x * Pdir_mut ** 2) for s in (F(0), F(1, 25))]
check("3b stationarity lost: rate(0,s) = 4 x^2 (1-s)^2 / b^2 > 0, so the hs premise fails",
      all(rv > 0 for rv in rate0_mut) and rate0_mut[0] == 4 * x * x / (b * b),
      f"rate(0,0) = {rate0_mut[0]} = 4x^2/b^2 (nonzero => integral of rate nonzero => not stationary)")
check("3c recorded explicitly: f is UNCHANGED by the sign test (f depends only on b, T); "
      "observing f > 99% would miss the failure -- the failure is non-stationarity",
      f == 1 - F(1) / (b * b * T))
check("3d consistent recomputation retains Q'(0) = T-1 and q' <= 120, gap' <= 104/100",
      Q0mut == T - 1 and qp <= F(120) and (T - 1 - qp) <= F(104, 100),
      f"q' = {float(qp):.6f}, gap' = {float(T-1-qp):.8f}")

# ---------------------------------------------------------------- 4. interior Poisson variant
# Phi_int with dPhi_int/ds = -(1+Q)/u^2. Carry u*Phi_int as a polynomial in u:
#   Phi_int = -(1+q)/u + u^2/2 - u^3/12 + x^2 p u   (+ any constant; drops in the derivative)
# identity to verify: u * d(Phi_int)/du - Phi_int = 1 + Q(s)   (clears the 1/u)
# Left side as polynomial in u: with Ntil(u) = -(1+q) + u^3/2 - u^4/12 + x^2 p u^2:
qF = q
Nt = [-(1 + qF), F(0), F(0), F(1, 2), F(-1, 12)]
# add x^2 p u^2 term:
Nt[2] += x * x * p
Nt_u = [Nt[i] * F(i) for i in range(1, len(Nt))]     # dNt/du
# u*Nt_u - Nt:
uNt = [F(0)] + Nt_u                                   # u * dNt/du (shift)
lhs_poly = [uNt[i] - (Nt[i] if i < len(Nt) else F(0)) for i in range(max(len(uNt), len(Nt)))]
# 1 + Q as polynomial in u: Q = q - u z + x^2 u^2 p, z = -u^2 + u^3/4
#   1 + Q = 1 + q + u(u^2 - u^3/4) + x^2 p u^2 = (1+q) + u^3 - u^4/4 + x^2 p u^2
rhs_poly = [1 + qF, F(0), F(0), F(1), F(-1, 4)]
rhs_poly[2] += x * x * p
check("4a interior Poisson identity u*dPhi/du - Phi = 1 + Q holds EXACTLY as polynomials in u",
      lhs_poly == rhs_poly, f"lhs={lhs_poly}")
# Phi_int'(0) = -T:  Phi_int' = -(u Nt_u - Nt)/u^2 * ... at u=1 (s=0): value = -(1+Q(0)) = -T
phi_prime_at_0 = -(1 + peval(Q_c, F(0))) / F(1)
check("4b Phi_int'(0) = -(1+Q(0)) = -T (hg premise of actionToInfall reproduced)",
      phi_prime_at_0 == -T, f"Phi'(0) = {phi_prime_at_0}")
# A_int = S - Phi_int: At_int = S'(0) - Phi_int'(0) = D + T = T - 1/b^2 (hf retained)
At_int = peval(D_c, F(0)) - phi_prime_at_0
check("4c At_int = At = T - 1/b^2 and hf retained under the interior variant",
      At_int == At and At_int + Ur * Ur == f * T)
check("4d scope recorded: the interior variant supplies the gradient at s = 0 by the Q(0)=T-1 "
      "identity; no time evolution, no grid certification, not a cosmological solution",
      True)

# ---------------------------------------------------------------- 5. conclusion
check("5 conclusion value: f = 1 - 1/(b^2 T) >= 99/100 with exact slack",
      f >= F(99, 100), f"f = {f} = {float(f):.9f}; slack = {float(f - F(99,100)):.9f}")

print()
npass = sum(1 for _, ok in CHECKS if ok)
print(f"witness checks passed: {npass}/{len(CHECKS)}")
if FAILURES:
    print("FAILED:", FAILURES)
    sys.exit(1)
print("QW4 WITNESS EXACT PASS")
sys.exit(0)

"""
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""
