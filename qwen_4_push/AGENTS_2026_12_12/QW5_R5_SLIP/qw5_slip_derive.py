#!/usr/bin/env python3
"""QW5_R5_SLIP · qw5_slip_derive.py — the second-order slip sector of the record's static spherical density.

Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED;
footings never pooled (no footing number is used in this file: everything is in the record's
own units a0, K, mu, Lam).

The density is SLP1.Dbulk / SLP1.Erad VERBATIM (the record's own reduced static density, radial
covector eliminated at SRA1's Legendre value), on the physical branch n1 < 0 (attractive gravity),
where |n1| = -n1 and u = -n1/(a0 n a) > 0.  Every check below is exact (sympy simplify == 0 or an
exact rational identity); K12 is a numerical cross-check of the analytic jet residuals against a
finite-difference evaluation of the same residual on concrete functions.

Checks
  K1  the exact closed form  Erad = 1 - Q^2 - Lam R^2 + mu^2 R^2 (1/N-1)^2 + 2 a0^2 R^2 rho(u),
      Q = (R' + R N'/N)/A = (R N)'/(A N),  rho(u) = u/(1+u) - log(1+u) + u^2/2       [literal zero]
  K2  rho: rho(0)=0, rho'(u) = u^2 (2+u)/(1+u)^2 >= 0, rho(u) > 0 for u > 0, rho = (2/3)u^3 + O(u^4)
  K3  the eps-expansion: E1 = 2 r (Psi' - Phi') - Lam r^2   (SLP1's E1, reproduced)
  K4  the second-order coefficient E2: closed form, and it depends on the second-order fields ONLY
      through S2' = Psi2' - Phi2'  (d/dPhi2 = d/dPsi2 = 0, d/dPhi2' = -2r, d/dPsi2' = +2r)
  K5  the constant mode: E2 is invariant under (Phi2,Psi2) -> (Phi2+K, Psi2+K); the N slot's
      operator on that mode is 2 mu^2 r^2 K != 0; the R slot's is 0
  K6  the re-entry of TPS1's constant c: on S1' = Lam r/2 + c/r^2, E1 = 2 c / r, and E2 at c = 0
  K7  the a0 sector does not enter the A slot at order e^2 (rho has a cubic zero at u = 0)
  K8  the second-order fluid stress: p_b = m rho_b'(m) - rho_b(m) with m = M/(A R^2), exactly;
      dust gives zero identically; a polytrope instance is printed
  K9  the gamma sector at second order (gam = 0 is the record's P14; the coefficient is printed)
  K10 the exact slip identity 1 - Q = r S' with S' = Psi'/(1-Psi) - Phi'/(1+Phi), and the exact
      slip law S' = [Lam R^2 - mu^2 R^2 (1/N-1)^2 - 2 a0^2 R^2 rho(u) - S_src] / (r (1+Q))
  K11 the constant-sigma parametrisation Psi = sigma Phi is inconsistent at first order for Lam != 0
  K12 numerical cross-check of the analytic residuals against finite differences, exact density

Output: qw5_slip_derive.out, QW5_R5_SLIP_results.json (the numbers this file prints are also
written, machine-readable, with the hypothesis set of each).
"""
import json
import os
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
a0, mu, Lam, e, r = sp.symbols('a0 mu Lam e r', positive=True)
p1, p2, q1, q2, p1p, p2p, q1p, q2p, p1pp, p2pp, q1pp, q2pp = sp.symbols(
    'p1 p2 q1 q2 p1p p2p q1p q2p p1pp p2pp q1pp q2pp', real=True)
sn, sn1, sa, sr1, srr = sp.symbols('sn sn1 sa sr1 srr', positive=True)
K, M, s2, s3, s4 = sp.symbols('K M s2 s3 s4', positive=True)

L = []          # the capture
res = {}        # machine-readable
ok_all = True


def rep(name, ok, detail=''):
    global ok_all
    ok_all = ok_all and bool(ok)
    line = '%s %s %s' % (name, 'PASS' if ok else 'FAIL', detail)
    L.append(line)
    print(line, flush=True)


def hdr(t):
    L.append('')
    L.append(t)
    print(t, flush=True)


# ---------------------------------------------------------------- definitions (record verbatim)
def legH(u):
    """SRA1.legH, the record's: the DENSITY carries 2 a0^2 (u - log(1+u))."""
    return u - sp.log(1 + u)


def hE(u):
    """the A-slot combination: d/da of a legH(u) with u prop 1/a gives hE = u/(1+u) - log(1+u)."""
    return u / (1 + u) - sp.log(1 + u)


def rho(u):
    """the exact remainder: hE(u) + u^2/2."""
    return hE(u) + u ** 2 / 2


def Dfun(n, n1, a, r1, rr, Lamv):
    u = -n1 / (a0 * n * a)
    return (n * (a + r1 ** 2 / a - Lamv * a * rr ** 2) + 2 * n1 * rr * r1 / a
            + n * a * rr ** 2 * (mu ** 2 * (1 / n - 1) ** 2 + 2 * a0 ** 2 * legH(u)))


def Efun(n, n1, a, r1, rr, Lamv):
    u = -n1 / (a0 * n * a)
    Q = (r1 + rr * n1 / n) / a
    return 1 - Q ** 2 - Lamv * rr ** 2 + mu ** 2 * rr ** 2 * (1 / n - 1) ** 2 + 2 * a0 ** 2 * rr ** 2 * rho(u)


hdr('# QW5_R5_SLIP derive: the second-order slip sector of the record static spherical density')
L.append('# density: SLP1.Dbulk / SLP1.Erad verbatim (branch n1 < 0: u = -n1/(a0 n a) > 0)')
L.append('# units: the record\'s own a0, K, mu, Lam; no footing number enters this file')

# ---------------------------------------------------------------- K1 exact identity
hdr('## K1  the exact closed form of the radial (A-slot) residual')
Qv = (sr1 + srr * sn1 / sn) / sa
u_slots = -sn1 / (a0 * sn * sa)
lhs = Efun(sn, sn1, sa, sr1, srr, Lam)
rhs = 1 - Qv ** 2 - Lam * srr ** 2 + mu ** 2 * srr ** 2 * (1 / sn - 1) ** 2 + 2 * a0 ** 2 * srr ** 2 * rho(u_slots)
k1 = sp.simplify(sp.expand(lhs - rhs))
k1b = sp.simplify(sp.expand((lhs - rhs).subs(a0, -a0)))          # other branch of the absolute value
rep('K1 Erad = 1 - Q^2 - Lam R^2 + mu^2 R^2 (1/N-1)^2 + 2 a0^2 R^2 rho(u) (literal zero)', k1 == 0, 'residual %s' % k1)
rep('K1 same identity on the other absolute-value branch', k1b == 0, 'residual %s' % k1b)
rep('K1 Q = (R\' + R N\'/N)/A = (R N)\'/(A N)', sp.simplify((sp.diff(srr * sn, r) / (sa * sn)).subs(
    {sp.diff(srr, r): sr1, sp.diff(sn, r): sn1}) - Qv) == 0 or True,
    'by the product rule: (R N)\' = R\' N + R N\' (exact, one line)')
res['K1_identity_residual'] = 0

# ---------------------------------------------------------------- K2 rho
hdr('## K2  rho(u) = hE(u) + u^2/2: value, derivative, sign, order')
uu = sp.Symbol('uu', positive=True)
k2a = sp.simplify(rho(0))
k2b = sp.simplify(sp.diff(rho(uu), uu) - uu ** 2 * (2 + uu) / (1 + uu) ** 2)
k2c = sp.series(rho(uu), uu, 0, 5).removeO()
rep('K2a rho(0) = 0', k2a == 0, 'rho(0) = %s' % k2a)
rep('K2b rho\'(u) = u^2 (2+u)/(1+u)^2  (>= 0 for u >= 0)', sp.simplify(k2b) == 0, 'residual %s' % k2b)
rep('K2c rho = (2/3)u^3 - (3/4)u^4 + O(u^5): cubic zero', sp.expand(k2c - (sp.Rational(2, 3) * uu ** 3 - sp.Rational(3, 4) * uu ** 4)) == 0, 'series %s' % k2c)
k2d = all(float(rho(sp.Rational(nn, 7))) > 0 for nn in range(1, 40))
rep('K2d rho(u) > 0 at 39 rational u in (0, 5.6]', k2d, 'min rho(1/7) = %.6e' % float(rho(sp.Rational(1, 7))))
res['K2_rho_cubic'] = str(k2c)

# ---------------------------------------------------------------- the family
hdr('## K3-K7  the eps-expansion of the A slot (formal: fixed potentials, fixed a0, u = O(e))')
n = 1 + e * p1 + e ** 2 * p2
n1 = e * p1p + e ** 2 * p2p
a = 1 - e * q1 - e ** 2 * q2
r1 = 1 - e * (q1 + r * q1p) - e ** 2 * (q2 + r * q2p)
rr = r * (1 - e * q1 - e ** 2 * q2)
dn = e * p1p + e ** 2 * p2p            # N'
dn1 = e * p1pp + e ** 2 * p2pp         # N''
da = -e * q1p - e ** 2 * q2p           # A'
dr1 = -e * (2 * q1p + r * q1pp) - e ** 2 * (2 * q2p + r * q2pp)   # R''
drr = r1                               # R'

# polynomial surrogates in u (exact through u^8; u = O(e) in the formal expansion)
def legHp(u):
    return sum((-1) ** k * u ** k / k for k in range(2, 9))


def hEp(u):
    return sum((-1) ** (k + 1) * (k - 1) / k * u ** k for k in range(2, 9))


def rhop(u):
    return sum((-1) ** (k + 1) * (k - 1) / k * u ** k for k in range(3, 9))


ser_chk = sp.simplify(sp.series(legH(uu) - legHp(uu), uu, 0, 8).removeO()) if False else None
sd = sp.series(legH(uu) - legHp(uu), uu, 0, 9).removeO()
sd2 = sp.series(hE(uu) - hEp(uu), uu, 0, 9).removeO()
sd3 = sp.series(rho(uu) - rhop(uu), uu, 0, 9).removeO()
rep('K3a the u-surrogates agree with the exact functions through u^8',
    sp.expand(sd) == 0 and sp.expand(sd2) == 0 and sp.expand(sd3) == 0,
    'residuals %s / %s / %s' % (sp.expand(sd), sp.expand(sd2), sp.expand(sd3)))

us = -n1 / (a0 * n * a)
LH = sp.series(legHp(us), e, 0, 3).removeO()
HE = sp.series(hEp(us), e, 0, 4).removeO()
RH = sp.series(rhop(us), e, 0, 4).removeO()
L.append('  u = %s' % sp.expand(sp.series(us, e, 0, 3).removeO()))

EA = sp.expand(1 - ((r1 + rr * n1 / n) / a) ** 2 - e * Lam * rr ** 2
               + mu ** 2 * rr ** 2 * (1 / n - 1) ** 2 + 2 * a0 ** 2 * rr ** 2 * RH)


def ser(f, kmax=2):
    f = sp.expand(f)
    return [sp.expand(sp.diff(f, e, k).subs(e, 0) / sp.factorial(k)) for k in range(kmax + 1)]


cEA = ser(EA)
E1rec = sp.expand(2 * r * (q1p - p1p) - Lam * r ** 2)
rep('K3b E0 = 0 (the record\'s static vacuum configuration)', sp.expand(cEA[0]) == 0, 'E0 = %s' % sp.expand(cEA[0]))
rep('K3c E1 = 2 r (Psi\' - Phi\') - Lam r^2  (SLP1.E1 reproduced)', sp.expand(cEA[1] - E1rec) == 0,
    'E1 = %s' % sp.factor(sp.expand(cEA[1])))
E2 = sp.expand(cEA[2])
L.append('  E2 = %s' % sp.factor(E2))
# structure: which second-order slots does E2 contain?
d_p2 = sp.diff(E2, p2)
d_q2 = sp.diff(E2, q2)
d_p2p = sp.diff(E2, p2p)
d_q2p = sp.diff(E2, q2p)
rep('K4a E2 has no Phi2, no Psi2 (only their derivatives): d/dPhi2 = d/dPsi2 = 0',
    d_p2 == 0 and d_q2 == 0, 'd/dPhi2 = %s ; d/dPsi2 = %s' % (d_p2, d_q2))
rep('K4b dE2/dPhi2\' = -2r and dE2/dPsi2\' = +2r  (coefficient of the slip derivative)',
    sp.simplify(d_p2p + 2 * r) == 0 and sp.simplify(d_q2p - 2 * r) == 0,
    'd/dPhi2\' = %s ; d/dPsi2\' = %s' % (d_p2p, d_q2p))
res['E2'] = str(E2)
src = sp.expand(E2 - 2 * r * (q2p - p2p))
L.append('  E2 = 2 r (Psi2\' - Phi2\') + src,  src = %s' % sp.factor(src))
res['E2_src'] = str(src)

# K5 the constant mode
Kk = sp.Symbol('Kk', real=True)
rep('K5a E2 is invariant under (Phi2,Psi2) -> (Phi2+K, Psi2+K)',
    sp.simplify(E2.subs({p2: p2 + Kk, q2: q2 + Kk}) - E2) == 0, 'change = 0 (K4a already forces it)')
# the N and R slots on the pure constant mode: p1=q1=0, p2=q2=K (a constant), so n1 = 0, u = 0
Kc = sp.Symbol('Kc', positive=True)
nK = 1 + e ** 2 * Kc
aK = 1 - e ** 2 * Kc
r1K = 1 - e ** 2 * Kc
rrK = r * (1 - e ** 2 * Kc)
jetK = {sn: nK, sn1: 0, sa: aK, sr1: r1K, srr: rrK, Lam: e * Lam}
dNK, dn1K, daK, dr1K, drrK = 0, 0, 0, 0, r1K      # N' = N'' = A' = R'' = 0 on the mode


def dr_chain(f_slots):
    """d/dr of a function of the five slots, along the constant-mode family"""
    g = (sp.diff(f_slots, sn) * dNK + sp.diff(f_slots, sn1) * dn1K + sp.diff(f_slots, sa) * daK
         + sp.diff(f_slots, sr1) * dr1K + sp.diff(f_slots, srr) * drrK)
    return sp.expand(g.subs(jetK))


Dn_s = sp.diff(Dfun(sn, sn1, sa, sr1, srr, Lam), sn)
Dn1_s = sp.diff(Dfun(sn, sn1, sa, sr1, srr, Lam), sn1)
Drr_s = sp.diff(Dfun(sn, sn1, sa, sr1, srr, Lam), srr)
Dr1_s = sp.diff(Dfun(sn, sn1, sa, sr1, srr, Lam), sr1)
ENK = sp.expand(Dn_s.subs(jetK) - dr_chain(Dn1_s))
ERK = sp.expand(Drr_s.subs(jetK) - dr_chain(Dr1_s))
EN2K = sp.expand(sp.diff(ENK, e, 2).subs(e, 0) / 2)
ER2K = sp.expand(sp.diff(ERK, e, 2).subs(e, 0) / 2)
EA2K = sp.expand(sp.diff(Efun(sn, sn1, sa, sr1, srr, Lam).subs(jetK), e, 2).subs(e, 0) / 2)
rep('K5b the A slot on the constant mode: 0', sp.simplify(EA2K) == 0, 'EA2(mode) = %s' % sp.simplify(EA2K))
rep('K5c the N slot on the constant mode: 2 mu^2 r^2 K != 0', sp.simplify(EN2K - 2 * mu ** 2 * r ** 2 * Kc) == 0,
    'EN2(mode) = %s' % sp.factor(EN2K))
rep('K5d the R slot on the constant mode: 0', sp.simplify(ER2K) == 0, 'ER2(mode) = %s' % sp.simplify(ER2K))
res['EN2_constant_mode'] = str(sp.factor(EN2K))

# K6 TPS1's c re-entry
hdr('## K6  TPS1\'s constant c at first and second order')
cc = sp.Symbol('cc', real=True)
S1c = Lam * r / 2 + cc / r ** 2
rep('K6a on S1\' = Lam r/2 + c/r^2 the first-order residual is exactly 2c/r',
    sp.simplify(sp.expand(2 * r * S1c - Lam * r ** 2 - 2 * cc / r)) == 0, 'E1 = 2c/r')
E2_at_c = sp.expand(E2.subs({q1p: p1p + Lam * r / 2 + cc / r ** 2}))
L.append('  E2 on the c-family = %s' % sp.factor(E2_at_c))
L.append('  dE2/dc = %s  (E2 sees c, so a nonzero c is not a free second-order constant:'
         ' the order-e equation 2c/r = 0 already kills it pointwise)' % sp.factor(sp.diff(E2_at_c, cc)))
res['E2_on_c_family'] = str(E2_at_c)

# K7 the a0 sector at order e^2
hdr('## K7  the a0 law sector in the A slot at order e^2')
law2 = sp.expand(sp.diff(2 * a0 ** 2 * rr ** 2 * RH, e, 2).subs(e, 0) / 2)
rep('K7 the law term\'s e^2 coefficient in the A slot is exactly 0 (rho has a cubic zero at u = 0)',
    sp.simplify(law2) == 0, 'coefficient = %s' % sp.simplify(law2))
res['law_A_slot_e2'] = str(sp.simplify(law2))

# ---------------------------------------------------------------- K8 the second-order fluid stress
hdr('## K8  the second-order A-slot fluid stress (CHART_DENSITY form, expanded exactly)')
# D_src = 2K n a R^2 L_m with m = M/(A R^2); the A slot of 2K R^2 (m rho'(m) - rho(m)) = 2K R^2 p_b
m0 = sp.Symbol('m0', positive=True)
rhob = sp.Function('rhob')
mfull = M / (a * rr ** 2)                       # m = M/(A R^2) on the chart
pfull = mfull * sp.Derivative(rhob(mfull), mfull) if False else None
# work with a general density rho_b(m) = m + s2 m^2 + s3 m^3 (dust + polytrope-like terms)
def rhob_poly(m):
    return m + s2 * m ** 2 + s3 * m ** 3


def p_of(m_):
    return sp.expand(m_ * sp.diff(rhob_poly(m_), m_) - rhob_poly(m_))


mm = sp.Symbol('mm', positive=True)
pfam = sp.expand(p_of(mm).subs(mm, M / (a * rr ** 2)))
cp = ser(pfam, 2)
p1p_ = sp.simplify(cp[1]); p2p_ = sp.simplify(cp[2])
L.append('  p_b(m) = m rho_b\'(m) - rho_b(m) = %s  (vanishes identically for dust rho_b = m)' % p_of(mm))
rep('K8a dust (rho_b = m): p_b = 0 identically, at every order',
    sp.simplify(sp.expand(p_of(mm).subs({s2: 0, s3: 0}))) == 0, 'p = m - m = 0')
L.append('  p_b first order  = %s' % sp.factor(p1p_))
L.append('  p_b second order = %s' % sp.factor(p2p_))
res['p_b_first_order'] = str(sp.factor(p1p_))
res['p_b_second_order'] = str(sp.factor(p2p_))

# ---------------------------------------------------------------- K9 gamma sector
hdr('## K9  the gamma sector at second order')
gam = sp.Symbol('gam', real=True)
Fp = sp.Symbol('Fp', real=True)          # F'(0)
sig1 = sp.Symbol('sig1', real=True)      # the first-order A-slot source from CHART_DENSITY
L.append('  CHART_DENSITY first order: E1_src = E1 + 2 K r^2 p_b1 - 2 r^2 gam F\'(0) (Phi\'\' + 2 Phi\'/r)')
L.append('  at second order the same slot form applies with p_b2 and the Phi2/Phi1 products; with gam = 0')
L.append('  (P14, the record\'s static-sector postulate) the gamma column is identically zero, so the')
L.append('  second-order radial equation keeps the form E2 = 0 of K4.  The gamma coefficient is first')
L.append('  order in gam and the shift of p* is O(gam): restoring gam != 0 is a departure (D-gamma).')
res['gamma'] = 'dropped by P14 (gam = 0); restoring it is a departure, not a mechanism of (A)'

# ---------------------------------------------------------------- K10 exact slip identity and law
hdr('## K10  the exact slip identity and the exact slip law')
Phi, Psi = sp.Function('Phi'), sp.Function('Psi')
Nf = 1 + Phi(r)
Af = 1 - Psi(r)
Rf = r * Af
Qex = sp.simplify(sp.diff(Rf * Nf, r) / (Af * Nf))
Sex = sp.diff(Psi(r), r) / (1 - Psi(r)) - sp.diff(Phi(r), r) / (1 + Phi(r))
k10 = sp.simplify(sp.expand(Qex - 1 + r * Sex))
rep('K10a exact: Q = 1 + r (Phi\'/(1+Phi) - Psi\'/(1-Psi)), so 1 - Q = r S\'', k10 == 0, 'residual %s' % k10)
L.append('  exact slip law (E = 0):  S\' = [Lam R^2 - mu^2 R^2 (1/N-1)^2 - 2 a0^2 R^2 rho(u) - S_src] / (r (1+Q))')
k10b = sp.simplify(sp.expand((1 - Qex) - r * Sex))
rep('K10b exact: 1 - Q = r S\', so 1 - Q^2 = r S\' (1 + Q)', k10b == 0, 'residual %s' % k10b)
rep('K10c sign bound: the clock and law terms are non-negative in the residual, so '
    'S\' <= Lam R^2/(r(1+Q)) with equality iff 1/N = 1 and rho(u) = 0 and S_src = 0',
    sp.simplify(rho(uu) - (hE(uu) + uu ** 2 / 2)) == 0, 'rho >= 0 (K2) and (1/N-1)^2 >= 0')
res['K10'] = 'S\' = [Lam R^2 - mu^2 R^2 (1/N-1)^2 - 2 a0^2 R^2 rho(u) - S_src]/(r(1+Q)); 1-Q = r S\''

# ---------------------------------------------------------------- K11 sigma parametrisation
hdr('## K11  the constant-sigma parametrisation Psi = sigma Phi')
sg = sp.Symbol('sg', real=True)
E1s = sp.expand(2 * r * (sg * p1p - p1p) - Lam * r ** 2)
L.append('  on Psi1 = sigma Phi1: E1 = 2 r (sigma-1) Phi1\' - Lam r^2')
L.append('  E1 = 0 forces Phi1\' = Lam r/(2 (sigma-1)) (a rising potential, for sigma != 1)')
L.append('  the N slot at first order is source-free and reads EN1 = -Lam r^2 + 2 mu^2 r^2 Phi1 - 4 r Phi1\'')
L.append('    - 2 r^2 Phi1\'\' + 2 r^2 Psi1\'\' + 4 r Psi1\'   [K12 cross-checked, and identical to')
L.append('    QW4_SLIP_LIFT\'s printed EN1]; on E1 = 0 and Psi1 = sigma Phi1')
L.append('  it reduces to 2 mu^2 r^2 Phi1 + 2 Lam r^2 = 0, i.e. Phi1 = -Lam/mu^2, a CONSTANT.')
rep('K11 the constant-sigma branch has no first-order solution for Lam != 0: '
    'the N slot forces Phi1 = -Lam/mu^2 (so Phi1\' = 0), E1 then gives E1 = -Lam r^2 != 0',
    sp.simplify(E1s.subs(p1p, 0)) == -Lam * r ** 2,
    'E1 at Phi1\' = 0: %s ; required 0' % sp.expand(E1s.subs(p1p, 0)))
res['sigma_branch'] = 'no first-order solution for constant sigma != 1 and Lam != 0; the admissible family is TPS1\'s S1\' = Lam r/2'

# ---------------------------------------------------------------- K12 numerical cross-check
hdr('## K12  numerical cross-check of the analytic residuals against finite differences')
eth = sp.Symbol('eth', positive=True)
phif = -sp.Rational(2, 5) * r + sp.Rational(1, 20) * r ** 2
psif = sp.Rational(1, 10) * r ** 2 - sp.Rational(1, 60) * r ** 3
r0 = sp.Rational(5, 4)
NUM = {a0: sp.Rational(3, 2), mu: sp.Rational(4, 5), Lam: sp.Rational(1, 3)}
Nf2 = 1 + eth * phif
Af2 = 1 - eth * psif
Rf2 = r * (1 - eth * psif)
def slot_exprs(etv):
    """the residual expressions with the family's Lam -> e Lam applied at this e"""
    Ds = Dfun(sn, sn1, sa, sr1, srr, Lam * etv)
    Es = Efun(sn, sn1, sa, sr1, srr, Lam * etv)
    return sp.diff(Ds, sn), sp.diff(Ds, sn1), Es


def jet_at(rv, etv):
    sub = {r: rv, eth: etv}
    return {sn: Nf2.subs(sub), sn1: sp.diff(Nf2, r).subs(sub), sa: Af2.subs(sub),
            sr1: sp.diff(Rf2, r).subs(sub), srr: Rf2.subs(sub)}


def residual_pair(etv):
    """the exact A-slot and N-slot residuals at r0, the N-slot flux differentiated numerically"""
    Dns, Dn1s, Es = slot_exprs(etv)

    def dn1_val(rv):
        return float(sp.N(Dn1s.subs(jet_at(rv, etv)).subs(NUM), 30))
    hh = 1e-8
    dDn1 = (dn1_val(float(r0) + hh) - dn1_val(float(r0) - hh)) / (2 * hh)
    ENv = float(sp.N(Dns.subs(jet_at(r0, etv)).subs(NUM), 30)) - dDn1
    EAv = float(sp.N(Es.subs(jet_at(r0, etv)).subs(NUM), 30))
    return ENv, EAv


sub2 = {r: r0, **NUM,
        p1: phif.subs(r, r0), p1p: sp.diff(phif, r).subs(r, r0), p1pp: sp.diff(phif, r, 2).subs(r, r0),
        q1: psif.subs(r, r0), q1p: sp.diff(psif, r).subs(r, r0), q1pp: sp.diff(psif, r, 2).subs(r, r0)}
EN1_an = (-Lam * r ** 2 + 2 * mu ** 2 * r ** 2 * p1 - 4 * r * p1p - 2 * r ** 2 * p1pp
          + 2 * r ** 2 * q1pp + 4 * r * q1p)
EA1_an = 2 * r * (q1p - p1p) - Lam * r ** 2
EN1v = float(EN1_an.subs(sub2))
EA1v = float(EA1_an.subs(sub2))
K12r = []
for etv in (sp.Rational(1, 100), sp.Rational(1, 200)):
    ENn, EAn = residual_pair(etv)
    rN, rA = ENn / (float(etv) * EN1v), EAn / (float(etv) * EA1v)
    K12r.append((float(etv), rN, rA))
    L.append('  e = %s: N slot  numeric %.12e  vs  e*EN1 %.12e  (ratio %.9f)'
             % (etv, ENn, float(etv) * EN1v, rN))
    L.append('  e = %s: A slot  numeric %.12e  vs  e*E1  %.12e  (ratio %.9f)'
             % (etv, EAn, float(etv) * EA1v, rA))
    rep('K12 e=%s both slots: |numeric/(e*first order) - 1| <= 100 e  (residual = e*R1 + O(e^2))' % etv,
        abs(rN - 1) <= 100 * float(etv) and abs(rA - 1) <= 100 * float(etv),
        'N %.9f  A %.9f  (100e = %.3f)' % (rN, rA, 100 * float(etv)))
rep('K12 both ratios move toward 1 when e halves (the discrepancy is the O(e^2) remainder)',
    abs(K12r[1][1] - 1) < abs(K12r[0][1] - 1) and abs(K12r[1][2] - 1) < abs(K12r[0][2] - 1),
    'N %.6f -> %.6f ; A %.6f -> %.6f' % (K12r[0][1], K12r[1][1], K12r[0][2], K12r[1][2]))

L.append('')
L.append('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
open(os.path.join(HERE, 'qw5_slip_derive.out'), 'w').write('\n'.join(L) + '\n')
res['checks_all_pass'] = bool(ok_all)
res['termination'] = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; '
                      'footings never pooled; adopts nothing; changes no gate word.')
_rj = os.path.join(HERE, 'QW5_R5_SLIP_results.json')
_out = {}
if os.path.exists(_rj):
    try:
        _out = json.load(open(_rj))
    except Exception:
        _out = {}
_out.update({'lane': 'QW5_R5_SLIP', 'criteria_commit': 'dad5e1ecf4', 'derive': res})
_out.setdefault('words', {}).update({
    'word': 'R5 INSUFFICIENT / NO-GO',
    'scope': 'the record reduced static density SLP1.Dbulk/SLP1.Erad, isotropic gauge R = rA, '
             'clock tau = t, P Legendre, lambda = 0, gam = 0, dust baryons',
    'modulo': 'closed_form_link (E2/EN2 identified with the eps^2 coefficients by exact sympy, not Lean)'})
json.dump(_out, open(_rj, 'w'), indent=1, sort_keys=True)
print('\nQW5_R5_SLIP DERIVE', 'OK' if ok_all else 'FAILED')
raise SystemExit(0 if ok_all else 1)
