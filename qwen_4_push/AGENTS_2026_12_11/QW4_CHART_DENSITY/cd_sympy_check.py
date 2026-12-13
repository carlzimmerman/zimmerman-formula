"""QW4_CHART_DENSITY: independent sympy recomputation of the unfixed-chart density of the record.

Lane QW4_CHART_DENSITY, wave 2026-12-11. Carl's decision (2026-12-11). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Everything is recomputed from the metric ds^2 = -N^2 dt^2 + A^2 dr^2 + R^2 dOmega^2 with N, A, R three
INDEPENDENT functions of r, in the pattern of astra_63_push/radial.py (copied logic, record file not edited):
  K1  the diagonal Ricci entries and the Ricci scalar in slot form, theta-free;
  K2  the chart identity  n a R^2 (Rs/2 - Lambda) = gravU - fluxD,  fluxD = d/dr[(R^2 N' + 2 N R R')/A],
      symbolically (function level), symbolically (slot level: residual identically 0) and at rational jets;
  K3  the planted de Sitter and flat jets, exact rationals;
  K4  the generic rational jet G1, exact rational;
  K5  the dark matter density at the Legendre value: 2K L_m = n a R^2 [mu^2 (1/n-1)^2 + 2 a0^2 h(u)],
      u = |n1|/(a0 n a), and its A-slot derivative (the SLP1 Dbulk matter part);
  K6  the gamma-term slot Pi and its A'-derivative dPi/da1 (the gamma term reintroduces A'');
  K7  the two-slot source formula for a stratified density rho(m), m = M a^(-ar) R^(-br):
      A slot = 2K R^2 (ar m rho' - rho), R slot = 2K (br m rho' - 2 rho); isotropic fluid (1,2);
  K8  emission of the Lean transcription (closed forms as Lean text) into cd_tables.lean.frag.

Run: python3 -I cd_sympy_check.py   (assertions enabled; exits nonzero on any failure)
"""
import sys
import sympy as s

if not __debug__:
    raise SystemExit('Run with assertions enabled')

r, theta, Lam = s.symbols('r theta Lambda', real=True)
random_state = 20261211
import random
random.seed(random_state)

coords = [s.Symbol('t'), r, theta, s.Symbol('phi')]
Nr, Ar, Rr = [s.Function(k, positive=True)(r) for k in ('N', 'A', 'R')]
d = lambda v: s.diff(v, r)

def ricci(N, A, R):
    """direct Ricci contraction in radial.py's pattern, signature -+++, diagonal static metric."""
    g = [-N**2, A**2, R**2, R**2 * s.sin(theta)**2]
    I = range(4)
    def connection(k, i, j):
        return (int(k == j) * s.diff(g[k], coords[i]) + int(k == i) * s.diff(g[k], coords[j])
                - int(i == j) * s.diff(g[i], coords[k])) / (2 * g[k])
    G = {(k, i, j): connection(k, i, j) for k in I for i in I for j in I}
    # Ricci_bc = d_a G^a_bc - d_c G^a_ba + G^a_ae G^e_bc - G^a_ce G^e_ba
    out = {}
    for b in I:
        for c in I:
            out[(b, c)] = (sum(s.diff(G[(a, b, c)], coords[a]) - s.diff(G[(a, b, a)], coords[c]) for a in I)
                           + sum(G[(a, a, e)] * G[(e, b, c)] - G[(a, c, e)] * G[(e, b, a)]
                                 for a in I for e in I))
    return out

Ric = ricci(Nr, Ar, Rr)

def _conn(k, i, j):
    g = [-Nr**2, Ar**2, Rr**2, Rr**2 * s.sin(theta)**2]
    return (int(k == j) * s.diff(g[k], coords[i]) + int(k == i) * s.diff(g[k], coords[j])
            - int(i == j) * s.diff(g[i], coords[k])) / (2 * g[k])
Gfun = {(k, i, j): _conn(k, i, j) for k in range(4) for i in range(4) for j in range(4)}
for b, c in [(0, 0), (1, 1), (2, 2), (3, 3)]:
    pass
Ric_diag = {b: s.simplify(Ric[(b, b)]) for b in range(4)}
Rs_fn = s.simplify(sum(Ric[(b, b)] / [-(Nr**2), Ar**2, Rr**2, Rr**2 * s.sin(theta)**2][b] for b in range(4)))

print('# K1 diagonal Ricci entries (function level, simplified):')
for b in range(4):
    print('Ric[%d][%d] =' % (b, b), s.factor(s.simplify(Ric_diag[b])))
print('Rs =', s.factor(s.simplify(Rs_fn)))
assert s.simplify(s.diff(Rs_fn, theta)) == 0, 'Rs must be theta-free'

# ---- slot form ----
n, n1, n2, a, a1, a2, rr, r1, r2 = s.symbols('n n1 n2 a a1 a2 R r1 r2', real=True)
REPL = [(s.diff(Nr, r, 2), n2), (s.diff(Ar, r, 2), a2), (s.diff(Rr, r, 2), r2),
        (s.diff(Nr, r), n1), (s.diff(Ar, r), a1), (s.diff(Rr, r), r1),
        (Nr, n), (Ar, a), (Rr, rr)]

def to_slots(e):
    e = s.expand(e)
    for old, new in REPL:
        e = e.subs(old, new)
    return s.simplify(e)

RsU = s.expand(to_slots(Rs_fn))
RicSlots = {b: s.expand(to_slots(Ric_diag[b])) for b in range(4)}
print('\n# K1 slot forms:')
print('RsU =', s.factor(RsU))
for b in range(4):
    print('Ric%d =' % b, s.factor(RicSlots[b]))

# ---- K2: the chart identity, function level ----
grav_fn = Nr * (Ar + d(Rr)**2 / Ar - Lam * Ar * Rr**2) + 2 * d(Nr) * Rr * d(Rr) / Ar
F_fn = (Rr**2 * d(Nr) + 2 * Nr * Rr * d(Rr)) / Ar
lhs_fn = Nr * Ar * Rr**2 * (Rs_fn / 2 - Lam)
resid_fn = s.simplify(lhs_fn - grav_fn + s.diff(F_fn, r))
print('\n# K2 function-level identity residual:', resid_fn)
assert resid_fn == 0

gravU = s.expand(to_slots(grav_fn))
fluxD = s.expand(to_slots(s.diff(F_fn, r)))
print('# K2 gravU slots =', s.factor(gravU))
print('# K2 fluxD slots =', s.factor(fluxD))
resid_slots = s.expand(n * a * rr**2 * (RsU / 2 - Lam) - gravU + fluxD)
print('# K2 slot-level identity residual (must be identically 0):', s.simplify(resid_slots))
assert s.simplify(resid_slots) == 0

# ---- K3/K4: planted and generic rational jets ----
def val(expr, jet):
    e = expr
    for k, v in jet.items():
        e = e.subs(SYMS[k] if isinstance(k, str) else k, v)
    return s.nsimplify(s.simplify(e))

SYMS = dict(n=n, n1=n1, n2=n2, a=a, a1=a1, a2=a2, rr=rr, r1=r1, r2=r2, Lam=Lam, r=r)

JETS = {
 'dS': dict(n=s.Rational(1, 2), n1=s.Rational(-3, 2), n2=s.Rational(-6), a=s.Integer(2), a1=s.Integer(6),
            a2=s.Integer(60), rr=s.Integer(1), r1=s.Integer(1), r2=s.Integer(0), Lam=s.Rational(9, 4), r=s.Integer(1)),
 'flat': dict(n=s.Integer(1), n1=s.Integer(0), n2=s.Integer(0), a=s.Integer(1), a1=s.Integer(0), a2=s.Integer(0),
              rr=s.Integer(2), r1=s.Integer(1), r2=s.Integer(0), Lam=s.Integer(1), r=s.Integer(2)),
 'G1': dict(n=s.Rational(3, 2), n1=s.Rational(1, 2), n2=s.Rational(-1, 3), a=s.Rational(5, 2),
            a1=s.Rational(-1, 4), a2=s.Rational(2, 7), rr=s.Rational(7, 4), r1=s.Rational(3, 5),
            r2=s.Rational(-2, 9), Lam=s.Rational(1, 2), r=s.Rational(3, 2)),
}
PLANT = {}
print('\n# K3/K4 planted jets (exact rationals):')
for name, jet in JETS.items():
    rsv = val(RsU, jet); gv = val(gravU, jet); fv = val(fluxD, jet)
    ident = val(n * a * rr**2 * (RsU / 2 - Lam), jet)
    PLANT[name] = dict(RsU=str(rsv), gravU=str(gv), fluxD=str(fv), ident=str(ident))
    print('%s: RsU = %s   gravU = %s   fluxD = %s   n*a*rr^2*(RsU/2-Lam) = %s   gravU-fluxD = %s'
          % (name, rsv, gv, fv, ident, s.simplify(gv - fv)))
    assert s.simplify(gv - fv - ident) == 0
assert PLANT['dS']['RsU'] == '9' and PLANT['dS']['gravU'] == '-5/2' and PLANT['dS']['fluxD'] == '-19/4'
assert PLANT['dS']['ident'] == '9/4'
assert PLANT['flat']['RsU'] == '0' and PLANT['flat']['gravU'] == '-2' and PLANT['flat']['fluxD'] == '2'
assert PLANT['flat']['ident'] == '-4'

# ---- random rational jets: the identity at exact rational arithmetic ----
worst = s.Integer(0)
for trial in range(300):
    q = lambda: s.Rational(random.randint(-40, 40), random.randint(1, 37))
    jet = dict(n=s.Rational(random.randint(1, 9), 4) + 2, n1=q(), n2=q(), a=s.Rational(random.randint(1, 9), 3) + 2,
               a1=q(), a2=q(), rr=s.Rational(random.randint(1, 9), 2) + 2, r1=q(), r2=q(), Lam=q())
    if jet['n'] <= 0 or jet['a'] <= 0 or jet['rr'] <= 0:
        continue
    resid = val(s.expand(n * a * rr**2 * (RsU / 2 - Lam) - gravU + fluxD), jet)
    worst = max(worst, abs(resid))
print('\n# K2 random rational jets: worst |identity residual| over 300 draws:', worst)
assert worst == 0

# ---- K5: dark matter density at the Legendre value ----
a0, mu, K, p = s.symbols('a0 mu K p', positive=True)
u = s.Abs(n1) / (a0 * n * a)
h = lambda z: z - s.log(1 + z)
Dm = n * a * rr**2 * (mu**2 * (1 / n - 1)**2 + 2 * a0**2 * h(u))
dDm = s.simplify(s.diff(Dm, a))
print('\n# K5 matter density A-slot: d/da [n a R^2 (mu^2(1/n-1)^2 + 2 a0^2 h(u))] / n =')
print(s.factor(dDm / n))
Erad_m = s.simplify(dDm / n - rr**2 * (mu**2 * (1 / n - 1)**2 + 2 * a0**2 * (u / (1 + u) - s.log(1 + u))))
print('# K5 residual against SLP1 Erad matter bracket (must be 0):', Erad_m)
assert Erad_m == 0

# ---- K6: Pi and its A'-derivative ----
pfun = s.Function('p', positive=True)(r)
# static radial P: Pi = G^bc (d_b P_c - Gam^d_bc P_d) - G^bc P_b A_c,  A_c = acceleration of the clock = (N'/N) on r
Pi = (1 / Ar**2) * (s.diff(pfun, r) - (s.diff(Ar, r) / Ar) * pfun - (s.diff(Nr, r) / Nr) * pfun
                    + 2 * (s.diff(Rr, r) / Rr) * pfun)
p1 = s.symbols('p1', real=True)
SYMS.update(p=p, p1=p1)
Pi_slots = s.expand(Pi.subs({s.diff(pfun, r): p1, pfun: p, s.diff(Ar, r): a1, s.diff(Nr, r): n1,
                             s.diff(Rr, r): r1, Ar: a, Nr: n, Rr: rr}))
print('\n# K6 Pi slots =', s.factor(Pi_slots))
dPi_da1 = s.simplify(s.diff(Pi_slots, a1))
print('# K6 dPi/da1 =', s.factor(dPi_da1))
assert s.simplify(dPi_da1) != 0
# planted value of dPi/da1 at n = a = rr = 1, n1 = 1, a1 = -1/4, p = 3/5, p1 = -2/7
PJ = dict(n=s.Integer(1), a=s.Integer(1), rr=s.Integer(1), n1=s.Integer(1), a1=s.Rational(-1, 4),
          p=s.Rational(3, 5), p1=s.Rational(-2, 7), r1=s.Integer(0))
dPiP = val(dPi_da1, PJ)
PiP = val(Pi_slots, PJ)
print('# K6 planted: Pi = %s, dPi/da1 = %s (expect -p/a^3 = -3/5)' % (PiP, dPiP))
assert dPiP == s.Rational(-3, 5), dPiP

# ---- K7: two-slot source formula for a stratified density ----
# rho(m) = m^k (polytrope, k > 0) and rho = c m (dust): exact symbolic checks of both slots.
M, ar, br, kk = s.symbols('M ar br k', positive=True)
rhoP = lambda m: m**kk
rhoD = lambda m: s.Symbol('c0', positive=True) * m
for name, rho in (('polytrope m^k', rhoP), ('dust c*m', rhoD)):
    m_sub = M / (a**ar * rr**br)
    Lm = -rho(m_sub)
    SA = s.simplify(s.diff(n * a * rr**2 * Lm, a) / n)
    SR = s.simplify(s.diff(n * a * rr**2 * Lm, rr) / (n * a * rr))
    ms = s.Symbol('ms', positive=True)
    drho = s.diff(rho(ms), ms).subs(ms, m_sub)
    pr = (m_sub * drho - rho(m_sub))
    pt = (br / 2 * m_sub * drho - rho(m_sub))
    print('# K7 [%s] A-slot/n =' % name, s.factor(SA))
    print('# K7 [%s] R-slot/(n a R) =' % name, s.factor(SR))
    assert s.simplify(SA - rr**2 * (ar * m_sub * drho - rho(m_sub))) == 0
    assert s.simplify(SR - (br * m_sub * drho - 2 * rho(m_sub))) == 0
    if name.startswith('polytrope'):
        SA_iso = s.simplify(SA.subs(ar, 1))
        SR_iso = s.simplify(SR.subs({ar: 1, br: 2}))
        prI = s.simplify(pr.subs(ar, 1))
        assert s.simplify(SA_iso - rr**2 * prI) == 0           # per 2K: A slot = R^2 p_r
        assert s.simplify(SR_iso - 2 * pr.subs({ar: 1, br: 2})) == 0   # per 2K: R slot = 2 p_t
        print('# K7 isotropic (1,2): p_r = p_t =', s.factor(prI), '; per-2K A slot = R^2 p_r, R slot = 2 p_t')
        # anisotropy: br != 2 ar splits p_r from p_t
        print('# K7 layer (1,4): p_r =', s.factor(pr), ' p_t =', s.factor(pt.subs(ar, 1)))
        assert s.simplify(pr - pt.subs(ar, 1)) != 0
    else:
        print('# K7 dust: A slot =', s.simplify(SA), '; at ar = 1 it is', s.simplify(SA.subs(ar, 1)), '(must be 0)')
        print('# K7 dust: p_r =', s.simplify(pr), '(must be 0); R slot at br = 2 =', s.simplify(SR.subs(br, 2)), '(must be 0)')
        assert s.simplify(SA.subs(ar, 1)) == 0
        assert s.simplify(pr) == 0
        assert s.simplify(SR.subs(br, 2)) == 0


# ---- K9: the A-slot mass of the divergence (d fluxD / da) and the A-derivative of Pi ----
fluxDa = s.expand(s.simplify(s.diff(fluxD, a)))
print('\n# K9 d fluxD / da in slots =', s.factor(fluxDa))
# it must be the r-derivative of -(R^2 N' + 2 N R R')/A^2 (the total-derivative character of the A slot)
Fnum = Rr**2 * s.diff(Nr, r) + 2 * Nr * Rr * s.diff(Rr, r)
tgt = s.expand(to_slots(-s.diff(Fnum / Ar**2, r)))
print('# K9 target -d/dr[(R^2 N\' + 2 N R R\')/A^2] in slots =', s.factor(tgt))
assert s.simplify(fluxDa - tgt) == 0
print('# K9 fluxD A-slot is exactly the total r-derivative of -(R^2 N\' + 2 N R R\')/A^2: True')
Pi_a = s.expand(s.simplify(s.diff(Pi_slots, a)))
print('# K9 dPi/da in slots =', s.factor(Pi_a))
Pi_a_P = val(Pi_a, PJ)
print('# K9 planted dPi/da = %s' % Pi_a_P)

# ---- K8: Lean transcription ----
def lean(e, slots):
    """emit e as Lean 4 real arithmetic (fractions kept as num/den, no negative powers)."""
    num, den = s.fraction(s.cancel(s.expand(e)))
    def rec(x):
        if x.is_Number:
            if x.is_Integer:
                return '(%d : ℝ)' % int(x)
            q = s.Rational(x)
            return '(%d / %d : ℝ)' % (q.p, q.q)
        if x.is_Symbol:
            nm = str(x)
            if nm == 'R':
                return 'rr'
            return slots.get(nm, nm)
        if x.is_Pow:
            b, ex = x.as_base_exp()
            if ex.is_Integer and ex >= 1:
                return '(%s) ^ %d' % (rec(b), int(ex))
            if ex == s.Rational(1, 2):
                return 'Real.sqrt (%s)' % rec(b)
            raise NotImplementedError('power ' + str(x))
        if x.is_Mul:
            return '(' + ' * '.join(rec(a) for a in x.args) + ')'
        if x.is_Add:
            return '(' + ' + '.join(rec(a) for a in x.args) + ')'
        if x.func == s.sin:
            return 'Real.sin (%s)' % rec(x.args[0])
        if x.func == s.cos:
            return 'Real.cos (%s)' % rec(x.args[0])
        if x.func == s.tan:
            return 'Real.tan (%s)' % rec(x.args[0])
        if x.func == s.cot:
            return 'Real.cos (%s) / Real.sin (%s)' % (rec(x.args[0]), rec(x.args[0]))
        if x.func == s.Abs:
            return '|%s|' % rec(x.args[0])
        if x.func == s.log:
            return 'Real.log (%s)' % rec(x.args[0])
        if x.func == s.exp:
            return 'Real.exp (%s)' % rec(x.args[0])
        raise NotImplementedError(str(x))
    body = rec(num) if den == 1 else '(%s) / (%s)' % (rec(num), rec(den))
    return body

SLOTS = {'n': 'n', 'n1': 'n1', 'n2': 'n2', 'a': 'a', 'a1': 'a1', 'a2': 'a2', 'R': 'rr', 'r1': 'r1', 'r2': 'r2',
         'theta': 'theta', 'Lambda': 'Lam'}
SUBS = {Nr: n, s.diff(Nr, r): n1, s.diff(Nr, r, 2): n2,
        Ar: a, s.diff(Ar, r): a1, s.diff(Ar, r, 2): a2,
        Rr: rr, s.diff(Rr, r): r1, s.diff(Rr, r, 2): r2}

def emit3(name, sig, f):
    outer = []
    for k in range(4):
        inner = ['![' + ', '.join(f(k, i, j) for j in range(4)) + ']' for i in range(4)]
        outer.append('![' + ', '.join(inner) + ']')
    return 'def %s (%s) : Fin 4 → Fin 4 → Fin 4 → ℝ :=\n  ![%s]' % (name, sig, ', '.join(outer))

def emit1(name, sig, f):
    return 'def %s (%s) : Fin 4 → ℝ :=\n  ![%s]' % (name, sig, ', '.join(f(b) for b in range(4)))

frag = ['/- Closed-form tables, emitted by cd_sympy_check.py K8 and PROVED equal to the record objects in',
        '   QW4CD_Geom.lean. Do not edit by hand: rerun the script. -/', '']
frag.append('/-- the lowered metric of the static field: diag(-N^2, A^2, R^2, R^2 sin^2 theta). -/')
frag.append('def lowcf (n a rr θ : ℝ) : Fin 4 → Fin 4 → ℝ :=\n  ![![(-(n ^ 2)), 0, 0, 0], ![0, (a ^ 2), 0, 0], ![0, 0, (rr ^ 2), 0], ![0, 0, 0, ((rr ^ 2) * (Real.sin θ) ^ 2)]]')
frag.append('')
frag.append('/-- Christoffel symbols Gam^a_bc of the static field (slots n, n1, a, a1, rr, r1, theta). -/')
frag.append(emit3('Gamcf', 'n n1 a a1 rr r1 θ : ℝ',
                  lambda k, i, j: lean(to_slots(Gfun[(k, i, j)].subs(SUBS)), SLOTS)))
frag.append('')
frag.append('/-- d Gam^a_bc / dr in slots (second derivatives of N, A, R enter). -/')
frag.append(emit3('dGrcf', 'n n1 n2 a a1 a2 rr r1 r2 : ℝ',
                  lambda k, i, j: lean(to_slots(s.diff(Gfun[(k, i, j)], r).subs(SUBS)), SLOTS)))
frag.append('')
frag.append('/-- d Gam^a_bc / d theta in slots. -/')
frag.append(emit3('dGtcf', 'n n1 a a1 rr r1 θ : ℝ',
                  lambda k, i, j: lean(to_slots(s.diff(Gfun[(k, i, j)], theta).subs(SUBS)), SLOTS)))
frag.append('')
frag.append('/-- the diagonal Ricci tensor Ric_bb in slots (b = 0,1,2,3; the phi-phi entry carries sin^2 theta). -/')
frag.append(emit1('Riccf', 'n n1 n2 a a1 a2 rr r1 r2 θ : ℝ', lambda b: lean(RicSlots[b], SLOTS)))
frag.append('')
frag.append('/-- the Ricci scalar in slots, theta-free. -/')
frag.append('def RsU (n n1 n2 a a1 a2 rr r1 r2 : ℝ) : ℝ :=\n  ' + lean(RsU, SLOTS))
frag.append('')
frag.append("/-- the gravity part of the chart density: N (A + R'^2/A - Lam A R^2) + 2 N' R R'/A. -/")
frag.append('def gravU (Lam n n1 a r1 rr : ℝ) : ℝ :=\n  ' + lean(gravU, SLOTS))
frag.append('')
frag.append("/-- the divergence d/dr[(R^2 N' + 2 N R R')/A] in slots. -/")
frag.append('def fluxD (n n1 n2 a a1 rr r1 r2 : ℝ) : ℝ :=\n  ' + lean(fluxD, SLOTS))
frag.append('')
frag.append("/-- the A-slot mass of the divergence: d/dr of -(R^2 N' + 2 N R R')/A^2 in slots. -/")
frag.append('def fluxDa (n n1 n2 a a1 rr r1 r2 : ℝ) : ℝ :=\n  ' + lean(fluxDa, SLOTS))
frag.append('')
frag.append('/-- the dark matter density per sqrt(-g), P eliminated at the Legendre value. -/')
frag.append('def Ldark (a0 mu K n n1 a : ℝ) : ℝ :=\n  mu ^ 2 * (1 / n - 1) ^ 2 / (2 * K) + a0 ^ 2 / K * SRA1.legH (|n1| / (a0 * n * a))')
frag.append('')
frag.append('/-- the A-slot closed form of Pi at fixed p, p1 (K6), for the gamma term. -/')
frag.append('def Picf (n n1 a a1 p p1 rr r1 : ℝ) : ℝ :=\n  ' + lean(Pi_slots, SLOTS))
open('cd_tables.lean.frag', 'w').write('\n'.join(frag) + '\n')
print('\n# K8 wrote cd_tables.lean.frag')
print('# K8 RsU = ' + lean(RsU, SLOTS))
print('# K8 fluxD = ' + lean(fluxD, SLOTS))
print('# K8 Picf = ' + lean(Pi_slots, SLOTS))
print('\ncd_sympy_check: ALL PASS')

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.
