#!/usr/bin/env python3
"""QW4_SLIP_LIFT computer-algebra anchor check (sympy). Carl's decision (2026-12-11). Information only;
adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Every number this lane quotes from the density's slots is printed by this script. Exact symbolic identities
K1-K5, K7; K6 is a numerical rate audit on the exact symbolic residuals (no finite differences).
  K1  the A-slot partial of SLP1.Dbulk equals n * SLP1.Erad (the record's own L2)
  K2  closed forms of dD/dn, dD/dn1, dD/drr, dD/dr1, dD/da, exact at rational jet points
  K3  the three slot residuals along the common family: zeroth order 0 in all, A slot first order = SLP1.E1,
      the N- and R-slot first-order coefficients EN1, ER1, and eps^2-finite remainders
  K4  sector orders (Lam, mu, a0), per slot, exact
  K5  branch independence of the first-order coefficients (eps > 0 vs eps < 0)
  K6  rate audit: |R(eps) - eps R1| = O(eps^2) at the same rate in all three slots
  K7  the mu rescaling identity mu^2 -> M^2/eps
"""
import math, random
import sympy as sp

a0p, mup, M = sp.symbols('a0p mup M', positive=True)
Lam, mu, eps, r, X = sp.symbols('Lam mu eps r X', real=True)
jn, jn1, ja, jr1, jrr = sp.symbols('jn jn1 ja jr1 jrr', real=True)
P, Q = sp.symbols('P Q', real=True)          # Phi(r), Psi(r)
p1, p2, s1, s2 = sp.symbols('p1 p2 s1 s2', real=True)   # Phi', Phi'', Psi', Psi''

def legH(u):
    return u - sp.log(1 + u)

def Dbulk(n, n1, a, r1, rr, Lamv):
    """SLP1.Dbulk verbatim (the record's density)."""
    u = sp.Abs(n1)/(a0p*n*a)
    return (n*(a + r1**2/a - Lamv*a*rr**2) + 2*n1*rr*r1/a
            + n*a*rr**2*(mup**2*(1/n - 1)**2 + 2*a0p**2*legH(u)))

def Erad(n, n1, a, r1, rr, Lamv):
    """SLP1.Erad verbatim."""
    u = sp.Abs(n1)/(a0p*n*a)
    return (1 - (r1/a)**2 - 2*(n1/n)*rr*r1/a**2 - Lamv*rr**2
            + rr**2*(mup**2*(1/n - 1)**2 + 2*a0p**2*(u/(1 + u) - sp.log(1 + u))))

ok_all = True
def rep(name, ok, detail=""):
    global ok_all
    ok_all = ok_all and ok
    print("%s %s %s" % (name, "PASS" if ok else "FAIL", detail))

# ---------------- K1 ----------------
k1 = sp.simplify(sp.diff(Dbulk(jn, jn1, ja, jr1, jrr, Lam), ja) - jn*Erad(jn, jn1, ja, jr1, jrr, Lam))
rep("K1 A-slot partial = n*Erad (exact)", sp.simplify(k1) == 0)

# ---------------- K2: closed forms at rational jet points ----------------
Dn_c = (-Lam*a0p*ja**3*jn**3*jrr**2 - Lam*ja**2*jn**2*jrr**2*sp.Abs(jn1)
  - 2*a0p**3*ja**3*jn**3*jrr**2*sp.log(1 + sp.Abs(jn1)/(a0p*ja*jn))
  - 2*a0p**2*ja**2*jn**2*jrr**2*sp.log(1 + sp.Abs(jn1)/(a0p*ja*jn))*sp.Abs(jn1)
  + 2*a0p**2*ja**2*jn**2*jrr**2*sp.Abs(jn1)
  + a0p*ja**3*jn**3*jrr**2*mup**2 + a0p*ja**3*jn**3 - a0p*ja**3*jn*jrr**2*mup**2
  + a0p*ja*jn**3*jr1**2 + ja**2*jn**2*jrr**2*mup**2*sp.Abs(jn1) + ja**2*jn**2*sp.Abs(jn1)
  - ja**2*jrr**2*mup**2*sp.Abs(jn1) + jn**2*jr1**2*sp.Abs(jn1))/(ja*jn**2*(a0p*ja*jn + sp.Abs(jn1)))
Dn1_c = 2*jrr*(a0p*ja*jn*jr1 + a0p*ja*jn1*jrr + jr1*sp.Abs(jn1))/(ja*(a0p*ja*jn + sp.Abs(jn1)))
Drr_c = (-2*Lam*ja*jn*jrr - 4*a0p**2*ja*jn*jrr*sp.log(1 + sp.Abs(jn1)/(a0p*ja*jn))
  + 4*a0p*jrr*sp.Abs(jn1) + 2*ja*jn*jrr*mup**2 - 4*ja*jrr*mup**2 + 2*ja*jrr*mup**2/jn
  + 2*jn1*jr1/ja)
Dr1_c = 2*(jn*jr1 + jn1*jrr)/ja

rnd = random.Random(11)
slots = {'n': jn, 'n1': jn1, 'rr': jrr, 'r1': jr1, 'a': ja}
targets = {'n': Dn_c, 'n1': Dn1_c, 'rr': Drr_c, 'r1': Dr1_c, 'a': jn*Erad(jn, jn1, ja, jr1, jrr, Lam)}
worst = {k: 0.0 for k in targets}
for _ in range(40):
    s = {a0p: sp.Rational(rnd.randint(9, 17), 10), mup: sp.Rational(rnd.randint(8, 16), 10),
         Lam: sp.Rational(rnd.randint(-7, 7), 10), jn: sp.Rational(rnd.randint(7, 17), 10),
         jn1: sp.Rational(rnd.randint(-18, 18), 10), ja: sp.Rational(rnd.randint(7, 17), 10),
         jr1: sp.Rational(rnd.randint(-18, 18), 10), jrr: sp.Rational(rnd.randint(4, 26), 10)}
    for k, v in slots.items():
        s_inv = {kk: vv for kk, vv in s.items() if kk != v}
        f = Dbulk(jn, jn1, ja, jr1, jrr, Lam).subs(s_inv)
        got = sp.diff(f, v).subs({v: s[v]})
        worst[k] = max(worst[k], abs(float(got - targets[k].subs(s))))
rep("K2 five closed forms exact at 40 rational jet points", all(w < 1e-18 for w in worst.values()),
    ', '.join('%s %.0e' % (k, w) for k, w in worst.items()))

# ---------------- K3: the three slot residuals along the common family ----------------
ph, ps = sp.Function('ph'), sp.Function('ps')
Pr, Qr = ph(r), ps(r)
jet = {jn: 1 + eps*Pr, jn1: eps*sp.diff(Pr, r), ja: 1 - eps*Qr,
       jr1: 1 - eps*(Qr + r*sp.diff(Qr, r)), jrr: r*(1 - eps*Qr), Lam: eps*Lam}
def qabs(z):
    return getattr(z, 'func', None) == sp.Abs and z.args[0].has(eps)
def abs_pos(e):
    return e.replace(qabs, lambda z: eps*sp.Abs(sp.simplify(z.args[0]/eps)))
def abs_neg(e):
    return e.replace(qabs, lambda z: -eps*sp.Abs(sp.simplify(z.args[0]/eps)))

def residuals(ab):
    EA = ab((jn*Erad(jn, jn1, ja, jr1, jrr, Lam)).subs(jet)/(jn.subs(jet)))
    EN = ab(Dn_c.subs(jet)) - sp.diff(ab(Dn1_c.subs(jet)), r)
    ER = ab(Drr_c.subs(jet)) - sp.diff(ab(Dr1_c.subs(jet)), r)
    return EA, EN, ER

EA_p, EN_p, ER_p = residuals(abs_pos)
EA1 = sp.expand(sp.diff(EA_p, eps).subs(eps, 0))
EN1 = sp.expand(sp.diff(EN_p, eps).subs(eps, 0))
ER1 = sp.expand(sp.diff(ER_p, eps).subs(eps, 0))
E1rec = sp.expand(2*r*(sp.diff(Qr, r) - sp.diff(Pr, r)) - Lam*r**2)
rep("K3a zeroth order zero in all three slots (right branch)",
    sp.simplify(EA_p.subs(eps, 0)) == 0 and sp.simplify(EN_p.subs(eps, 0)) == 0
    and sp.simplify(ER_p.subs(eps, 0)) == 0)
rep("K3b A-slot first order = SLP1.E1", sp.expand(EA1 - E1rec) == 0)
print("  EA1 =", sp.factor(EA1))
print("  EN1 =", sp.factor(EN1))
print("  ER1 =", sp.factor(ER1))
for nm, E, R1 in (("EA", EA_p, EA1), ("EN", EN_p, EN1), ("ER", ER_p, ER1)):
    quot = sp.simplify((E - eps*R1)/eps**2)
    val = sp.limit(quot, eps, 0)
    rep("K3c %s remainder = eps^2 * finite" % nm, val not in (sp.oo, -sp.oo, sp.zoo, sp.nan),
        "quotient at 0 = %s" % sp.simplify(val))
# sector split of EN1 / ER1 (substituting the jet symbols at eps=0)
def at0(e):
    return sp.expand(sp.simplify(e.subs({Pr: P, Qr: Q, sp.diff(Pr, r): p1, sp.diff(Pr, r, 2): p2,
                                          sp.diff(Qr, r): s1, sp.diff(Qr, r, 2): s2})))
print("  EN1 = %s ; split: mu %s | law %s | gravity %s | Lam %s" % (sp.factor(at0(EN1)),
      sp.factor(2*mup**2*r**2*P), sp.factor(-4*r*p1 - 2*r**2*p2),
      sp.factor(2*r**2*s2 + 4*r*s1), sp.factor(-Lam*r**2)))
print("  ER1 = %s ; split: mu 0 | law 0 | gravity %s | Lam %s" % (sp.factor(at0(ER1)),
      sp.factor(-2*r*p2 + 2*r*s2 - 2*p1 + 2*s1), sp.factor(-2*Lam*r)))

# ---------------- K4: sector orders ----------------
muT  = jn*ja*jrr**2*mup**2*(1/jn - 1)**2
lamT = -Lam*jn*ja*jrr**2
uu = sp.Abs(jn1)/(a0p*ja*jn)
# the law sector's slot partials, analytic (|x|*sign x = x used; valid through n1 = 0)
lawpart = {'n': 2*a0p**2*ja*jrr**2*(legH(uu) - uu**2/(1 + uu)),
           'n1': 2*jrr**2*jn1/(jn*ja*(1 + uu)),
           'a': 2*a0p**2*jn*jrr**2*(legH(uu) - uu**2/(1 + uu)),
           'rr': 4*a0p**2*jn*ja*jrr*legH(uu),
           'r1': sp.Integer(0)}
def sector_slot(T, slot, ab):
    if slot == 'A':
        return ab((sp.diff(T, ja)/jn).subs(jet))
    if slot == 'N':
        return ab(sp.diff(T, jn).subs(jet)) - sp.diff(ab(sp.diff(T, jn1).subs(jet)), r)
    if slot == 'R':
        return ab(sp.diff(T, jrr).subs(jet)) - sp.diff(ab(sp.diff(T, jr1).subs(jet)), r)
print("K4 sector orders (exact; 'order k' = divisible by eps^k with a finite quotient at eps=0):")
table = {}
def law_slot(slot):
    """the law sector's contribution to a slot partial / slot residual along the family"""
    if slot in lawpart:
        return abs_pos(lawpart[slot].subs(jet))
    if slot == 'A':
        return abs_pos((lawpart['a']/jn).subs(jet))
    if slot == 'N':
        return abs_pos(lawpart['n'].subs(jet)) - sp.diff(abs_pos(lawpart['n1'].subs(jet)), r)
    if slot == 'R':
        return abs_pos(lawpart['rr'].subs(jet)) - sp.diff(abs_pos(lawpart['r1'].subs(jet)), r)
for secname, T in (("Lam", lamT), ("mu", muT), ("law", None)):
    for slot in ('n', 'n1', 'a', 'rr', 'r1', 'N', 'A', 'R'):
        if secname == 'law':
            e = sp.simplify(law_slot(slot))
        elif slot in ('n', 'n1', 'a', 'rr', 'r1'):
            e = sp.simplify(abs_pos(sp.diff(T, {'n': jn, 'n1': jn1, 'a': ja, 'rr': jrr, 'r1': jr1}[slot]).subs(jet)))
        else:
            e = sp.simplify(sector_slot(T, slot, abs_pos))
        c0 = sp.simplify(e.subs(eps, 0))
        c1 = sp.simplify(sp.diff(e, eps).subs(eps, 0))
        order = 0 if c0 != 0 else (1 if sp.simplify(c1) != 0 else 2)
        table[(secname, slot)] = order
        print("  %s sector, %s slot: order %s ; order-1 coefficient %s" %
              (secname, slot, order, sp.factor(sp.expand(c1))))
print()

# ---------------- K5: branch independence ----------------
EA_n, EN_n, ER_n = residuals(abs_neg)
EA1n = sp.expand(sp.diff(EA_n, eps).subs(eps, 0))
EN1n = sp.expand(sp.diff(EN_n, eps).subs(eps, 0))
ER1n = sp.expand(sp.diff(ER_n, eps).subs(eps, 0))
rep("K5a first-order coefficients agree on both branches (A)", sp.expand(EA1n - EA1) == 0)
rep("K5b first-order coefficients agree on both branches (N)", sp.expand(EN1n - EN1) == 0)
rep("K5c first-order coefficients agree on both branches (R)", sp.expand(ER1n - ER1) == 0)
rep("K5d zeroth order zero on the left branch",
    sp.simplify(EA_n.subs(eps, 0)) == 0 and sp.simplify(EN_n.subs(eps, 0)) == 0
    and sp.simplify(ER_n.subs(eps, 0)) == 0)

# ---------------- K6: rate audit on the exact residuals ----------------
Pfun = 1 - sp.Rational(3, 10)*X + sp.Rational(1, 20)*X**2
Qfun = sp.Rational(7, 10) + sp.Rational(1, 5)*X - sp.Rational(1, 50)*X**2
SUBS = {ph(X): Pfun, ps(X): Qfun, sp.Derivative(ph(X), X): sp.diff(Pfun, X),
        sp.Derivative(ph(X), (X, 2)): sp.diff(Pfun, X, 2),
        sp.Derivative(ps(X), X): sp.diff(Qfun, X), sp.Derivative(ps(X), (X, 2)): sp.diff(Qfun, X, 2),
        a0p: 1, mup: 1, Lam: sp.Rational(1, 2)}
def numeric(e, epsv, xv):
    e1 = e.subs({ph(r): Pfun.subs(X, r), ps(r): Qfun.subs(X, r),
                 sp.Derivative(ph(r), r): sp.diff(Pfun, X).subs(X, r),
                 sp.Derivative(ph(r), (r, 2)): sp.diff(Pfun, X, 2).subs(X, r),
                 sp.Derivative(ps(r), r): sp.diff(Qfun, X).subs(X, r),
                 sp.Derivative(ps(r), (r, 2)): sp.diff(Qfun, X, 2).subs(X, r),
                 a0p: 1, mup: 1, Lam: sp.Rational(1, 2)})
    return float(sp.sympify(e1.subs({r: xv, eps: epsv})))
print("K6 rate audit (exact residuals, symbolic then evaluated):")
rates = []
for xv in (1, 2):
    c = [numeric(EA1, 0, xv), numeric(EN1, 0, xv), numeric(ER1, 0, xv)]
    for slot, nm in enumerate(('A', 'N', 'R')):
        sec = (EA_p, EN_p, ER_p)[slot]
        epsl = [1e-2, 1e-3, 1e-4, 1e-5]
        rem = [abs(numeric(sec, e, xv) - e*c[slot]) for e in epsl]
        rat = [rem[i+1]/rem[i] for i in range(3)]
        rate = math.log(rat[-1])/math.log((1e-5)/(1e-4)) if rat[-1] > 0 else float('nan')
        rates.append(rate)
        print("  r=%s slot=%s: |R - eps*R1| %s ; ratios %s ; rate %.3f ; R1 %.9f"
              % (xv, nm, ["%.2e" % q for q in rem], ["%.3f" % q for q in rat], rate, c[slot]))
rep("K6 all slots: remainder O(eps^2), rate in [1.9, 2.1]", all(1.9 < t < 2.1 for t in rates))

# ---------------- K7 ----------------
rep("K7 mu rescaling identity mu^2 -> M^2/eps",
    sp.simplify((M**2/eps)*((1/(1 + eps*P) - 1)**2) - eps*M**2*P**2/(1 + eps*P)**2) == 0)

print()
print("QW4_SLIP_LIFT SYMPY CHECK", "OK" if ok_all else "FAILED")
raise SystemExit(0 if ok_all else 1)
