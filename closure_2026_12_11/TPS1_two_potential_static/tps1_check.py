# TPS1 design check (computer algebra and sampling; a check, not a proof).
# Two potentials N = 1 + phi, B = 1 - psi, q = phi', s = psi' (n1 = q, b1 = -s) in SRA1's P-eliminated reduced density
# lstar; the leading density L2, the exact remainder Rem2, slot derivatives, the two Euler-Lagrange expressions EPsi, EPhi,
# the first integral of the slip, the reduction to the one-potential equation, the witnesses, the exact slot derivatives
# of lstar, and the sign of the first variation.
import random
import sympy as sp
import mpmath as mp

out = []
def rep(tag, ok, extra=''):
    out.append(f'{tag}: {ok}{(" " + extra) if extra else ""}')

r, K, a0, Lam, mu = sp.symbols('r K a0 Lam mu', positive=True)
phi, psi, q, s, c = sp.symbols('phi psi q s c', real=True)
n, n1, b, b1 = sp.symbols('n n1 b b1', real=True)
H = sp.Function('H')                       # stands for legH in the purely algebraic identities
legH = lambda u: u - sp.log(1 + u)

def lstar_sym(n, n1abs, b, b1, h):
    lgrav = r**2*(4*n1*b1 + 2*n*b1**2/b)/(4*K) - Lam*n*b**3*r**2/(2*K)
    lmat = n*b**3*r**2*(mu**2*(1/n - 1)**2/(2*K) + a0**2/K*h(n1abs/(a0*n*b)))
    return lgrav, lmat

Q = sp.Symbol('Q', nonnegative=True)       # Q = |q|
def L2(phi, psi, q, s, Qabs, h):
    return (-q*s/K + s**2/(2*K) - Lam*(1 + phi - 3*psi)/(2*K) + mu**2*phi**2/(2*K) + a0**2/K*h(Qabs/a0))
def Rem2(phi, psi, q, s, Qabs, h):
    return (s**2*(phi + psi)/(2*K*(1 - psi))
            - Lam*((1 + phi)*(1 - psi)**3 - (1 + phi - 3*psi))/(2*K)
            + mu**2*phi**2/(2*K)*((1 - psi)**3/(1 + phi) - 1)
            + a0**2/K*((1 + phi)*(1 - psi)**3*h(Qabs/(a0*(1 + phi)*(1 - psi))) - h(Qabs/a0)))

# ---- (1) the identity, algebraic (H generic), with n1 = q, |n1| = Q
g_, m_ = lstar_sym(1 + phi, Q, 1 - psi, -s, H)
lhs = (g_ + m_).subs(n1, q)
lhs = lhs.subs({n1: q})
g_, m_ = (r**2*(4*q*(-s) + 2*(1 + phi)*s**2/(1 - psi))/(4*K) - Lam*(1 + phi)*(1 - psi)**3*r**2/(2*K),
          (1 + phi)*(1 - psi)**3*r**2*(mu**2*(1/(1 + phi) - 1)**2/(2*K) + a0**2/K*H(Q/(a0*(1 + phi)*(1 - psi)))))
res = sp.simplify(g_ + m_ - r**2*(L2(phi, psi, q, s, Q, H) + Rem2(phi, psi, q, s, Q, H)))
rep('K1 identity lstar(1+phi, q, 1-psi, -s) = r^2 (L2 + Rem2), residual', res == 0, str(res))

# ---- diagonal: L2 = FPC1A5.Ldens a0 K mu 0 Lam (-Lam/K) phi q, with Lgrad = -(a0^2/K) Fj(q^2/a0^2)
Fj = lambda X: sp.Rational(1, 2)*(X - 2*sp.sqrt(X) + 2*sp.log(1 + sp.sqrt(X)))
qp = sp.Symbol('qp', positive=True)
for sgn in (1, -1):
    qq = sgn*qp
    Ld = -(a0**2/K)*Fj(qq**2/a0**2) - Lam/(2*K) + mu**2*(phi + 0)**2/(2*K) - (-(Lam/K))*phi
    res = sp.simplify(sp.expand_log(L2(phi, phi, qq, qq, qp, legH) - Ld, force=True))
    rep(f'K2 diagonal L2 = A5 Ldens (density slot -Lam/K), q sign {sgn}, residual', res == 0, str(res))
rep('K2b q = 0: L2(phi,phi,0,0) - Ldens', sp.simplify(L2(phi, phi, 0, 0, 0, legH)
     - (-(a0**2/K)*0 - Lam/(2*K) + mu**2*phi**2/(2*K) + Lam/K*phi)) == 0)

# ---- the slip part of the leading density (D7): L2 - L2 on the diagonal = (s - q)^2/(2K) + 3 Lam (psi - phi)/(2K)
d7 = sp.simplify(L2(phi, psi, q, s, Q, H) - L2(phi, phi, q, q, Q, H) - ((s - q)**2/(2*K) + 3*Lam*(psi - phi)/(2*K)))
rep('K2c slip part L2(phi,psi,q,s) - L2(phi,phi,q,q) = (s-q)^2/(2K) + 3 Lam (psi-phi)/(2K), residual', d7 == 0, str(d7))

# ---- Rem2 on the diagonal = SRA1.Rem
Rem = (q**2*phi/(K*(1 - phi)) - Lam*(2*phi**3 - phi**4)/(2*K) + mu**2*phi**2/(2*K)*((1 - phi)**3/(1 + phi) - 1)
       + a0**2/K*((1 + phi)*(1 - phi)**3*H(Q/(a0*(1 - phi**2))) - H(Q/a0)))
d = sp.simplify(Rem2(phi, phi, q, q, Q, H).subs(H(Q/(a0*(1 + phi)*(1 - phi))), H(Q/(a0*(1 - phi**2)))) - Rem)
rep('K3 Rem2(phi, phi, q, q) = SRA1.Rem(phi, q), residual', d == 0, str(d))
rep('K4 Rem2 at phi = psi = 0', sp.simplify(Rem2(0, 0, q, s, Q, legH)) == 0)

# ---- non-zero test point off the diagonal: a0 = Lam = mu = K = 1, phi = 0, psi = 1/2, q = s = 0
val = Rem2(0, sp.Rational(1, 2), 0, 0, 0, legH).subs({a0: 1, Lam: 1, mu: 1, K: 1})
rep('K5 Rem2 1 1 1 1 0 (1/2) 0 0 =', sp.nsimplify(sp.simplify(val)) == sp.Rational(-5, 16), str(sp.simplify(val)))

# ---- ratio scan and hand per-term bounds (K = 1; K Rem2 does not depend on K)
mp.mp.dps = 30
def lh(u): return u - mp.log(1 + u)
def terms(a0v, Lv, muv, ph, ps, qv, sv):
    T1 = sv**2*(ph + ps)/(2*(1 - ps))
    T2 = -Lv*((1 + ph)*(1 - ps)**3 - (1 + ph - 3*ps))/2
    T3 = muv**2*ph**2/2*((1 - ps)**3/(1 + ph) - 1)
    u = abs(qv)/a0v
    T4 = a0v**2*((1 + ph)*(1 - ps)**3*lh(abs(qv)/(a0v*(1 + ph)*(1 - ps))) - lh(u))
    return T1, T2, T3, T4
random.seed(20261211)
worst = mp.mpf(0); wpt = None; hand_ok = True; NPTS = 400000
for i in range(NPTS):
    mode = i % 4
    if mode == 0:
        ph, ps = random.uniform(-0.5, 0.5), random.uniform(-0.5, 0.5)
    elif mode == 1:
        ph, ps = random.choice([-0.5, 0.5]) * random.random()**0.05, random.choice([-0.5, 0.5]) * random.random()**0.05
    elif mode == 2:
        e = 10**random.uniform(-8, -0.3); ph, ps = e*random.uniform(-1, 1), e*random.uniform(-1, 1)
    else:
        ph, ps = random.choice([-0.5, 0.5]), random.choice([-0.5, 0.5])
    ph, ps = mp.mpf(ph), mp.mpf(ps)
    a0v = mp.mpf(10**random.uniform(-4, 4)); Lv = mp.mpf(random.choice([-1, 1])*10**random.uniform(-6, 6))
    muv = mp.mpf(10**random.uniform(-6, 6)) if random.random() < 0.8 else mp.mpf(0)
    qv = mp.mpf(random.choice([-1, 1])*10**random.uniform(-6, 6)) if random.random() < 0.9 else mp.mpf(0)
    sv = mp.mpf(random.choice([-1, 1])*10**random.uniform(-6, 6)) if random.random() < 0.9 else mp.mpf(0)
    if random.random() < 0.2: Lv = mp.mpf(0)
    T1, T2, T3, T4 = terms(a0v, Lv, muv, ph, ps, qv, sv)
    e = abs(ph) + abs(ps)
    lead = qv**2 + sv**2 + muv**2*ph**2 + abs(Lv)*e + a0v**2*lh(abs(qv)/a0v)
    if e == 0 or lead == 0: continue
    ratio = abs(T1 + T2 + T3 + T4)/(e*lead)
    if ratio > worst: worst, wpt = ratio, (float(a0v), float(Lv), float(muv), float(ph), float(ps), float(qv), float(sv))
    # hand per-term bounds (design note section 2)
    u = abs(qv)/a0v
    if not (abs(T1) <= 1*e*sv**2*(1 + 1e-20)
            and abs(T2) <= 2*abs(Lv)*e*e*(1 + 1e-20)
            and abs(T3) <= 5*e*muv**2*ph**2*(1 + 1e-20)
            and abs(T4) <= (mp.mpf('7.125')*e*a0v**2*lh(u) + mp.mpf('4.5')*e*qv**2)*(1 + 1e-20) + mp.mpf(10)**-25):
        hand_ok = False
rep(f'K6 ratio scan |K Rem2| / ((|phi|+|psi|)(q^2+s^2+mu^2 phi^2+|Lam|(|phi|+|psi|)+a0^2 legH(|q|/a0))), {NPTS} points, worst',
    True, mp.nstr(worst, 8) + ' at (a0, Lam, mu, phi, psi, q, s) = ' + str(wpt))
rep('K6b hand per-term bounds |T1|<=e s^2, |T2|<=2|Lam|e^2, |T3|<=5e mu^2 phi^2, |T4|<=7.125 e a0^2 h + 4.5 e q^2 hold on every point', hand_ok)
rep('K6c per-term constants sum to at most 7.125 per leading term (hand constant 8); chosen C = 40 >= 5 x worst', 40 >= 5*worst)

# ---- (2) slot derivatives of L2
for sgn in (1, -1):
    qq = sgn*qp
    Lq = L2(phi, psi, q, s, sp.Abs(q), legH)
    d_s = sp.simplify(sp.diff(Lq, s) - (s - q)/K)
    d_psi = sp.simplify(sp.diff(Lq, psi) - 3*Lam/(2*K))
    d_phi = sp.simplify(sp.diff(Lq, phi) - (-Lam/(2*K) + mu**2*phi/K))
    Lqq = L2(phi, psi, qq, s, qp, legH)
    d_q = sp.simplify(sp.diff(Lqq, qp)*sgn - (-s/K + a0*qq/(K*(a0 + qp))))
    rep(f'K7 slot derivatives of L2 (q sign {sgn}): s, psi, phi, q residuals', d_s == 0 and d_psi == 0 and d_phi == 0 and d_q == 0,
        str((d_s, d_psi, d_phi, d_q)))
# q = 0: difference quotient of the law term is O(h)
hq = sp.Symbol('h', positive=True)
lawq = a0**2/K*legH(sp.Abs(hq)/a0)
rep('K7b law term derivative at q = 0 is 0 (limit of difference quotient)', sp.limit(lawq/hq, hq, 0, '+') == 0)
x = sp.Symbol('x', real=True)
gq = a0*x/(a0 + sp.Abs(x))
rep('K7c x -> a0 x/(a0+|x|) has derivative a0^2/(a0+|x|)^2 on both branches',
    sp.simplify(sp.diff(gq.subs(x, qp), qp) - a0**2/(a0 + qp)**2) == 0 and
    sp.simplify(sp.diff((a0*(-qp)/(a0 + qp)), qp)*(-1) - a0**2/(a0 + qp)**2) == 0)

# ---- (3) the Euler-Lagrange expressions of r^2 (L2 - rho phi), branch Phi' > 0, and EPsi / EPhi
Phi = sp.Function('Phi')(r); Psi = sp.Function('Psi')(r); rho = sp.Function('rho')(r)
P1, S1 = Phi.diff(r), Psi.diff(r)
Ld = r**2*(L2(Phi, Psi, P1, S1, P1, legH) - rho*Phi)
def EL(L, f):   # d/dr (dL/df') - dL/df   (the brief's sign)
    return sp.diff(L, f.diff(r)).diff(r) - sp.diff(L, f)
EPsi = (r**2*(S1 - P1)/K).diff(r) - 3*Lam*r**2/(2*K)
EPhi = (r**2*(-S1 + a0*P1/(a0 + P1))/K).diff(r) - r**2*(-Lam/(2*K) + mu**2*Phi/K - rho)
rep('K8 EPsi = d/dr(dL/dpsi\') - dL/dpsi of r^2 (L2 - rho phi)', sp.simplify(EL(Ld, Psi) - EPsi) == 0)
rep('K8 EPhi = d/dr(dL/dphi\') - dL/dphi of r^2 (L2 - rho phi), Phi\' > 0', sp.simplify(EL(Ld, Phi) - EPhi) == 0)
# negative branch
LdN = r**2*(L2(Phi, Psi, P1, S1, -P1, legH) - rho*Phi)
EPhiN = (r**2*(-S1 + a0*P1/(a0 - P1))/K).diff(r) - r**2*(-Lam/(2*K) + mu**2*Phi/K - rho)
rep('K8 EPhi, Phi\' < 0 branch (|Phi\'| = -Phi\')', sp.simplify(EL(LdN, Phi) - EPhiN) == 0)

# first-order expansion of the EXACT lstar equations (with dust -rho N r^2) gives EPhi, EPsi (signs: d/dB = -d/dPsi)
eps = sp.Symbol('epsilon', positive=True)
Nf = sp.Function('N')(r); Bf = sp.Function('B')(r)
N1, B1 = Nf.diff(r), Bf.diff(r)
ul = N1/(a0*Nf*Bf)
Lex = (r**2*(4*N1*B1 + 2*Nf*B1**2/Bf)/(4*K) - Lam*Nf*Bf**3*r**2/(2*K)
       + Nf*Bf**3*r**2*(mu**2*(1/Nf - 1)**2/(2*K) + a0**2/K*legH(ul)) - rho*Nf*r**2)
EN = EL(Lex, Nf); EB = EL(Lex, Bf)
a, lm, rh0 = sp.symbols('a lam_', positive=True), sp.Symbol('lm', positive=True), sp.Function('rho0')(r)
a = sp.Symbol('a', positive=True)
sub = {Nf: 1 + eps*Phi, Bf: 1 - eps*Psi, rho: eps*rh0}
def lead(E):
    e = E.subs(sub).doit().subs({a0: eps*a, Lam: eps*lm})
    return sp.simplify(sp.series(e, eps, 0, 2).removeO().coeff(eps, 1))
EPsi1 = (r**2*(S1 - P1)/K).diff(r) - 3*lm*r**2/(2*K)
EPhi1 = (r**2*(-S1 + a*P1/(a + P1))/K).diff(r) - r**2*(-lm/(2*K) + mu**2*Phi/K - rh0)
rep('K9 first order of the exact N equation = EPhi (a0, Lam, rho of first order)', sp.simplify(lead(EN) - EPhi1) == 0)
rep('K9 first order of the exact B equation = -EPsi', sp.simplify(lead(EB) + EPsi1) == 0)

# ---- (a), (b), (c): on Psi' = Phi' + Lam r/2 + c/r^2
g = P1
PsiP = g + Lam*r/2 + c/r**2
EPsi_c = (r**2*(PsiP - g)/K).diff(r) - 3*Lam*r**2/(2*K)
rep('K10a EPsi = 0 on r^2 (Psi\' - Phi\') = Lam r^3/2 + c', sp.simplify(EPsi_c) == 0)
muB = lambda X: X/(1 + X)
EPhi_c = (r**2*(-PsiP + a0*g/(a0 + g))/K).diff(r) - r**2*(-Lam/(2*K) + mu**2*Phi/K - rho)
one = (r**2*muB(g/a0)*g).diff(r) + r**2*mu**2*Phi - (K*r**2*rho - Lam*r**2)
rep('K10b on the first integral, K EPhi = -(one-potential equation with slot rho - Lam/K), Phi\' > 0',
    sp.simplify(K*EPhi_c + one) == 0)
EPhi_cN = (r**2*(-PsiP + a0*g/(a0 - g))/K).diff(r) - r**2*(-Lam/(2*K) + mu**2*Phi/K - rho)
oneN = (r**2*muB(-g/a0)*g).diff(r) + r**2*mu**2*Phi - (K*r**2*rho - Lam*r**2)
rep('K10b same, Phi\' < 0', sp.simplify(K*EPhi_cN + oneN) == 0)
rep('K10c identity t^2(-Psi\' + a0 Phi\'/(a0+|Phi\'|)) = -(t^2 muB(|Phi\'|/a0) Phi\') - Lam t^3/2 - c (Phi\' > 0)',
    sp.simplify(r**2*(-PsiP + a0*g/(a0 + g)) - (-(r**2*muB(g/a0)*g) - Lam*r**3/2 - c)) == 0)
rep('K10e slip at c = 0 is Lam r/2', sp.simplify(PsiP.subs(c, 0) - g - Lam*r/2) == 0)

# ---- witnesses: a0 = K = mu = Lam = 1, Phi = r, Psi_c = r + r^2/4 - c/r, rho = 1/r + 1 + r
rr = sp.Symbol('rr', positive=True)
Phw = rr; Psw = rr + rr**2/4 - c/rr; rhw = 1/rr + 1 + rr
E1 = (rr**2*(Psw.diff(rr) - Phw.diff(rr))).diff(rr) - sp.Rational(3, 2)*rr**2
E2 = (rr**2*(-Psw.diff(rr) + Phw.diff(rr)/(1 + Phw.diff(rr)))).diff(rr) - rr**2*(-sp.Rational(1, 2) + Phw - rhw)
O1 = (rr**2*muB(Phw.diff(rr))*Phw.diff(rr)).diff(rr) + rr**2*Phw - (rr**2*rhw - rr**2)
rep('K11 witness: EPsi = 0, EPhi = 0 for every c, one-potential equation holds, first integral r^3/2 + c',
    sp.simplify(E1) == 0 and sp.simplify(E2) == 0 and sp.simplify(O1) == 0
    and sp.simplify(rr**2*(Psw.diff(rr) - Phw.diff(rr)) - rr**3/2 - c) == 0)

# ---- (5) exact slot derivatives of lstar (n > 0, b > 0), both signs of n1
npos, bpos, n1p = sp.symbols('npos bpos n1p', positive=True)
for sgn in (1, -1):
    N1v = sgn*n1p
    u = n1p/(a0*npos*bpos)
    Lst = (r**2*(4*N1v*b1 + 2*npos*b1**2/bpos)/(4*K) - Lam*npos*bpos**3*r**2/(2*K)
           + npos*bpos**3*r**2*(mu**2*(1/npos - 1)**2/(2*K) + a0**2/K*legH(u)))
    y = N1v/(npos*bpos)
    pst = bpos/K*(a0*y/(a0 + sp.Abs(y)))
    d1 = sp.simplify(sp.diff(Lst, b1) - r**2*(N1v + npos*b1/bpos)/K)
    d2 = sp.simplify(sp.diff(Lst, bpos) - (-r**2*npos*b1**2/(2*K*bpos**2) - 3*Lam*npos*bpos**2*r**2/(2*K)
            + npos*bpos**2*r**2*(3*mu**2*(1/npos - 1)**2/(2*K) + a0**2/K*(3*legH(u) - u**2/(1 + u)))))
    d3 = sp.simplify(sp.diff(Lst, n1p)*sgn - (r**2*b1/K + r**2*bpos*pst))
    d4 = sp.simplify(sp.diff(Lst, npos) - (r**2*b1**2/(2*K*bpos) - Lam*bpos**3*r**2/(2*K)
            + bpos**3*r**2*(mu**2*(1 - 1/npos**2)/(2*K) + a0**2/K*(legH(u) - u**2/(1 + u)))))
    rep(f'K12 exact slot derivatives of lstar (n1 sign {sgn}): b1, b, n1, n residuals',
        all(sp.simplify(z) == 0 for z in (d1, d2, d3, d4)), str((d1, d2, d3, d4)))

# ---- (4) sign of the first variation: dS/deps at 0 = -int (EPhi dPhi + EPsi dPsi), numerically
mp.mp.dps = 25
A0, KK, MU, LL = mp.mpf('0.7'), mp.mpf('1.3'), mp.mpf('0.4'), mp.mpf('0.9')
PhiF = lambda t: mp.sin(t) - t/3          # Phi' changes sign on [1, 3]
PsiF = lambda t: t**2/5 + mp.cos(t)
rhoF = lambda t: 1 + t/2
bump = lambda t: ((t - 1)*(3 - t))**4 if 1 < t < 3 else mp.mpf(0)
dPh = bump; dPs = lambda t: bump(t)*(t - 2)
dd = lambda f, t: mp.diff(f, t)
def lh_(u): return u - mp.log(1 + u)
def L2n(ph, ps, qv, sv):
    return -qv*sv/KK + sv**2/(2*KK) - LL*(1 + ph - 3*ps)/(2*KK) + MU**2*ph**2/(2*KK) + A0**2/KK*lh_(abs(qv)/A0)
def S(ep):
    f = lambda t: t**2*(L2n(PhiF(t) + ep*dPh(t), PsiF(t) + ep*dPs(t), dd(PhiF, t) + ep*dd(dPh, t), dd(PsiF, t) + ep*dd(dPs, t))
                        - rhoF(t)*(PhiF(t) + ep*dPh(t)))
    return mp.quad(f, [1, mp.mpf(4)/3, 2, mp.mpf(8)/3, 3])
lhsv = (S(mp.mpf('1e-6')) - S(mp.mpf('-1e-6')))/mp.mpf('2e-6')
def EPsiN(t): return mp.diff(lambda z: z**2*(dd(PsiF, z) - dd(PhiF, z))/KK, t) - 3*LL*t**2/(2*KK)
def EPhiN(t): return (mp.diff(lambda z: z**2*(-dd(PsiF, z) + A0*dd(PhiF, z)/(A0 + abs(dd(PhiF, z))))/KK, t)
                      - t**2*(-LL/(2*KK) + MU**2*PhiF(t)/KK - rhoF(t)))
zc = mp.findroot(lambda t: dd(PhiF, t), 1.2)  # Phi' = 0 inside [1, 3]
rhsv = -mp.quad(lambda t: EPhiN(t)*dPh(t) + EPsiN(t)*dPs(t), [1, zc, 3])
rep('K13 first variation: dS/deps(0) vs -int (EPhi dPhi + EPsi dPsi)', abs(lhsv - rhsv) < 1e-6,
    f'{mp.nstr(lhsv, 12)} vs {mp.nstr(rhsv, 12)} (Phi\' changes sign at r = {mp.nstr(zc, 8)})')

print('\n'.join(out))
