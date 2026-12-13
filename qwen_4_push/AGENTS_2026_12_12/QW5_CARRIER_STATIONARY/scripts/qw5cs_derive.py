#!/usr/bin/env python3
"""QW5_CARRIER_STATIONARY S0 - the record's F[C,Q] first variation, every slot, boundary terms kept.

astra_63_push/THEORY.md ("How to generate a candidate without fitting the split"):
    F[C,Q] = int [ (dC/dx)^2/(2 eta^2 x^2) + x^2 W((Q-C)/x^2) ] dx,  W(p) = -|p| - log(1-|p|),
    W' = p/(1-|p|),  W'' = 1/(1-|p|)^2,  |p| < 1,
minimised over C at FIXED Q(x) with matching boundary values on a finite annulus.

Every identity below is a sympy literal zero (sympy 1.13.1), asserted; a failure is STATEMENT FALSE for this
reduction and is printed as such.  The slots are derived with a GENERIC W (so no |p| branch enters the chain
rule); the record's W', W'' are then matched on each branch, and every |p| is written s*p with s = sign(p)
(+1 on p > 0, -1 on p < 0) so no uninterpreted Abs survives a simplification.

Run: python3 -B scripts/qw5cs_derive.py   -> writes QW5CS_DERIVE.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sympy as sp
from pathlib import Path

LANE = Path(__file__).resolve().parent.parent
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


u, eta, eps = sp.symbols('u eta epsilon', real=True)
B, c3, c5, c6, c7 = sp.symbols('B c3 c5 c6 c7', real=True)
Cs, Qs, ks = sp.Function('C'), sp.Function('Q'), sp.Function('k')
Wf = sp.Function('W')
pp = sp.Symbol('pp', real=True)
dW = sp.diff(Wf(pp), pp)                        # the generic W' (a function of p)
d2W = sp.diff(Wf(pp), pp, 2)

Wp_s = lambda x, s: x / (1 - s * x)             # the record's W' with |p| written s*p
Wpp_s = lambda x, s: 1 / (1 - s * x) ** 2
Wplus = lambda x: -x - sp.log(1 - x)            # W on the p > 0 branch
Wminus = lambda x: x - sp.log(1 + x)            # W on the p < 0 branch

P('=' * 100)
P('QW5_CARRIER_STATIONARY  S0  the record F[C,Q] first variation, every slot, boundary terms kept')
P('=' * 100)
P('')
P('L(u, C, C_u; Q, eta) = C_u^2/(2 eta^2 u^2) + u^2 W(p),   p = (Q-C)/u^2,   W = -|p| - log(1-|p|)')
P('every |p| below is written s*p with s = sign(p) in {+1,-1}, so |p| = s*p exactly on each branch')
P('')

ok = True


def check(name, expr, note=''):
    global ok
    z = sp.simplify(sp.expand(expr))
    good = (z == 0)
    ok = ok and good
    P('%-62s literal zero: %-5s %s' % (name, good, note))
    if not good:
        P('    FAILING EXPRESSION: %s' % z)
    return good


# ---------------------------------------------------------------- W, W′, W″ on both branches
P('--- W, W′ and W″ on both branches of |p|  (the record prints W = -|p| - log(1-|p|))')
for s, (nm, Wb) in ((+1, ('p > 0', Wplus)), (-1, ('p < 0', Wminus))):
    check('W = %s on %s, i.e. W = -|p| - log(1-|p|) with |p| = s p' % (Wb(pp), nm),
          Wb(pp) - (-s * pp - sp.log(1 - s * pp)))
    check('W′(p) = dW/dp = p/(1-|p|) on %s' % nm, sp.diff(Wb(pp), pp) - Wp_s(pp, s))
    check('W″(p) = d2W/dp^2 = 1/(1-|p|)^2 on %s' % nm, sp.diff(Wb(pp), pp, 2) - Wpp_s(pp, s))
P('      |p| < 1  =>  1 - |p| > 0  =>  W″ = 1/(1-|p|)^2 > 0  (the second variation is positive definite).')
P('')

# ---------------------------------------------------------------- the record's slots
C = Cs(u)
Q = Qs(u)
Cp = sp.diff(C, u)
pQ = (Q - C) / u ** 2
L = Cp ** 2 / (2 * eta ** 2 * u ** 2) + u ** 2 * Wf(pQ)

P('--- (V1)-(V5) every slot of L, each a literal zero against the frozen expression')
check('(V1) dL/dC_u   = C_u/(eta^2 u^2)', sp.diff(L, Cp) - Cp / (eta ** 2 * u ** 2))
check('(V2) dL/dC     = -W′(p)', sp.diff(L, C) + dW.subs(pp, pQ))
check('(V3) dL/dQ     = +W′(p)', sp.diff(L, Q) - dW.subs(pp, pQ))
c_, cp_, q_ = sp.symbols('c cp q', real=True)     # C, C_x, Q held fixed for the explicit-x slot
Lx = cp_ ** 2 / (2 * eta ** 2 * u ** 2) + u ** 2 * Wf((q_ - c_) / u ** 2)
check('(V4) dL/du|_expl = -C_u^2/(eta^2 u^3) + 2uW(p) - 2(Q-C)W′(p)/u',
      sp.diff(Lx, u) - (-cp_ ** 2 / (eta ** 2 * u ** 3) + 2 * u * Wf((q_ - c_) / u ** 2)
                        + u ** 2 * dW.subs(pp, (q_ - c_) / u ** 2) * (-2 * (q_ - c_) / u ** 3)))
check('(V5) dL/deta   = -C_u^2/(eta^3 u^2)', sp.diff(L, eta) + Cp ** 2 / (eta ** 3 * u ** 2))
P('')

# ---------------------------------------------------------------- (V6) the first variation
P('--- (V6) the first variation at fixed Q and fixed eta: the bulk slot and the KEPT boundary slot')
k = ks(u)
dLdC, dLdCp = sp.diff(L, C), sp.diff(L, Cp)
check('(V6a) L_C k + L_Cu k′ = [L_Cu k]′ + (L_C - (L_Cu)′) k',
      dLdC * k + dLdCp * sp.diff(k, u) - (sp.diff(dLdCp * k, u) + (dLdC - sp.diff(dLdCp, u)) * k))
P('      =>  deltaF[k] = int_a^b [ -(C_u/(eta^2 u^2))_u - W′(p) ] k du + [ C_u k/(eta^2 u^2) ]_a^b')
P('      boundary slots:  B_a = -C_u(a) k(a)/(eta^2 a^2),   B_b = +C_u(b) k(b)/(eta^2 b^2)')
P('')

# ---------------------------------------------------------------- (V7) the bulk EL equation
P('--- (V7) the bulk Euler-Lagrange equation, both directions, as literal zeros')
c1, c2 = sp.symbols('c1 c2', real=True)          # C_u, C_uu at a point
pw = sp.Symbol('pw', real=True)                  # a free symbol standing for W′(p)
flux_u = c2 / (eta ** 2 * u ** 2) - 2 * c1 / (eta ** 2 * u ** 3)
check('(V7a) (C_u/(eta^2 u^2))_u + W′ = (C_uu - 2C_u/u + eta^2 u^2 W′)/(eta^2 u^2)',
      flux_u + pw - (c2 - 2 * c1 / u + eta ** 2 * u ** 2 * pw) / (eta ** 2 * u ** 2))
for s, nm in ((+1, 'p > 0'), (-1, 'p < 0')):
    check('(V7b) eta^2 u^2 W′(p) = eta^2 (Q-C)/(1-|p|) on %s' % nm,
          eta ** 2 * u ** 2 * Wp_s(pQ, s) - eta ** 2 * (Q - C) / (1 - s * pQ))
P('      so  (C_u/(eta^2 u^2))_u = -W′(p)  <=>  C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|)   [(N4)/(N5)]')
P('')

# ---------------------------------------------------------------- (V8) the second variation
P('--- (V8) the second variation at fixed Q and fixed endpoints, against the record printed form')
kk = ks(u)
Ceps = C + eps * kk
Leps = sp.diff(Ceps, u) ** 2 / (2 * eta ** 2 * u ** 2) + u ** 2 * Wf((Q - Ceps) / u ** 2)
d2 = sp.simplify(sp.diff(Leps, eps, 2).subs(eps, 0))
check('(V8) d2F[k]/deps^2 = k_u^2/(eta^2 u^2) + W″(p) k^2/u^2',
      d2 - (sp.diff(kk, u) ** 2 / (eta ** 2 * u ** 2) + d2W.subs(pp, pQ) * kk ** 2 / u ** 2))
P('      the record prints int[(dk/dx)^2/eta^2 + W″ k^2] dx/x^2: the same integrand, and W″ > 0 (above),')
P('      so the quadratic form is strictly positive for every nonzero k: at most one stationary split.')
P('')

# ---------------------------------------------------------------- carrier-first inversion
P('--- the carrier-first inversion: u^2 p/(1-|p|) = B, on both branches (|p| = s p, |B| = s B)')
for s in (+1, -1):
    px = B / (u ** 2 + s * B)
    check('inversion, s = %+d: u^2 p/(1-|p|) = B' % s, u ** 2 * px / (1 - s * px) - B)
    check('inversion, s = %+d: 1 - |p| = u^2/(u^2 + |B|)' % s, 1 - s * px - u ** 2 / (u ** 2 + s * B))
P('      p = B/(u^2 + |B|) and |p| = |B|/(u^2+|B|) < 1 for every finite B and every u != 0;')
P('      the branch parameter s is sign(B) = sign(p), and it is the record’s own |p| branch.')
P('')

# ---------------------------------------------------------------- the member inner residual
P('--- the member inner piece: the (N4) residual vanishes identically under the inversion')
c1s, c2s = sp.symbols('c1s c2s', real=True)
Bm = (2 * c1s / u - c2s) / eta ** 2
for s in (+1, -1):
    pm = Bm / (u ** 2 + s * Bm)
    check('residual C_uu - 2C_u/u + eta^2 u^2 p/(1-|p|) = 0, s = %+d' % s,
          c2s - 2 * c1s / u + eta ** 2 * u ** 2 * pm / (1 - s * pm))
P('      B = (2C_u/u - C_uu)/eta^2  =>  eta^2 u^2 p/(1-|p|) = eta^2 B = 2C_u/u - C_uu, identically.')
P('')

# ---------------------------------------------------------------- the origin
P('--- the origin: the member inner carrier C = c3 u^3 + c5 u^5 + c6 u^6 + c7 u^7')
Cm = c3 * u ** 3 + c5 * u ** 5 + c6 * u ** 6 + c7 * u ** 7
fluxm = sp.diff(Cm, u) / u ** 2
fluxm_s = 3 * c3 + 5 * c5 * u ** 2 + 6 * c6 * u ** 3 + 7 * c7 * u ** 4
check('C_u/u^2 = 3 c3 + 5 c5 u^2 + 6 c6 u^3 + 7 c7 u^4 (removable singularity)', fluxm - fluxm_s)
check('lim_{u->0} C_u/u^2 = 3 c3  (finite; zero iff c3 = 0)', fluxm_s.subs(u, 0) - 3 * c3)
P('      => the origin slot -C_u(0+) k(0)/(eta^2 0+^2) = -(3 c3/eta^2) k(0): FINITE, and zero for every')
P('         admissible k with k(0) = 0.  The natural condition there would be 3 c3 = 0, i.e. rho(0) = 0.')
P('')

# ---------------------------------------------------------------- the join
P('--- the join at u_m: flux continuity kills the join slot; a Q_u jump contributes no delta')
um = sp.symbols('u_m', positive=True)
Cinp, Coutp = sp.symbols('C_inp C_outp', real=True)      # C_u from each side at u_m
check('join slot [F] k(u_m) = (C_u^- - C_u^+)/(eta^2 u_m^2) k(u_m)',
      Cinp / (eta ** 2 * um ** 2) - Coutp / (eta ** 2 * um ** 2) - (Cinp - Coutp) / (eta ** 2 * um ** 2))
q0, q1, c0, c1j, d = sp.symbols('q0 q1 c0 c1 d', real=True)
pjoin = (q0 + q1 * d - (c0 + c1j * d)) / (um + d) ** 2
check('W′(p) at u_m is independent of the charge SLOPE q1 = Q_u(u_m)', sp.diff(Wp_s(pjoin, 1), q1).subs(d, 0))
P('      the delta coefficient is [C_u]/(eta^2 u_m^2) alone: W′(p) depends on p = (Q-C)/u^2, i.e. on the')
P('      VALUE of Q at u_m and never on Q_u, so a jump in Q_u changes the residual FUNCTION (a bounded')
P('      jump), not the delta.  C_u continuous => no delta at u_m at all.')
P('')

P('=' * 100)
P('S0 RESULT: every identity above is a literal zero: %s' % ('YES' if ok else 'NO  -> STATEMENT FALSE'))
P('=' * 100)
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

open(LANE / 'QW5CS_DERIVE.out', 'w').write('\n'.join(LOG) + '\n')
print('written QW5CS_DERIVE.out ; S0 %s' % ('PASS' if ok else 'STATEMENT FALSE'))
raise SystemExit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
