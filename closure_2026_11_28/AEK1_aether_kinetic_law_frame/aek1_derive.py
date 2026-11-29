#!/usr/bin/env python3
"""AEK1 derive: lemmas A1-A4 for C_u+ (Einstein-aether kinetic terms on the law frame u), Newtonian reduction, sympy.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Cold dark energy is a gravitating field component, never a particle.
Run:  nice -n 19 python3 aek1_derive.py            -> aek1_derive.out / .json
      nice -n 19 python3 aek1_derive.py --mutate   -> aek1_derive_MUTATE.out / .json  (MT3: GR coefficient 1/(4 pi G))
"""
import hashlib
import json
import sys
import time
from pathlib import Path

import sympy as sp
from sympy.calculus.euler import euler_equations

HERE = Path(__file__).resolve().parent
MUTATE = '--mutate' in sys.argv
T0 = time.time()
LOG = []
RES = {'lane': 'AEK1', 'script': 'aek1_derive.py', 'mutate': MUTATE,
       'criteria_sha256': hashlib.sha256((HERE / 'FROZEN_CRITERIA.md').read_bytes()).hexdigest()}


def out(s=''):
    LOG.append(s)
    print(s, flush=True)


def chk(name, expr, note=''):
    r = sp.simplify(expr)
    ok = (r == 0)
    RES[name] = dict(residual=str(r), ok=bool(ok), note=note)
    out(f"{name}: residual {r} -> {'PASS' if ok else 'FAIL'}  {note}")
    return ok


out('AEK1 derive. kappa = 1/2 FITTED; not theory closed.' + (' MUTATE (MT3) run.' if MUTATE else ''))
G, a0 = sp.symbols('G a0', positive=True)
c14, s2, C, kk = sp.symbols('c14 s2 C k', real=True)
GR = 1 / (4 * sp.pi * G) if MUTATE else 1 / (8 * sp.pi * G)     # MT3 flips the GR coefficient

# ------------------------------------------------------------- A1: u's equation in 1D (fields Phi, v, P; P auxiliary)
t, x = sp.symbols('t x', real=True)
Phi, v, P, rho = [sp.Function(n)(x, t) for n in ('Phi', 'v', 'P', 'rho')]
W = sp.Function('W')
acc = sp.diff(v, t) + sp.diff(Phi, x)
L = (-GR * sp.diff(Phi, x) ** 2 - rho * Phi + P * acc - W(P)
     + c14 / (16 * sp.pi * G) * acc ** 2 - s2 / (16 * sp.pi * G) * sp.diff(v, x) ** 2)
eqs = euler_equations(L, [Phi, v, P], [x, t])
ev = [e.lhs - e.rhs for e in eqs]
Ev = ev[1]
target = (-sp.diff(P + c14 * acc / (8 * sp.pi * G), t) + sp.diff(s2 * sp.diff(v, x) / (8 * sp.pi * G), x))
chk('A1_u_equation_form', sp.expand(Ev - target), 'v-equation = -d_t[P + c14 a/(8 pi G)] + d_x[s2 v_x/(8 pi G)]')
# KA1: c14 = s2 = 0 -> homogeneous in P (FLH1 L4)
Ev0 = Ev.subs({c14: 0, s2: 0})
chk('KA1_L4_homogeneous_c_i_zero', Ev0.subs(P, 0).doit(), 'with c_i = 0 and P = 0 the v-equation vanishes identically (L4)')
src = sp.simplify(Ev.subs({c14: 0}).subs(P, 0).doit())
RES['A1_source_with_c123'] = str(src)
out(f"A1 with c14 = 0, P = 0: v-equation residual = {src}  (nonzero: the c123 term sources P, L4 lifted)")
# P from its own equation: P = W'^{-1}(a); in the law W'(P) is inverted by J'(a)
aa = sp.symbols('a', positive=True)
J = a0 ** 2 / (4 * sp.pi * G) * (aa / a0 - sp.log(1 + aa / a0))
Jp, Jpp = sp.diff(J, aa), sp.diff(J, aa, 2)
chk('A1_law_mu', sp.simplify(4 * sp.pi * G * Jp - a0 * aa / (a0 + aa)), '4 pi G J\'(a) = a0 a/(a0 + a), so g = g_N + 4 pi G P is the simple-mu law')
C_tan = sp.simplify(8 * sp.pi * G * Jpp)
C_sec = sp.simplify(8 * sp.pi * G * Jp / aa)
chk('A2_c14_law_tangent', C_tan - 2 * a0 ** 2 / (a0 + aa) ** 2, 'longitudinal c14_law = 2 a0^2/(a0+a)^2')
chk('A2_c14_law_secant', C_sec - 2 * a0 / (a0 + aa), 'transverse c14_law = 2 a0/(a0+a)')
RES['C_law_at_a0'] = str(sp.limit(C_tan, aa, 0))

# 3D: curl-free tilt, c1, c2, c3 gradient terms all reduce to (lap psi)^2 up to a divergence
X = sp.symbols('x1:4', real=True)
psi = sp.Function('psi')(*X)
H = [[sp.diff(psi, X[i], X[j]) for j in range(3)] for i in range(3)]
lap = sum(H[i][i] for i in range(3))
sq = sum(H[i][j] ** 2 for i in range(3) for j in range(3))
divv = sum(sp.diff(sum(sp.diff(psi, X[j]) * H[i][j] for j in range(3)) - sp.diff(psi, X[i]) * lap, X[i]) for i in range(3))
chk('A1_curlfree_c1c3_reduce', sp.expand(sq - lap ** 2 - divv), '(d_i v_j)^2 = (div v)^2 + divergence for v = grad psi: c1, c2, c3 -> c123')

# ------------------------------------------------------------- A2: spin-0 kinetic coefficient with the GR constraint
ps, ph, psd = sp.symbols('psi phi psidot', real=True)
Lk = C / (16 * sp.pi * G) * kk ** 2 * (psd + ph) ** 2 - s2 / (16 * sp.pi * G) * kk ** 4 * ps ** 2 - GR * kk ** 2 * ph ** 2
phs = sp.solve(sp.diff(Lk, ph), ph)[0]
Lr = sp.expand(Lk.subs(ph, phs))
K0 = sp.simplify(Lr.coeff(psd, 2) * 16 * sp.pi * G / kk ** 2)
ok_K0 = chk('A2_K0', sp.simplify(K0 - 2 * C / (2 - C)), 'kinetic coefficient K_0 = 2C/(2 - C)')
w2 = sp.simplify((s2 * kk ** 2) / K0)
chk('A2_cS2', sp.simplify(w2 / kk ** 2 - s2 * (1 - C / 2) / C), 'c_S^2 = s2 (1 - C/2)/C')
# the law's c14 at a = 0 sits exactly at the GR degeneracy C = 2 (K_0 pole)
deg = sp.solve(sp.denom(sp.together(K0)), C)
RES['A2_degenerate_C'] = [str(d) for d in deg]
chk('A2_law_at_degeneracy', sp.limit(C_tan, aa, 0) - deg[0], 'c14_law(a = 0) = 2 = the C of the K_0 pole (strong coupling at FRW)')
# growth rate for c14 > 0 at FRW (C = 2 + c14)
gr_pos = sp.simplify(-w2.subs(C, 2 + c14) / kk ** 2)
chk('A2_FRW_growth_c14pos', gr_pos - s2 * c14 / (2 * (2 + c14)), 'C = 2 + c14: omega^2 = -s2 c14 k^2 /(2(2 + c14)) (growth rate grows with k)')
gr_neg = sp.simplify(-w2.subs(C, -c14) / kk ** 2)
RES['A2_neg_branch_minus_w2_over_k2'] = str(gr_neg)
out(f"A2 C = -|c14| (c14 < 0, high a or high k with gamma_L): -omega^2/k^2 = {gr_neg} with c14 -> |c14|")
# gamma_L in the q >= 1 regime: J_eff'' = 1/(1/J'' + gamma F'' k^2); record normalisation gamma_L F'' = 2 pi G Lstar^2
Ls = sp.symbols('Lstar', positive=True)
Jeff = 1 / (1 / Jpp + 2 * sp.pi * G * Ls ** 2 * kk ** 2)
Ck = sp.simplify(8 * sp.pi * G * Jeff)
chk('A2_gammaL_Ck', sp.simplify(Ck - C_tan / (1 + (Ls * kk) ** 2 * (a0 / (a0 + aa)) ** 2 / 2)), 'C_law(k) = C_law / (1 + (Lstar k)^2 (a0/(a0+a))^2 / 2)')
# AKD1 transfer: key term M(Y) q^2/(2K), M'(0) = -p mu0^2/g_c^2  ->  C(0) = 2(1 - R)
R = sp.symbols('R', positive=True)
K0R = sp.simplify(K0.subs(C, 2 * (1 - R)))
chk('A2_key_K0', K0R - 2 * (1 - R) / R, 'with the frame-acceleration key: K_0 = 2(1 - R)/R, negative for R > 1')

# ------------------------------------------------------------- A3: energy of the reduced spherical system (planar identity)
p_, y_, sig = sp.symbols('p y sigma', positive=True)
q = sp.symbols('q')
F = q ** 2 / (1 - q)
GF = sp.integrate(F, (q, 0, p_))
chk('A3_GF', sp.simplify(sp.diff(GF, p_) - F.subs(q, p_)), 'G_F(p) = int_0^p F, G_F\' = F')
Ufun = GF - y_ * p_
chk('A3_convex', sp.simplify(sp.diff(Ufun, p_, 2) - sp.diff(F.subs(q, p_), p_)), 'U\'\' = F\'(p) > 0 on 0 < p < 1: the static law is the energy minimum')
pf, vf = sp.Function('p')(x, t), sp.Function('v')(x, t)
yf = sp.Function('y')(x)
th = sp.diff(vf, x)
e = sig ** 2 / 4 * th ** 2 + GF.subs(p_, pf) - yf * pf
pt = sig ** 2 / 2 * sp.diff(th, x)
vt = F.subs(q, pf) - yf
dedt = sp.diff(e, t).subs({sp.Derivative(pf, t): pt, sp.Derivative(vf, x, t): sp.diff(vt, x)})
flux = -sig ** 2 / 2 * th * (F.subs(q, pf) - yf)
chk('A3_energy_conservation', sp.simplify(dedt + sp.diff(flux, x)), 'd_t e + d_x[-(sigma^2/2) theta (F - y)] = 0')

# ------------------------------------------------------------- A4: FRW mode with the a^3 measure
A = sp.Function('A')(t)
vm, Pm = sp.Function('vm')(t), sp.Function('Pm')(t)
gm = sp.Function('gm')(t)
Hh = sp.diff(A, t) / A
Lf = A ** 3 * (Pm * (sp.diff(vm, t) + Hh * vm + gm) - W(Pm) - s2 / (16 * sp.pi * G) * kk ** 2 * vm ** 2 / A ** 2)
ef = euler_equations(Lf, [vm, Pm], t)
evf = sp.simplify((ef[0].lhs - ef[0].rhs) / A ** 3)
targ = -(sp.diff(Pm, t) + 2 * Hh * Pm + s2 / (8 * sp.pi * G) * kk ** 2 * vm / A ** 2)
chk('A4_FRW_P_equation', sp.simplify(evf - targ), 'dP/dt + 2 H P = -(s2/8 pi G)(k/a)^2 v  (Hubble term m = 2)')

RES['runtime_s'] = time.time() - T0
RES['all_pass'] = all(v['ok'] for k_, v in RES.items() if isinstance(v, dict) and 'ok' in v)
out(f"ALL PASS: {RES['all_pass']}  ({RES['runtime_s']:.1f} s)")
stem = 'aek1_derive_MUTATE' if MUTATE else 'aek1_derive'
(HERE / f'{stem}.out').write_text('\n'.join(LOG) + '\n')
(HERE / f'{stem}.json').write_text(json.dumps(RES, indent=1))
