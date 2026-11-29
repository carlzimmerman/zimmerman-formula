#!/usr/bin/env python3
"""FLH1 lemmas L1-L5 and the MUTATE twin MT3 (sympy). Newtonian reduced Lagrangians, c = 1, K = 4 pi G.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Cold dark energy is a gravitating field component, never a particle.
Run:  nice -n 19 python3 flh1_derive.py          -> flh1_derive.out / .json
      nice -n 19 python3 flh1_derive.py --mutate -> flh1_derive_MUTATE.out / .json   (MT3 only changes L3's input)
"""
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
RES = {'lane': 'FLH1', 'script': 'flh1_derive.py', 'mutate': MUTATE}


def out(s=''):
    LOG.append(s)
    print(s)


def zero(e):
    return sp.simplify(sp.expand(e)) == 0


# ---------------------------------------------------------------- L1: K(Q) dust, Jeans wavenumber
Q, mu, K = sp.symbols('Q mu K', positive=True)
L = mu ** 2 * (Q - 1) ** 2 / (2 * K)
LQ, LQQ = sp.diff(L, Q), sp.diff(L, Q, 2)
N = LQ
rho = sp.simplify(Q * LQ - L)
cs2 = sp.simplify(LQ / (Q * LQQ))
kJ2 = sp.simplify(K * rho / cs2)
l1 = dict(N=str(N), rho=str(sp.factor(rho)), cs2=str(cs2), kJ2=str(sp.factor(kJ2)),
          kJ2_at_Q1=str(sp.limit(kJ2, Q, 1)), cs2_vs_KN_over_mu2=str(sp.simplify(cs2 - K * N / (mu ** 2 * Q))))
l1['ok'] = bool(sp.simplify(sp.limit(kJ2, Q, 1) - mu ** 2) == 0 and sp.simplify(cs2 - K * N / (mu ** 2 * Q)) == 0)
RES['L1'] = l1
out(f"L1 K(Q) dust: N = {l1['N']}; rho = {l1['rho']}; c_s^2 = {l1['cs2']} (= K N /(mu^2 Q)); "
    f"k_J^2 = K rho / c_s^2 = {l1['kJ2']} -> {l1['kJ2_at_Q1']} at Q = 1: {'PASS' if l1['ok'] else 'FAIL'}")
out('   so the Jeans length is 1/mu, independent of density (one length).')

# ---------------------------------------------------------------- 1D fields
t, x = sp.symbols('t x', real=True)
G, gam = sp.symbols('G gamma', positive=True)
th = sp.Function('theta')(t, x)
P = sp.Function('P')(t, x)
Phi = sp.Function('Phi')(t, x)
rh = sp.Function('rho')(t, x)
rb = sp.Function('rho_b')(t, x)
v = sp.Function('v')(t, x)
Wf = sp.Function('W')

S = th.diff(t) + th.diff(x) ** 2 / 2 + Phi
L_grav = -Phi.diff(x) ** 2 / (8 * sp.pi * G) - rb * Phi
L_dust = -rh * S


def EL(Lag, f):
    return euler_equations(Lag, [f], [t, x])[0].lhs


# ---------------------------------------------------------------- L2: v3s (clock's own velocity in A)
A_clock = th.diff(t, x) + th.diff(x) * th.diff(x, 2) + Phi.diff(x)
L_v3s = L_dust + P * A_clock - Wf(P) + L_grav
L_v3s_ibp = -(rh + P.diff(x)) * S - Wf(P) + L_grav          # P d_x S -> -P_x S (total derivative dropped)
Ntot = rh + P.diff(x)
el_th = EL(L_v3s, th)
el_th_ibp = EL(L_v3s_ibp, th)
cont = Ntot.diff(t) + (Ntot * th.diff(x)).diff(x)
el_phi = EL(L_v3s, Phi)
poisson_src = sp.expand(el_phi * 4 * sp.pi * G)       # Phi_xx - 4 pi G (rho_b + N_tot) expected
l2 = dict(theta_EL_equals_ibp=zero(el_th - el_th_ibp),
          theta_EL_is_continuity_of_rho_plus_Px=zero(el_th - cont) or zero(el_th + cont),
          Phi_EL=str(sp.simplify(el_phi)))
l2['Phi_source_has_Ntot'] = zero(el_phi - (Phi.diff(x, 2) / (4 * sp.pi * G) - rb - rh - P.diff(x))) or \
    zero(el_phi + (Phi.diff(x, 2) / (4 * sp.pi * G) - rb - rh - P.diff(x)))
l2['ok'] = bool(l2['theta_EL_equals_ibp'] and l2['theta_EL_is_continuity_of_rho_plus_Px'] and l2['Phi_source_has_Ntot'])
RES['L2'] = {k: (bool(v_) if isinstance(v_, bool) else v_) for k, v_ in l2.items()}
out(f"L2 v3s (A = d_x(theta_t + theta_x^2/2 + Phi)): theta equation = continuity of N_tot = rho + P_x: "
    f"{l2['theta_EL_is_continuity_of_rho_plus_Px']}; Poisson source rho_b + rho + P_x: {l2['Phi_source_has_Ntot']}: "
    f"{'PASS' if l2['ok'] else 'FAIL'}  (H1: the phantom is part of the clock's conserved charge)")

# ---------------------------------------------------------------- L3: C_u (independent frame velocity v in A)
vel = th.diff(x) if MUTATE else v          # MT3: give u the clock's gradient velocity
A_u = vel.diff(t) + vel * vel.diff(x) + Phi.diff(x)
L_u = L_dust + P * A_u - Wf(P) + L_grav
el_th_u = EL(L_u, th)
dust_cont = rh.diff(t) + (rh * th.diff(x)).diff(x)
el_phi_u = EL(L_u, Phi)
l3 = dict(theta_EL_is_dust_only=zero(el_th_u - dust_cont) or zero(el_th_u + dust_cont))
l3['Phi_source_has_phantom'] = zero(el_phi_u - (Phi.diff(x, 2) / (4 * sp.pi * G) - rb - rh - P.diff(x))) or \
    zero(el_phi_u + (Phi.diff(x, 2) / (4 * sp.pi * G) - rb - rh - P.diff(x)))
l3['ok'] = bool(l3['theta_EL_is_dust_only'] and l3['Phi_source_has_phantom'])
RES['L3'] = {k: bool(v_) for k, v_ in l3.items()}
out(f"L3 C_u{' [MT3: v = theta_x]' if MUTATE else ''}: theta equation = continuity of rho alone: {l3['theta_EL_is_dust_only']}; "
    f"Poisson source still rho_b + rho + P_x: {l3['Phi_source_has_phantom']}: {'PASS' if l3['ok'] else 'FAIL'}  "
    f"(H1 dropped: the phantom gravitates without being the clock's charge)")

# ---------------------------------------------------------------- L4: the frame equation is homogeneous in P (1D, with gamma_L)
l4 = {}
for lab, Ffun, Fp in (('none', lambda q: 0, lambda q: 0), ('q^6/6', lambda q: q ** 6 / 6, lambda q: q ** 5),
                      ('q^2/2', lambda q: q ** 2 / 2, lambda q: q)):
    Pi_u = P.diff(x) - P * (v.diff(t) + v * v.diff(x) + Phi.diff(x))
    Lg = L_dust + P * (v.diff(t) + v * v.diff(x) + Phi.diff(x)) - Wf(P) - gam * Ffun(Pi_u) + L_grav
    el_v = EL(Lg, v)
    Pt = P * (1 + gam * Fp(Pi_u))
    transport = Pt.diff(t) + v * Pt.diff(x)
    is_transport = zero(el_v + transport) or zero(el_v - transport)
    vanishes = zero(el_v.subs(P, 0).doit())
    l4[lab] = dict(EL_v_is_transport_of_Ptilde=bool(is_transport), EL_v_vanishes_at_P0=bool(vanishes))
    out(f"L4 1D, F = {lab}: EL_v = -(d_t + v d_x)[P (1 + gamma F'(Pi))]: {is_transport}; EL_v = 0 at P = 0: {vanishes}")
# 3D, no gamma
X3 = sp.symbols('x1 x2 x3', real=True)
co = (t,) + X3
P3 = [sp.Function(f'P{i}')(*co) for i in range(3)]
v3 = [sp.Function(f'v{i}')(*co) for i in range(3)]
Ph3 = sp.Function('Phi')(*co)
L3d = sum(P3[i] * (v3[i].diff(t) + sum(v3[j] * v3[i].diff(X3[j]) for j in range(3)) + Ph3.diff(X3[i])) for i in range(3))
els = euler_equations(L3d, v3, list(co))
ok3 = True
for i, e in enumerate(els):
    expect = -(P3[i].diff(t) + sum((v3[j] * P3[i]).diff(X3[j]) for j in range(3))) + sum(P3[j] * v3[j].diff(X3[i]) for j in range(3))
    good = zero(e.lhs - expect) or zero(e.lhs + expect)
    van = zero(e.lhs.subs({P3[0]: 0, P3[1]: 0, P3[2]: 0}).doit())
    ok3 = ok3 and good and van
l4['3D'] = dict(EL_v_i=' -(d_t P_i + d_j(v_j P_i)) + P_j d_i v_j', homogeneous_linear=bool(ok3))
l4['ok'] = bool(ok3 and all(l4[k]['EL_v_is_transport_of_Ptilde'] and l4[k]['EL_v_vanishes_at_P0'] for k in ('none', 'q^6/6', 'q^2/2')))
RES['L4'] = l4
out(f"L4 3D: EL_v_i = -(d_t P_i + d_j(v_j P_i)) + P_j d_i v_j, homogeneous linear in P: {ok3}: {'PASS' if l4['ok'] else 'FAIL'}")
out('   so P = 0 at one time (FRW: u geodesic, a = 0, P = 0) stays P = 0; then E2 gives a[u] = 0: u stays geodesic, no law.')

# ---------------------------------------------------------------- L5: standing clock in a static weak field
c0, ph, eps = sp.symbols('c0 phi epsilon', real=True)
lapse = sp.sqrt(1 + 2 * eps * ph)
Qs = (1 + eps * c0) / lapse
ser = sp.series(Qs - 1, eps, 0, 2).removeO()
l5 = dict(Q_minus_1_first_order=str(sp.simplify(ser)), ok=bool(zero(ser - eps * (c0 - ph))))
RES['L5'] = l5
out(f"L5 standing clock tau = (1 + c) t, lapse sqrt(1 + 2 Phi): Q - 1 = {l5['Q_minus_1_first_order']} to first order, "
    f"so N = mu^2 (c - Phi) / K (hydrostatic Gamma = 2 dust): {'PASS' if l5['ok'] else 'FAIL'}")

allok = all(RES[k]['ok'] for k in ('L1', 'L2', 'L3', 'L4', 'L5'))
RES['all_ok'] = bool(allok)
if MUTATE:
    RES['MT3_bites'] = bool(not RES['L3']['ok'])
    out(f"MT3 (u given the clock's gradient velocity): L3 {'FAILS -> twin BITES' if not RES['L3']['ok'] else 'still passes -> twin does NOT bite'}")
RES['seconds'] = round(time.time() - T0, 2)
out(f"all lemmas pass: {allok}; seconds {RES['seconds']}")
RES['log'] = LOG
stem = 'flh1_derive_MUTATE' if MUTATE else 'flh1_derive'
(HERE / f'{stem}.out').write_text('\n'.join(LOG) + '\n')
(HERE / f'{stem}.json').write_text(json.dumps(RES, indent=1))
