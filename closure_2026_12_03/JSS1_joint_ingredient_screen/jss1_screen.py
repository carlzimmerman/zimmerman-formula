"""JSS1: one-ingredient screen of form B's action for the joint (rules 5 and 6), at P9.

Criteria: FROZEN_CRITERIA.md (committed alone before any member). Analysis and small numerics only.
Run: nice -n 17 python3 jss1_screen.py  (one worker). Writes jss1_screen.out and jss1_screen.json beside it.

Reduced 1D Newtonian Lagrangians follow FLH1 (closure_2026_11_28/FLH1_field_law_cold_part_not_gathering/flh1_derive.py):
theta = the clock's phase, S = theta_t + theta_x^2/2 + Phi = Q - 1 at Newtonian order, A_clock = d_x S, rho = dust
multiplier, P = the law's covector (phantom = P_x up to sign), W(P) = the Legendre potential.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.calculus.euler import euler_equations

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MUTATE = '--mutate' in sys.argv
LOG, RES = [], {'lane': 'JSS1', 'script': 'jss1_screen.py', 'mutate': MUTATE}


def out(s=''):
    LOG.append(s)
    print(s)


def zero(e):
    return sp.simplify(sp.expand(e)) == 0


t, x = sp.symbols('t x', real=True)
G = sp.symbols('G', positive=True)
th = sp.Function('theta')(t, x)
sg = sp.Function('sigma')(t, x)
P = sp.Function('P')(t, x)
Phi = sp.Function('Phi')(t, x)
PhiN = sp.Function('Phi_N')(t, x)
rh = sp.Function('rho')(t, x)
rs = sp.Function('rho_s')(t, x)
rb = sp.Function('rho_b')(t, x)
lam = sp.Function('lambda')(t, x)
Wf = sp.Function('W')
Vf = sp.Function('V')


def EL(Lag, f):
    return euler_equations(Lag, [f], [t, x])[0].lhs


def S_of(ph):
    return ph.diff(t) + ph.diff(x) ** 2 / 2 + Phi


def A_of(ph):
    return S_of(ph).diff(x)


L_grav = -Phi.diff(x) ** 2 / (8 * sp.pi * G) - rb * Phi

# ============================================================ C0 (calibration): form B, H1 (FLH1 L2 re-derived)
L_B = -rh * S_of(th) + P * A_of(th) - Wf(P) + L_grav
Ntot = rh + P.diff(x)
el_B_th = EL(L_B, th)
cont_B = Ntot.diff(t) + (Ntot * th.diff(x)).diff(x)
c0 = dict(theta_eq_is_continuity_of_rho_plus_Px=bool(zero(el_B_th - cont_B) or zero(el_B_th + cont_B)))
c0['ok'] = c0['theta_eq_is_continuity_of_rho_plus_Px']
RES['C0_formB_H1'] = c0
out(f"C0 form B: clock equation = continuity of N_tot = rho + P_x (the phantom is the clock's charge, H1): "
    f"{c0['ok']}: {'PASS' if c0['ok'] else 'FAIL'}")

# L1 of FLH1: Jeans wavenumber of K(Q) dust is mu at Q = 1
Q, mu, K = sp.symbols('Q mu K', positive=True)
LK = mu ** 2 * (Q - 1) ** 2 / (2 * K)
rhoK = sp.simplify(Q * sp.diff(LK, Q) - LK)
cs2 = sp.simplify(sp.diff(LK, Q) / (Q * sp.diff(LK, Q, 2)))
kJ2 = sp.simplify(K * rhoK / cs2)
l1_ok = bool(sp.simplify(sp.limit(kJ2, Q, 1) - mu ** 2) == 0)
RES['L1_jeans'] = dict(kJ2=str(sp.factor(kJ2)), ok=l1_ok)
out(f"L1 (re-derived) K(Q) dust: k_J^2 = {sp.factor(kJ2)} -> mu^2 at Q = 1: {'PASS' if l1_ok else 'FAIL'}")

# ============================================================ I1a: mimetic constraint lambda (Q^2 - 1)
# (i) covariant identity in 1+1, general diagonal metric: a_m = - h_m^n d_n ln Q for u_m = -d_m tau / Q
Nl = sp.Function('N')(t, x)
Bs = sp.Function('B')(t, x)
tau = sp.Function('tau')(t, x)
co = [t, x]
g = sp.diag(-Nl ** 2, Bs ** 2)
gi = g.inv()
Gam = [[[sum(gi[k, l] * (sp.diff(g[l, m], co[n]) + sp.diff(g[l, n], co[m]) - sp.diff(g[m, n], co[l])) / 2
             for l in range(2)) for n in range(2)] for m in range(2)] for k in range(2)]
dtau = [sp.diff(tau, c) for c in co]
X = sum(gi[a, b] * dtau[a] * dtau[b] for a in range(2) for b in range(2))
Qc = sp.sqrt(-X)
u_lo = [-dtau[m] / Qc for m in range(2)]
u_up = [sum(gi[m, n] * u_lo[n] for n in range(2)) for m in range(2)]
acc = [sum(u_up[n] * (sp.diff(u_lo[m], co[n]) - sum(Gam[k][n][m] * u_lo[k] for k in range(2))) for n in range(2))
       for m in range(2)]
h = [[(1 if m == n else 0) + u_lo[m] * u_up[n] for n in range(2)] for m in range(2)]
lnQ = sp.log(Qc)
resid = [acc[m] + sum(h[m][n] * sp.diff(lnQ, co[n]) for n in range(2)) for m in range(2)]
if MUTATE:   # MT1: drop the projector -> identity must fail
    resid = [acc[m] + sp.diff(lnQ, co[m]) for m in range(2)]
# numeric check at random points with random smooth choices (symbolic simplify of sqrt forms is slow)
rng = np.random.default_rng(20261203)
subsN = 1 + 0.1 * t ** 2 + 0.05 * x * t + 0.03 * x ** 2
subsB = 1 + 0.07 * x ** 2 - 0.04 * t * x + 0.02 * t
subsT = 1.3 * t + 0.2 * x ** 2 * t + 0.1 * sp.sin(x) + 0.05 * t ** 2 * x
maxres = 0.0
for m in range(2):
    e = resid[m].subs({Nl: subsN, Bs: subsB, tau: subsT}).doit()
    f = sp.lambdify((t, x), e, 'numpy')
    for _ in range(20):
        tt, xx = rng.uniform(0.2, 1.0), rng.uniform(-0.5, 0.5)
        val = complex(f(tt, xx))
        maxres = max(maxres, abs(val))
i1a_identity = maxres < 1e-10
# (ii) reduced: Q - 1 = S; constraint S = 0 makes A_clock = d_x S vanish identically; lambda is pressureless dust
L_I1a = L_B + lam * S_of(th)
el_lam = EL(L_I1a, lam)               # = S
el_th_I1a = EL(L_I1a, th)
cont_I1a = (Ntot - lam).diff(t) + ((Ntot - lam) * th.diff(x)).diff(x)
i1a_red = dict(lambda_eq_is_S=bool(zero(el_lam - S_of(th)) or zero(el_lam + S_of(th))),
               A_on_constraint=str(sp.simplify(A_of(th) - S_of(th).diff(x))),
               theta_eq_continuity_with_lambda_as_dust=bool(zero(el_th_I1a - cont_I1a) or zero(el_th_I1a + cont_I1a)))
RES['I1a'] = dict(covariant_identity_max_residual=maxres, covariant_identity_ok=bool(i1a_identity), **i1a_red)
out(f"I1a covariant 1+1: a_m + h_m^n d_n ln Q = 0, max |residual| {maxres:.2e} at 40 random points: "
    f"{'PASS' if i1a_identity else 'FAIL'}  -> Q == 1 forces a_m == 0, so Y = 0, P = 0: no law")
out(f"I1a reduced: lambda equation is S = Q - 1 = 0: {i1a_red['lambda_eq_is_S']}; A = d_x S (vanishes on it); "
    f"clock equation = continuity with lambda as an extra pressureless density: "
    f"{i1a_red['theta_eq_continuity_with_lambda_as_dust']}")

# (iii) finite-stiffness reduced dust (K(Q) = mu^2 (Q - 1)^2, Legendre form -rho S - K rho^2 / (2 mu^2)):
# the rho equation is S = -K rho / mu^2, so on shell A = d_x S = -(K / mu^2) d_x rho. Exact covariant form:
# A_m = -h_m^n d_n ln(1 + K n_K / mu^2). Dust-free (n_K == 0) => A == 0 => no law; law on => grad n_K = mu^2 A / K.
L_Bmu = -rh * S_of(th) - K * rh ** 2 / (2 * mu ** 2) + P * A_of(th) - Wf(P) + L_grav
el_rho_mu = EL(L_Bmu, rh)
coef = (K / mu) if MUTATE else (K / mu ** 2)   # MT5: wrong power of mu -> the lock identity must fail
i1a_lock = bool(sp.simplify(sp.diff(el_rho_mu, x) + A_of(th) + coef * rh.diff(x)) == 0 or
                sp.simplify(sp.diff(el_rho_mu, x) - A_of(th) - coef * rh.diff(x)) == 0)
RES['I1a']['lock_A_equals_minus_K_over_mu2_grad_rho'] = i1a_lock
out(f"LOCK (finite stiffness, reduced): on shell A = -(K/mu^2) d_x rho: {'PASS' if i1a_lock else 'FAIL'}  "
    f"(dust-free => no law; law on => dust gradient mu^2 A / K)")
# SI scale at P9: hydrostatic cold density for a flat 200 km/s curve, zero point at 2r, against the law's
# isothermal density v^2 / (4 pi G r^2): ratio = (mu r)^2 ln 2 (FLH1 L5 / M1 form, FLH1 RESULT.md:94-96)
Gsi, kpc = 6.67430e-11, 3.0856775814913673e19
mu9_si = 1e9 / 3.0856775814913673e22
lock_si = {}
for rk in (1.0, 10.0, 100.0):
    r = rk * kpc
    v = 2.0e5
    rho_c = mu9_si ** 2 * v ** 2 * math.log(2.0) / (4 * math.pi * Gsi)
    rho_law = v ** 2 / (4 * math.pi * Gsi * r ** 2)
    lock_si[f'{rk:g}_kpc'] = dict(rho_cold_kg_m3=rho_c, rho_law_kg_m3=rho_law, ratio=rho_c / rho_law)
RES['LOCK_SI_P9'] = lock_si
for k_, d in lock_si.items():
    out(f"LOCK at P9, SI, r = {k_}: hydrostatic cold {d['rho_cold_kg_m3']:.2e} kg/m^3 against the law's "
        f"{d['rho_law_kg_m3']:.2e}: ratio {d['ratio']:.2e} (a scale, not a solution: the configuration is Jeans-unstable, "
        f"FBR1 D2)")

# ============================================================ I1b: counted-once multiplier lambda * (d_t N_tot + d_x(N_tot v))
Cnt = Ntot.diff(t) + (Ntot * th.diff(x)).diff(x)
L_I1b = L_B + lam * Cnt
i1b = {}
for name, f in (('theta', th), ('P', P), ('Phi', Phi), ('rho', rh)):
    d = sp.expand(EL(L_I1b, f) - EL(L_B, f))
    c0_ = sp.Symbol('c0')
    d_const = sp.simplify(d.subs(lam, c0_).doit())
    i1b[f'new_terms_in_{name}_eq_vanish_for_const_lambda'] = bool(d_const == 0)
    # linear and homogeneous in lambda (every new term carries lambda or its derivatives exactly once)
    eps = sp.Symbol('eps')
    lin = sp.simplify(d.subs(lam, eps * lam).doit() - eps * d)
    i1b[f'new_terms_in_{name}_eq_linear_in_lambda'] = bool(lin == 0)
i1b['lambda_eq_is_continuity'] = bool(zero(EL(L_I1b, lam) - Cnt))
i1b['ok'] = all(i1b.values())
RES['I1b'] = i1b
out(f"I1b: every new term is linear in lambda and vanishes for lambda = const in the theta, P, Phi, rho equations; "
    f"the lambda equation is the clock's own continuity: {'PASS' if i1b['ok'] else 'FAIL'} {i1b}")

# ============================================================ I2a: second clock sigma carries the law, no dust on sigma
L_I2a = -rh * S_of(th) + P * A_of(sg) - Wf(P) + L_grav
el_sg = EL(L_I2a, sg)
cont_sg = (P.diff(x)).diff(t) + (P.diff(x) * sg.diff(x)).diff(x)
el_th2 = EL(L_I2a, th)
dust_cont = rh.diff(t) + (rh * th.diff(x)).diff(x)
i2a = dict(sigma_eq_is_continuity_of_Px_alone=bool(zero(el_sg - cont_sg) or zero(el_sg + cont_sg)),
           theta_eq_is_dust_only=bool(zero(el_th2 - dust_cont) or zero(el_th2 + dust_cont)))
# advected conserved density that starts at 0 stays 0: numerical demo on a periodic grid (upwind, conservative)
nx, L_box = 400, 1.0
xs = np.linspace(0, L_box, nx, endpoint=False)
dx = L_box / nx
vel = 0.3 * np.sin(2 * np.pi * xs) + 0.1
Nsig = np.zeros(nx) if not MUTATE else 1e-3 * np.exp(-((xs - 0.5) / 0.05) ** 2)
dt = 0.4 * dx / np.max(np.abs(vel))
for _ in range(2000):
    vf = 0.5 * (vel + np.roll(vel, -1))
    flux = np.where(vf > 0, vf * Nsig, vf * np.roll(Nsig, -1))
    Nsig = Nsig - dt / dx * (flux - np.roll(flux, 1))
i2a['phantom_after_2000_steps_max_abs'] = float(np.max(np.abs(Nsig)))
i2a['ok'] = bool(i2a['sigma_eq_is_continuity_of_Px_alone'] and i2a['theta_eq_is_dust_only']
                 and i2a['phantom_after_2000_steps_max_abs'] == 0.0)
RES['I2a'] = i2a
out(f"I2a: sigma equation = continuity of P_x alone (sigma's charge IS the phantom): "
    f"{i2a['sigma_eq_is_continuity_of_Px_alone']}; theta keeps dust only: {i2a['theta_eq_is_dust_only']}; "
    f"zero start stays zero (upwind transport, max |N| {i2a['phantom_after_2000_steps_max_abs']:.1e}): "
    f"{'PASS' if i2a['ok'] else 'FAIL'}")

# ============================================================ I2b: sigma with its own dust share carries the law
L_I2b = -rh * S_of(th) - rs * S_of(sg) + P * A_of(sg) - Wf(P) + L_grav
el_sg_b = EL(L_I2b, sg)
Nsg = rs + P.diff(x)
cont_sg_b = Nsg.diff(t) + (Nsg * sg.diff(x)).diff(x)
i2b = dict(sigma_eq_is_continuity_of_rho_s_plus_Px=bool(zero(el_sg_b - cont_sg_b) or zero(el_sg_b + cont_sg_b)))
i2b['ok'] = i2b['sigma_eq_is_continuity_of_rho_s_plus_Px']
RES['I2b'] = i2b
out(f"I2b: sigma equation = continuity of rho_s + P_x (form B's H1 on the second clock): {'PASS' if i2b['ok'] else 'FAIL'}")

# ============================================================ I2c: exchange potential V(theta - sigma) between the clocks
L_I2c = -rh * S_of(th) - rs * S_of(sg) + P * A_of(sg) - Wf(P) - Vf(th - sg) + L_grav
if MUTATE:   # MT4: exchange potential on theta alone (charge sink) -> the total is no longer conserved
    L_I2c = L_I2c + Vf(th - sg) - Vf(th)
e_th = EL(L_I2c, th)
e_sg = EL(L_I2c, sg)
tot_cont = (rh + Nsg).diff(t) + (rh * th.diff(x) + Nsg * sg.diff(x)).diff(x)
i2c = dict(sum_of_clock_equations_is_total_continuity=bool(zero(e_th + e_sg - tot_cont) or zero(e_th + e_sg + tot_cont)),
           single_clock_charge_not_conserved=not (zero(e_th - dust_cont) or zero(e_th + dust_cont)))
i2c['ok'] = bool(i2c['sum_of_clock_equations_is_total_continuity'] and i2c['single_clock_charge_not_conserved'])
RES['I2c'] = i2c
out(f"I2c: sum of the two clock equations = continuity of rho + rho_s + P_x (total charge conserved, exchange local): "
    f"{i2c['sum_of_clock_equations_is_total_continuity']}; each clock's own charge exchanged: "
    f"{i2c['single_clock_charge_not_conserved']}: {'PASS' if i2c['ok'] else 'FAIL'}")

# ============================================================ I4a: integral (Poisson-kernel) source for the law, off the clock
# QUMOND-type: Phi_N solves Phi_N'' = 4 pi G rho_b (its Green function is the integral kernel); the law's phantom is
# d_x[(nu(|Phi_N'|) - 1) Phi_N'] / (4 pi G); the clock keeps K(Q) dust only.
# The bi-potential action L = -(2 Phi' PhiN' - Qnu(PhiN')) / (8 pi G) - (rho_b + rho) Phi (rho enters via S_of)
L_I4a = (-rh * S_of(th) - (2 * Phi.diff(x) * PhiN.diff(x) - sp.Function('Qnu')(PhiN.diff(x))) / (8 * sp.pi * G)
         - rb * Phi)
if MUTATE:   # MT3: put the law back on the clock (H1 restored) -> the clock equation is no longer dust only
    L_I4a = L_I4a + P * A_of(th) - Wf(P)
e_phi4 = EL(L_I4a, Phi)
e_phiN4 = EL(L_I4a, PhiN)
e_th4 = EL(L_I4a, th)
i4a = dict(theta_eq_is_dust_only=bool(zero(e_th4 - dust_cont) or zero(e_th4 + dust_cont)),
           PhiN_sourced_by_baryons_and_dust=str(sp.simplify(e_phi4)),
           Phi_eq=str(sp.simplify(e_phiN4)))
# the Phi variation gives PhiN'' = 4 pi G (rho_b + rho): the law's source is the matter field through the kernel,
# not a conserved charge of any clock; on FRW (no gradients) it is zero and switches on with any density gradient
i4a['law_source_not_a_clock_charge'] = bool(i4a['theta_eq_is_dust_only'])
i4a['ok'] = i4a['law_source_not_a_clock_charge']
RES['I4a'] = i4a
out(f"I4a: clock equation = dust continuity only: {i4a['theta_eq_is_dust_only']}; Phi variation: "
    f"{i4a['PhiN_sourced_by_baryons_and_dust']} = 0 (PhiN sourced by the matter through the Poisson kernel): "
    f"{'PASS' if i4a['ok'] else 'FAIL'}  -> N1 is met (law sourced without the clock's charge)")

# ============================================================ numbers: P9, FLH1 caps, CSD1 delivery
MPC_M = 3.0856775814913673e22
AU_M = 1.495978707e11
mu9 = 1e9 / MPC_M
rJ_AU = 1 / mu9 / AU_M
lamJ_AU = 2 * math.pi / mu9 / AU_M
RES['P9'] = dict(mu_per_m=mu9, one_over_mu_AU=rJ_AU, jeans_wavelength_AU=lamJ_AU)
out(f"P9: mu_K = 1e9 per Mpc = {mu9:.4e} per m; 1/mu = {rJ_AU:.1f} AU; Jeans wavelength 2 pi / mu = {lamJ_AU:.0f} AU "
    f"(FBR1 D2: unstable above about 1,300 AU)")

# FLH1 M1: hydrostatic gathered mass scales as mu^2 (FLH1 RESULT.md:95-96); at the cap it equals the SPARC line
caps = {'canonical': (2.80, 21.46, 0.345), 'alt': (2.22, 16.98, 0.215)}
m1 = {}
for foot, (lo, hi, fline) in caps.items():
    m1[foot] = dict(cap_lo=lo, cap_hi=hi, line=fline,
                    gap_dex_lo=math.log10(1e9 / hi), gap_dex_hi=math.log10(1e9 / lo),
                    ratio_to_demand_min=fline * (1e9 / hi) ** 2, ratio_to_demand_max=fline * (1e9 / lo) ** 2)
RES['M1_at_P9'] = m1
for foot, d in m1.items():
    out(f"M1 at P9 [{foot}]: P9 over FLH1's caps {d['cap_lo']}-{d['cap_hi']} per Mpc = +{d['gap_dex_lo']:.2f} to "
        f"+{d['gap_dex_hi']:.2f} dex; hydrostatic cold mass / demand by FLH1's mu^2 scaling "
        f"{d['ratio_to_demand_min']:.2e}-{d['ratio_to_demand_max']:.2e} (line {d['line']})")

# CSD1 D_3 table (S-seed), parsed from the committed file
csd = (ROOT / 'closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/RESULT.md').read_text().splitlines()
rows = []
for ln in csd[27:38]:
    m_ = re.match(r'^\| (\d+(?:\.\d+)?) \|((?: [0-9.]+ \|){8})$', ln)
    if m_:
        vals = [float(v_) for v_ in m_.group(2).split('|') if v_.strip()]
        rows.append((float(m_.group(1)), vals))
assert len(rows) == 9, f'CSD1 table parse: {len(rows)} rows'
D_can = np.array([r[1][:4] for r in rows])
D_alt = np.array([r[1][4:] for r in rows])
csd1 = {}
for foot, D in (('canonical', D_can), ('alt', D_alt)):
    lg = np.log10(1 / D)                    # gain a constant-gain member would need, per cell
    best = 0.5 * (lg.max() + lg.min())
    csd1[foot] = dict(D3_min=float(D.min()), D3_max=float(D.max()),
                      gain_needed_min=float(10 ** lg.min()), gain_needed_max=float(10 ** lg.max()),
                      gain_spread_dex=float(lg.max() - lg.min()), best_constant_gain=float(10 ** best),
                      worst_residual_dex=float(0.5 * (lg.max() - lg.min())), tolerance_dex=0.10)
RES['CSD1_delivery'] = csd1
for foot, d in csd1.items():
    out(f"CSD1 S-seed D_3 [{foot}]: {d['D3_min']:.4f}-{d['D3_max']:.4f} (CSD1 RESULT.md:29-37); a constant gain would "
        f"need {d['gain_needed_min']:.1f}-{d['gain_needed_max']:.1f}, spread {d['gain_spread_dex']:.2f} dex; best "
        f"single gain {d['best_constant_gain']:.1f} leaves +-{d['worst_residual_dex']:.2f} dex against CSD1's 0.10")

# I3b: constant surface source s on Sigma_3: created charge ~ s R_3^2 t; demand ~ sqrt(G M_b a0) R_3 / G.
# ratio ~ R_3 t / sqrt(M_b) at fixed epoch; R_3 ~ M_b^(1/3) (Newtonian turnaround) to M_b^(1/4) (deep-law turnaround)
i3b = {}
for name, p in (('newtonian_R3_M^1/3', 1 / 3), ('deep_law_R3_M^1/4', 1 / 4)):
    expo = p - 0.5
    spread = abs(expo) * (11.5 - 8.0)
    i3b[name] = dict(ratio_exponent=expo, spread_dex_logMb_8_to_11p5=spread, best_residual_dex=spread / 2)
RES['I3b_scaling'] = i3b
for name, d in i3b.items():
    out(f"I3b constant surface source [{name}]: created/demand ~ M_b^{d['ratio_exponent']:+.3f}; spread over log M_b "
        f"8-11.5 {d['spread_dex_logMb_8_to_11p5']:.2f} dex; best single s leaves +-{d['best_residual_dex']:.2f} dex "
        f"(CSD1 tolerance 0.10)")

allok = all(RES[k]['ok'] for k in ('C0_formB_H1', 'I1b', 'I2a', 'I2b', 'I2c', 'I4a')) and l1_ok and \
    RES['I1a']['covariant_identity_ok'] and RES['I1a']['lambda_eq_is_S'] and \
    RES['I1a']['lock_A_equals_minus_K_over_mu2_grad_rho']
RES['all_derivations_pass'] = bool(allok)
out(f"ALL DERIVATIONS: {'PASS' if allok else 'FAIL'}{'  [MUTATE run: a FAIL here is the twin biting]' if MUTATE else ''}")

suffix = '_MUTATE' if MUTATE else ''
(HERE / f'jss1_screen{suffix}.out').write_text('\n'.join(LOG) + '\n')
(HERE / f'jss1_screen{suffix}.json').write_text(json.dumps(RES, indent=1, default=str) + '\n')
