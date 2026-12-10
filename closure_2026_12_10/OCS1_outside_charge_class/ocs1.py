#!/usr/bin/env python3
"""OCS1: classify the frames of the law's Legendre term (sympy, 1+1 weak field) and grade the clue-built action
on stored numbers, per footing. Spec: FROZEN_CRITERIA.md. Information only; adopts nothing; changes no gate word.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. No network.
Usage: python3 ocs1.py [--mutate]
"""
import json, sys, os
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
FLH1 = os.path.join(ROOT, 'closure_2026_11_28', 'FLH1_field_law_cold_part_not_gathering')
MUT = '--mutate' in sys.argv
out_lines = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out_lines.append(s)

t, x = sp.symbols('t x', real=True)
K, mu, lam = sp.symbols('K mu lambda', positive=True)
Phi, xi, P, sig, phi, v = [sp.Function(n)(t, x) for n in ('Phi', 'xi', 'P', 'sigma', 'phi', 'v')]
rho = sp.Function('rho_b')(x)
s_fix = sp.Function('s')(x)
Wf = sp.Function('W')
D = sp.Derivative

def dvar(L, f):
    """Euler-Lagrange expression of L for field f (derivatives up to second order)."""
    terms = sp.diff(L, f)
    for d, sgn in (((t,), -1), ((x,), -1), ((t, x), 1), ((x, x), 1), ((t, t), 1)):
        der = D(f, *d)
        dL = sp.diff(L, der)
        if dL != 0:
            for var in d:
                dL = sp.diff(dL, var)
            terms += sgn * dL
    return sp.expand(terms)

def noether(L, f):
    """Shift charge and current, mixed derivative put in the charge (ZBS2's convention)."""
    N = sp.diff(L, D(f, t)) - sp.diff(sp.diff(L, D(f, t, x)), x)
    J = sp.diff(L, D(f, x)) - sp.diff(sp.diff(L, D(f, x, x)), x)
    return sp.expand(N), sp.expand(J)

def shift_symmetric(L, f):
    return sp.simplify(sp.diff(L, f)) == 0 and L.has(f)

def poisson_X(L):
    E = dvar(L, Phi)
    Pxx = D(Phi, x, x)
    sol = sp.solve(sp.Eq(E, 0), Pxx)[0]
    return sp.expand(sol / K - rho)

def classify(name, L, fields, frame_field=None, bernoulli_mult=None):
    X = poisson_X(L)
    Px = D(P, x)
    res = {'frame': name, 'X': str(X)}
    charges = {}
    in_class = False
    ident_ok = True
    for f in fields:
        if shift_symmetric(L, f):
            N, J = noether(L, f)
            ident = sp.simplify(dvar(L, f) + sp.diff(N, t) + sp.diff(J, x))
            ident_ok &= (ident == 0)
            charges[str(f.func)] = str(N)
            if sp.diff(N, Px) != 0:
                in_class = True
    res['charges'] = charges
    res['noether_identity_ok'] = bool(ident_ok)
    res['polarisation_in_X'] = bool(sp.diff(X, Px) != 0)
    res['class'] = 'IN CLASS' if in_class else 'OUTSIDE'
    # emptiness
    empty = None
    if frame_field is not None:
        Ev = dvar(L, frame_field)
        Ev0 = sp.simplify(Ev.subs({D(P, t): 0, D(P, x): 0}).subs(P, 0))
        lin = sp.simplify(sp.diff(Ev, P, 2)) == 0
        empty = (Ev0 == 0) and lin
        res['frame_EL'] = str(sp.factor(Ev))
        res['frame_EL_at_P0'] = str(Ev0)
    if bernoulli_mult is not None:
        Es = dvar(L, bernoulli_mult)  # dL/dsigma = -B (or -B - xi a ... )
        res['multiplier_EL'] = str(Es)
        # if the multiplier equation is B = 0 identically and a = d_x B, then a = 0 and P = W'^-1(0) = 0
        B = phi_B
        empty = sp.simplify(Es + B) == 0
    res['empty'] = empty
    return res, X

say('OCS1 ocs1.py', '(MUTATE)' if MUT else '')
say('kappa = 1/2 and 5.41 FITTED. Footings never pooled. Information only.')

# share in potential-flow form (F2/F3/F4) and the clock (F1)
phi_B = D(phi, t) + D(phi, x)**2 / 2 + Phi
L_grav = -D(Phi, x)**2 / (2 * K) - rho * Phi
L_share = -sig * phi_B
psi = Phi - D(xi, t) - D(xi, x)**2 / 2
psi_mut = Phi - D(xi, x)**2 / 2           # MUTATE: law off the clock

frames = {}
# K0 / F1: clock (MUT2 / form B carrier), Legendre form of the law, clock dust mu^2 psi^2 / 2K
psi1 = psi_mut if MUT else psi
L_F1 = L_grav - P * sp.diff(psi1, x) - Wf(P) + mu**2 * psi1**2 / (2 * K)
r, X1 = classify('F1 clock', L_F1, [Phi, xi, P])
Nxi, _ = noether(L_F1, xi)
r['X_minus_N'] = str(sp.simplify(X1 - Nxi))
r['empty'] = False  # carried: form B's galaxies switch the law on (FLH1 KJ, ZBS2)
r['empty_note'] = 'carried (form B / MUT2 switch the law on; FLH1 "the shared current feeds P")'
frames['F1'] = r
# F2: the share's own potential flow
L_F2 = L_grav + L_share - P * sp.diff(phi_B, x) - Wf(P)
r, _ = classify('F2 share potential flow', L_F2, [Phi, phi, P, sig], bernoulli_mult=sig)
frames['F2'] = r
# F2': polarisation carried by the share, P = sigma * xi_int
xin = sp.Function('xin')(t, x)
L_F2b = L_grav - sig * phi_B - sig * xin * sp.diff(phi_B, x) - Wf(sig * xin)
Es = dvar(L_F2b, sig); Ex = dvar(L_F2b, xin)
# use the xin equation (sigma != 0) to remove a, then the sigma equation must be -B = 0
# on shell of the xi_int equation (sigma != 0): Ex/sigma = -(a + W'), so the sigma equation reduces to Es - xin*Ex/sigma
red = sp.simplify(sp.expand(Es - xin * Ex / sig))
frames['F2b'] = {'frame': "F2' share carries P = sigma xi", 'sigma_EL_after_xi_EL': str(red),
                 'empty': bool(red is not None and sp.simplify(red + phi_B) == 0),
                 'class': 'IN CLASS' if (noether(L_F2b, phi)[0].has(D(xin, x)) or noether(L_F2b, phi)[0].has(D(sig, x)))
                 else 'OUTSIDE', 'phi_charge': str(noether(L_F2b, phi)[0])}
# F3: independent frame with own velocity field v (FLH1 C_u)
L_F3 = L_grav + L_share - P * (D(Phi, x) + D(v, t) + v * D(v, x)) - Wf(P)
r, _ = classify('F3 independent frame', L_F3, [Phi, phi, P, sig, v], frame_field=v)
frames['F3'] = r
# F4: fixed frame
L_F4 = L_grav + L_share - P * D(Phi, x) - Wf(P)
r, _ = classify('F4 fixed frame', L_F4, [Phi, phi, P, sig])
r['empty'] = 'BIANCHI-BREAK'
r['empty_note'] = 'P couples to Phi_x in a non-dynamical frame: not a scalar; stress non-conservation (DEC1 S3, cited)'
frames['F4'] = r

# K-plant (a): GR + share, no law
L_Ka = L_grav + L_share
Xa = poisson_X(L_Ka)
kplant_a = sp.simplify(Xa - sig) == 0
# K-plant (b): F3 + explicit source lambda * v * s(x)
L_Kb = L_F3 + lam * v * s_fix
rb, _ = classify('K-plant F3 + source', L_Kb, [Phi, phi, P, sig, v], frame_field=v)
kplant_b = (rb['class'] == 'OUTSIDE') and (rb['empty'] is False)

for k, r in frames.items():
    say(f"[{k}] {r['frame']}: class {r['class']}; empty {r['empty']}")
    for kk in ('X', 'charges', 'X_minus_N', 'noether_identity_ok', 'frame_EL', 'frame_EL_at_P0', 'multiplier_EL',
               'sigma_EL_after_xi_EL', 'empty_note'):
        if kk in r:
            say(f"    {kk}: {r[kk]}")
say(f"[K-plant a] GR + share: X = {Xa}; reads 'no phantom': {kplant_a}")
say(f"[K-plant b] F3 + lambda v s(x): class {rb['class']}, empty {rb['empty']}; PASS: {kplant_b}")

ok_frames = [k for k, r in frames.items() if r['class'] == 'OUTSIDE' and r['empty'] is False]
say('frames OUTSIDE and non-empty:', ok_frames if ok_frames else 'NONE')

# static health: Legendre-reduced F(g), with K|P| = a0 g/(g + a0)
g, a0 = sp.symbols('g a0', positive=True)
Pg = a0 * g / (K * (g + a0))
Fp = g / K - Pg                 # F'(g)
Fpp = sp.simplify(sp.diff(Fp, g))
health = {'Fprime': str(sp.simplify(Fp)), 'Fsecond': str(Fpp),
          'Fprime_pos': bool(sp.simplify(Fp - g**2 / (K * (g + a0))) == 0),
          'Fsecond_pos': bool(sp.simplify(Fpp - (g**2 + 2 * a0 * g) / (K * (g + a0)**2)) == 0)}
y = sp.symbols('y', positive=True)
Wy = (a0**2 / K) * (-y - sp.log(1 - y))
# W'(P) = g: dW/dP = (K/a0) dW/dy = a0 y/(1-y); check inverse of K P = a0 g/(g+a0)
health['W_consistent'] = bool(sp.simplify((K / a0) * sp.diff(Wy, y) - a0 * y / (1 - y)) == 0 and
                              sp.simplify((a0 * y / (1 - y)).subs(y, g / (g + a0)) - g) == 0)
say('static health:', health)

# G14: mean polarisation charge on a periodic volume
Lb = sp.symbols('L_box', positive=True)
cs = sp.symbols('c1:4'); ns = (1, 2, 5)
Pper = sum(c * sp.sin(2 * sp.pi * n * x / Lb) + c * sp.cos(2 * sp.pi * n * x / Lb) for c, n in zip(cs, ns))
mean_pol = sp.simplify(sp.integrate(-sp.diff(Pper, x), (x, 0, Lb)) / Lb)
say('G14: <rho_pol> over a periodic box =', mean_pol)

# ---------------- stored numbers ----------------
A1 = json.load(open(os.path.join(FLH1, 'flh1_posthoc_A1.json')))
NUM = json.load(open(os.path.join(FLH1, 'flh1_numbers.json')))
LINE = {'canonical': 0.345, 'alt': 0.215}
if MUT:
    LINE = {'canonical': 2.0, 'alt': 2.0}
rows = {}
knum = True
for fo in ('canonical', 'alt'):
    readings = {}
    for kind in ('ramp', 'once'):
        for rd in ('snapshot', 'phase_mixed'):
            vals = [v[rd] for k, v in A1['cells'].items() if k.startswith(fo + '|') and k.endswith('|' + kind)]
            readings[f'{rd}|{kind}'] = (min(vals), max(vals), len(vals))
    best = min(readings, key=lambda k: readings[k][1])
    g10a_pass = readings[best][1] <= LINE[fo]
    L = NUM['lines'][fo]
    caps = L['mu_cap_cells_rta']; forest = L['forest_mu_min']['z2|cs13']; bbn = L['lower']
    window = min(caps) >= max(forest, bbn)
    ref = {'canonical': (2.80, 21.46, 2.22), 'alt': (2.22, 16.98, 2.22)}[fo]
    knum &= abs(caps[0] - ref[0]) / ref[0] < 1e-2 and abs(caps[1] - ref[1]) / ref[1] < 1e-2
    knum &= abs(forest - 17.02) / 17.02 < 1e-2 and abs(bbn - 8.89e6) / 8.89e6 < 1e-2
    g11 = {'canonical': (113.7, 98.7), 'alt': (126.8, 95.1)}[fo]
    rows[fo] = {
        'G10a_share_present': {'readings': readings, 'most_favourable': best,
                               'max_in_best': readings[best][1], 'line': LINE[fo],
                               'word': 'PASSES' if g10a_pass else 'FAILS'},
        'Jeans_window': {'mu_cap_min': min(caps), 'mu_cap_max': max(caps), 'forest': forest, 'BBN': bbn,
                         'word': 'OPEN' if window else 'EMPTY',
                         'gap_dex_forest_vs_mincap': float(sp.log(forest / min(caps), 10))},
        'G10c': {'HUD': {'canonical': -0.507, 'alt': -0.545}[fo], 'AGC114905': {'canonical': -0.727, 'alt': -0.765}[fo],
                 'line': -0.10, 'word': 'FAILS'},
        'G11a': {'bare_law_chi2': g11[0], 'best_additive_layout_chi2': g11[1], 'line': 73.7,
                 'word': 'FAILS' if g11[1] > 73.7 else 'PASSES'},
        'G13a': {'Z_outer': {'canonical': 0.52, 'alt': 0.38}[fo], 'word': 'PASSES (carried, MUT2 chameleon)'},
        'G14': {'mean_rho_pol': str(mean_pol), 'word': 'PASSES by construction (5.41 FITTED)'},
        'health': {'static_elliptic': health['Fprime_pos'] and health['Fsecond_pos'],
                   'c_T': 'PASSES (GR tensor sector)', 'dynamic': 'law never switches on (F2, F3 EMPTY)'},
        'carried_MUT2': {'G1': 'PASSES', 'G2': 'PASSES', 'G3': 'PASSES', 'G4': 'PASSES', 'G5': 'PASSES',
                         'G9': 'PASSES', 'G7': 'PASSES'},
        'not_graded': ['G10b', 'G10d', 'G12', 'G6'] if not g10a_pass else [],
    }
    if ok_frames and g10a_pass:
        g0b = 'DERIVES BOTH'
    elif ok_frames:
        g0b = 'DERIVES GALAXY ONLY'
    else:
        g0b = 'FAILS'
    rows[fo]['G0b_OUT'] = g0b
    pairA = (not ok_frames) or ((not g10a_pass) and not window)
    rows[fo]['pairs'] = {'A (C1 no-go x C3+C4 counted once with a cold share)': bool(pairA),
                         'B (G10c x C7 WEP)': 'carried: LAW2 rule 0 + SOC1 TDG hold-out FAILS',
                         'C (G11a x C8)': bool(g11[1] > 73.7)}
    rows[fo]['lane_word'] = 'CLUES CONTRADICT' if pairA else ('ONE ACTION FORCED' if g0b == 'DERIVES BOTH' else 'NOT EVALUABLE')
    say(f"\n== {fo} ==")
    for kk, vv in rows[fo].items():
        say(f"  {kk}: {vv}")

LCDM = {'G0b': 'no law (halo from a particle; share FITTED)', 'G10a': 'mean -0.05 vs form B -0.003 (LAW2)',
        'G10c': 'FAILS LOW; AGC 114905 not allowed (LAW2)', 'G11a': 'chi2 8954 (LAW2)',
        'G13a': 'PASSES FRAGILE, Z -1.09 / -1.30 (LAW2)', 'G14': 'PASSES', 'health / Cassini': 'PASS'}
say('\nLCDM beside:', LCDM)

controls = {
    'K0_F1_in_class': frames['F1']['class'] == ('OUTSIDE' if MUT else 'IN CLASS'),
    'K0_X_minus_N_zero': (frames['F1']['X_minus_N'] == '0') if not MUT else True,
    'K_plant_a': bool(kplant_a), 'K_plant_b': bool(kplant_b),
    'noether_identities': all(r.get('noether_identity_ok', True) for r in frames.values()),
    'K_num': bool(knum),
}
if MUT:
    controls['MUTATE_bites'] = (frames['F1']['class'] == 'OUTSIDE') and all(
        rows[f]['G10a_share_present']['word'] == 'PASSES' for f in rows)
say('\ncontrols:', controls)
say('ALL CONTROLS PASS' if all(controls.values()) else 'SOME CONTROL FAILED')

tag = '_MUTATE' if MUT else ''
json.dump({'frames': frames, 'kplant_b': rb, 'health': health, 'rows': rows, 'LCDM_beside': LCDM,
           'controls': controls, 'mutate': MUT}, open(os.path.join(HERE, f'ocs1{tag}.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, f'ocs1{tag}.out'), 'w').write('\n'.join(out_lines) + '\n')
