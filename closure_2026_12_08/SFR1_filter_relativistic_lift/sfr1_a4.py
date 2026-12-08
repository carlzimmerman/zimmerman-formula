"""SFR1 addendum A4: form B's G4 row (rho_tau = D.P + rho_d > 0) on a galaxy in a uniform external field, by the linear
external-field lobe with rule 6's dust (criteria SFR1_ADDENDUM_A4_CRITERIA.md). Information only.
Usage: python3 sfr1_a4.py [--mutate]  (--mutate: Theta forced to 1 in the lobe). kappa = 1/2, 5.41, L*, ell FITTED.
"""
import os, sys, json, math
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = '--mutate' in sys.argv
G, MS, C = 6.6743e-11, 1.98892e30, 2.99792458e8
KPC = 3.0857e19; YR = 3.15576e7
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
KAPPA = 0.5
MU_P9 = 1e9 / 3.0857e22
out = []; res = {'mutate': MUT, 'cases': []}
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
nu = lambda y: 0.5 + math.sqrt(0.25 + 1 / y)
lam = lambda y: -1 / (2 * y * math.sqrt(0.25 + 1 / y))
muA = lambda x: x / (1 + x)
rho_crit = 3 * (67.4e3 / 3.0857e22)**2 / (8 * math.pi * G)
dust_bound = 200 * 4 * math.pi * G * 5.41 * 0.0493 * rho_crit          # s^-2, 200 x cosmic mean of the dust
GAL = {'1e11 Hernquist': (1e11, 3.0), '1e9 dwarf': (1e9, 1.0)}

def Mfrac_out(r, a):          # Hernquist: M(>r)/M = 1 - r^2/(r+a)^2
    return 1 - r * r / (r + a)**2

P(f"dust bound outside R_3 (200 x cosmic mean): {dust_bound:.2e} s^-2")
for foot in ('canonical', 'alt'):
    a0 = A0[foot]
    b = 4 * math.pi * a0**2 / (KAPPA**2 * C**2)
    for gname, (Mb, akpc) in GAL.items():
        GM = G * Mb * MS; a = akpc * KPC
        R3 = 99.5 * (Mb / 6e10)**(1 / 3) * KPC
        for xe in (0.01, 0.1, 1.0):
            ge = xe * a0
            re = brentq(lambda r: (GM / r**2) * nu(GM / r**2 / a0) - ge, 1e15, 1e26)
            rL = 2 * re
            ye = xe   # g_N/a0 of the external field (QUMOND reading: external Newtonian field y_e with nu(y_e) y_e = x_e)
            ye = brentq(lambda y: y * nu(y) - xe, 1e-12, 1e6)
            Pi = lam(ye) * GM / rL**3                       # equatorial minimum of the law's charge, s^-2
            rho_d = 0.0 if rL < R3 else dust_bound
            rho_tau = Pi + rho_d
            q = Pi / b
            mfrac = 0.577 * Mfrac_out(rL, a)
            mu = muA(xe); ML, MT = 1 / mu**2, 1 / mu
            Theta = 1.0 if MUT else (0.0 if q <= 0 else None)
            if rho_tau < 0 and Theta == 0.0:
                Gam = math.sqrt(-rho_tau * (ML - 1)); kind = 'BOUNDED'
            elif rho_tau < 0:
                Gam = float('inf'); kind = 'UNBOUNDED'
            else:
                Gam = 0.0; kind = 'NONE'
            cross = rL / 3e5
            ef_cross = Gam * cross if math.isfinite(Gam) else float('inf')
            ef_age = Gam * 1e10 * YR if math.isfinite(Gam) else float('inf')
            c = dict(foot=foot, galaxy=gname, x_e=xe, r_e_kpc=re / KPC, r_L_kpc=rL / KPC, R3_kpc=R3 / KPC, Pi_min=Pi,
                     rho_d=rho_d, rho_tau_min=rho_tau, q=q, vol_frac=0.577, mass_frac=mfrac, growth=kind,
                     Gamma=Gam, t_grow_Myr=(1 / Gam / YR / 1e6 if Gam and math.isfinite(Gam) else None),
                     efolds_crossing=ef_cross, efolds_10Gyr=ef_age)
            res['cases'].append(c)
            tg = f"{c['t_grow_Myr']:.0f} Myr" if c['t_grow_Myr'] else ('unbounded' if kind == 'UNBOUNDED' else '-')
            P(f"{foot:9s} {gname:15s} g_e {xe:4} a0: r_L {rL / KPC:8.1f} kpc (R_3 {R3 / KPC:5.1f}); Pi_min {Pi:.2e}; rho_d {rho_d:.1e}; "
              f"rho_tau_min {rho_tau:.2e} s^-2; q {q:.1e}; mass frac {mfrac:.1e}; {kind}: t_grow {tg}; e-folds crossing "
              f"{ef_cross:.2g}, 10 Gyr {ef_age:.3g}")
# controls
import numpy as np
bg = json.load(open(os.path.join(HERE, '..', '..', 'closure_2026_12_04', 'H2N1_h2_nonradial_pi6_at_p9', 'h2n1_backgrounds.json')))
kb5 = {}
for foot in ('canonical', 'alt'):
    a0 = A0[foot]; GM = G * 5e10 * MS; R = 3 * KPC
    r = np.logspace(-3, 4, 4000) * KPC
    gN = GM * np.minimum(1, (r / R)**3) / r**2
    F = r**2 * gN * np.array([nu(x / a0) - 1 for x in gN])
    Pi = np.gradient(F, r) / r**2
    mine = float(Pi.min())
    kb5[foot] = dict(Pi_min=mine, B5_qmin=bg[f'B5|{foot}|npd1000']['qmin'], ok=(mine >= 0) and bg[f'B5|{foot}|npd1000']['qmin'] > 0)
    # KD planted negative dust
    kd = (mine + (-2 * float(Pi.max()))) < 0
    kb5[foot]['KD_flagged'] = bool(kd)
    P(f"KB5 {foot}: isolated ball charge min {mine:.2e} (>= 0: {mine >= 0}); H2N1 B5 qmin {kb5[foot]['B5_qmin']:.2e} -> "
      f"{'PASS' if kb5[foot]['ok'] else 'FAIL'}; KD planted negative dust flagged: {kd}")
ctrl = all(v['ok'] and v['KD_flagged'] for v in kb5.values())
neg = any(c['rho_tau_min'] < 0 for c in res['cases'])
unb = any(c['growth'] == 'UNBOUNDED' for c in res['cases'])
word = ('NOT EVALUABLE' if not ctrl else 'G8 FLAG CLEARED' if not neg else
        'G8 FLAG STANDS: NEGATIVE CHARGE, UNBOUNDED' if unb else 'G8 FLAG STANDS, BOUNDED')
P("WORD:", word)
res.update(controls=kb5, word=word, dust_bound=dust_bound)
tag = '_MUTATE' if MUT else ''
json.dump(res, open(os.path.join(HERE, f'sfr1_a4{tag}.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, f'sfr1_a4{tag}.out'), 'w').write("\n".join(out) + "\n")
