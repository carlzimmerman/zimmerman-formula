"""SFR1 A4 extension: KI2 (exact sign identity) and E1 (host tide). See SFR1_ADDENDUM_A4_EXTENSION.md. Information only.
kappa = 1/2, 5.41, L*, ell FITTED.
"""
import os, sys, json, math
import numpy as np
from scipy.optimize import brentq
sys.argv = [sys.argv[0]]
HERE = os.path.dirname(os.path.abspath(__file__))
G, MS = 6.6743e-11, 1.98892e30; KPC = 3.0857e19; YR = 3.15576e7
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / y)
nup = lambda y: -1 / (2 * y**2 * np.sqrt(0.25 + 1 / y))
muA = lambda x: x / (1 + x)
rho_crit = 3 * (67.4e3 / 3.0857e22)**2 / (8 * math.pi * G)
dust_bound = 200 * 4 * math.pi * G * 5.41 * 0.0493 * rho_crit
out = []; res = {'KI2': {}, 'E1': []}
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# KI2: point mass M at 0, host M_h at (0, 0, D), plus nothing else: grad phi_N analytic
def gradphi(x, GM, GMh, D):
    r = np.linalg.norm(x); d = x - np.array([0, 0, D]); rd = np.linalg.norm(d)
    return GM * x / r**3 + GMh * d / rd**3
def hess(x, GM, GMh, D):
    def h1(GMx, y):
        r = np.linalg.norm(y); return GMx * (np.eye(3) / r**3 - 3 * np.outer(y, y) / r**5)
    return h1(GM, x) + h1(GMh, x - np.array([0, 0, D]))
worst = {}
for foot, a0 in A0.items():
    GM, GMh = G * 1e11 * MS, G * 1e14 * MS; D = 374 * KPC
    rng = np.random.default_rng(3); errs = []
    for _ in range(12):
        x = rng.normal(size=3) * 40 * KPC
        h = 1e-4 * np.linalg.norm(x)
        flux = lambda y: (nu(np.linalg.norm(gradphi(y, GM, GMh, D)) / a0) - 1) * gradphi(y, GM, GMh, D)
        div = sum((flux(x + h * e)[i] - flux(x - h * e)[i]) / (2 * h) for i, e in enumerate(np.eye(3)))
        g = gradphi(x, GM, GMh, D); y = np.linalg.norm(g) / a0; gh = g / np.linalg.norm(g)
        ident = y * nup(y) * gh @ hess(x, GM, GMh, D) @ gh
        errs.append(abs(div - ident) / abs(ident))
    worst[foot] = max(errs)
    P(f"KI2 {foot}: exact identity vs central-difference divergence, worst rel {max(errs):.1e} -> {'PASS' if max(errs) < 1e-4 else 'FAIL'}")
res['KI2'] = worst

# E1: host tide
for foot, a0 in A0.items():
    for gname, Mb, Mh in (('1e11 Hernquist', 1e11, 1e14), ('1e9 dwarf', 1e9, 1e12)):
        GM, GMh = G * Mb * MS, G * Mh * MS
        R3 = 99.5 * (Mb / 6e10)**(1 / 3) * KPC
        for xe in (0.01, 0.1, 1.0):
            ge = xe * a0
            D = brentq(lambda d: GMh / d**2 * nu(GMh / d**2 / a0) - ge, 1e17, 1e26)
            re = brentq(lambda r: GM / r**2 * nu(GM / r**2 / a0) - ge, 1e15, 1e26)
            Rt = D * (Mb / (2 * Mh))**(1 / 3)
            ye = brentq(lambda y: y * nu(y) - xe, 1e-12, 1e6); lam = ye * nup(ye)
            if 2 * re < Rt: r = 2 * re
            elif re < Rt: r = math.sqrt(re * Rt)
            else: r = None
            if r is None:
                c = dict(foot=foot, galaxy=gname, x_e=xe, D_kpc=D / KPC, r_e_kpc=re / KPC, R_t_kpc=Rt / KPC, band=False)
                P(f"E1 {foot:9s} {gname:15s} g_e {xe:4} a0: host D {D / KPC:7.0f} kpc; r_e {re / KPC:7.1f} > R_t {Rt / KPC:6.1f} kpc: NO BAND")
            else:
                Pi = lam * (GM / r**3 - 2 * GMh / D**3)
                rho_d = 0.0 if r < R3 else dust_bound
                rt = Pi + rho_d
                mu = muA(xe); Gam = math.sqrt(-rt * (1 / mu**2 - 1)) if rt < 0 else 0.0
                ef_c = Gam * r / 3e5; ef_a = Gam * 1e10 * YR
                c = dict(foot=foot, galaxy=gname, x_e=xe, D_kpc=D / KPC, r_e_kpc=re / KPC, R_t_kpc=Rt / KPC, band=True,
                         r_kpc=r / KPC, Pi=Pi, rho_d=rho_d, rho_tau=rt, Gamma=Gam, efolds_crossing=ef_c, efolds_10Gyr=ef_a)
                P(f"E1 {foot:9s} {gname:15s} g_e {xe:4} a0: host D {D / KPC:7.0f} kpc; band r_e {re / KPC:.1f} - R_t {Rt / KPC:.1f} kpc; "
                  f"at {r / KPC:.1f} kpc rho_tau {rt:.2e} s^-2 (dust {rho_d:.1e}); "
                  + (f"BOUNDED t_grow {1 / Gam / YR / 1e6:.0f} Myr, e-folds crossing {ef_c:.2g}, 10 Gyr {ef_a:.3g}" if Gam else "rho_tau > 0"))
            res['E1'].append(c)
neg = any(c.get('band') and c['rho_tau'] < 0 for c in res['E1'])
ok = all(v < 1e-4 for v in worst.values())
word = 'NOT EVALUABLE' if not ok else ('G8 FLAG STANDS, BOUNDED' if neg else 'G8 FLAG CLEARED')
P("E1 WORD (beside):", word)
res['word'] = word
json.dump(res, open(os.path.join(HERE, 'sfr1_a4_ext.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, 'sfr1_a4_ext.out'), 'w').write("\n".join(out) + "\n")
