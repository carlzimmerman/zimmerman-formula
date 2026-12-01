"""TCN1 Q3-Q5: tachyon rates, reduced FRW ODE, beta = 0 (v3s structure), alpha_a < 2 rescue.

Units: H0 = 1, c = 1 (lengths in c/H0). Inputs PROVISIONAL where marked in CRITERIA section 1.
The reduced single-field action a^3 [T Psidot^2 + U Psi^2] is obtained here from tcn1_partB's Newtonian-gauge L2
(with the dust gradient term) by eliminating Phi and pi for a cos(kx) mode.
"""
import json
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# ---- symbolic T, U from the Newtonian-gauge L2 (copied structure re-derived, checked against tcn1_partB.json)
al, be, K2, k, cs2 = sp.symbols('alpha beta K_2 k c_s2', positive=True)
P, Pd, S, Sd, Pi, Pid = sp.symbols('Phi Phid Psi Psid pi pid')
# rebuild from the covariant script to avoid transcription: import and average over x
import importlib.util
spec = importlib.util.spec_from_file_location('pb', __file__.replace('tcn1_frw.py', 'tcn1_partB.py'))
pb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pb)
L2 = pb.newtonian_L2_with_dust()  # function of Phi(t,x), Psi(t,x), pi(t,x)
t, x = pb.t, pb.x
F = {pb.Phi: P, pb.Psi: S, pb.pi: Pi}
cosx, sinx = sp.cos(k * x), sp.sin(k * x)
ft = {pb.Phi: sp.Function('p')(t) * cosx, pb.Psi: sp.Function('s')(t) * cosx, pb.pi: sp.Function('q')(t) * cosx}
Lm = sp.expand(L2.subs(ft).doit())
Lm = sp.expand(sp.integrate(Lm, (x, 0, 2 * sp.pi / k)) * k / sp.pi)  # x-average times 2
rep = {sp.Derivative(sp.Function('p')(t), t): Pd, sp.Derivative(sp.Function('s')(t), t): Sd,
       sp.Derivative(sp.Function('q')(t), t): Pid}
Lm = Lm.subs(rep).subs({sp.Function('p')(t): P, sp.Function('s')(t): S, sp.Function('q')(t): Pi})
Lm = sp.expand(Lm)
assert Lm.coeff(Pd) == 0
# eliminate Phi (algebraic)
solP = sp.solve(sp.diff(Lm, P), P)[0]
L1 = sp.expand(Lm.subs(P, solP))
# pi enters with pid only through a total derivative-like cross term; integrate by parts: c*pid*S -> -c*Pi*Sd
cpid = sp.expand(L1).coeff(Pid)
assert sp.simplify(sp.diff(cpid, Pid)) == 0
cross = sp.simplify(cpid / S) if sp.simplify(cpid.subs(S, 0)) == 0 else None
assert cross is not None, 'pid couples to something other than Psi'
L1 = sp.expand(L1 - cpid * Pid - cross * Pi * Sd)
assert sp.expand(L1).coeff(Pid) == 0
solPi = sp.solve(sp.diff(L1, Pi), Pi)[0]
L0 = sp.expand(sp.simplify(L1.subs(Pi, solPi)))
T = sp.simplify(L0.coeff(Sd, 2))
U = sp.simplify(L0.subs(Sd, 0).coeff(S, 2))
assert sp.simplify(L0.coeff(Sd, 1).coeff(S, 1)) == 0
w2 = sp.factor(-U / T)
ref = -2 * k**2 * (2 * K2 * cs2 + be * k**2) * (K2 + al * k**2 - 2 * k**2) / (
    (K2 + al * k**2) * (3 * be + 4) * (-3 * K2 * cs2 + 2 * k**2))
out = {'T': str(sp.factor(T)), 'U': str(sp.factor(U)), 'omega2_from_TU': str(w2),
       'omega2_matches_partB': bool(sp.simplify(w2 - ref) == 0)}
Tf = sp.lambdify((al, be, K2, k, cs2), T, 'numpy')
w2f = sp.lambdify((al, be, K2, k, cs2), w2, 'numpy')

# ---- background (record cosmology + PROVISIONAL Planck-like densities)
h = 0.674
Om, OL = 0.315, 0.685
Or = 4.15e-5 / h**2
Oc0 = 0.120 / h**2
z0 = 1100.0
kunit = 2997.92458  # (h/Mpc) * c/H0


def E(a):
    return np.sqrt(Om / a**3 + Or / a**4 + OL)


a_i = 1 / (1 + z0)
Oc_i = Oc0 / a_i**3 / E(a_i)**2
out['inputs'] = {'h': h, 'Omega_m': Om, 'Omega_L': OL, 'Omega_r (PROV)': Or, 'Omega_c0 (PROV)': Oc0,
                 'Omega_DM(z=1100) (PROV)': Oc_i, 'H(1100)/H0': E(a_i), 'c_dust^2(z=1100) (PROV)': 1e-5}

c = 299792458.0
H0 = 67.4e3 / 3.0856776e22
r2 = {f: (a0 / (c * H0))**2 for f, a0 in (('canonical', 9.3603e-11), ('alt', 1.1312e-10))}
betas = {f: {'floor': r2[f] / 27, 'L3K1': 4 / 9 * r2[f]} for f in r2}


def K2_of(b, cs2_i=1e-5):
    # rho_bracket = Q K' - K = 2 K2 cs2 = 6 H^2 Omega (1 + 3 beta/4)  (G_cosmo = G/(1+3beta/4))
    return 3 * E(a_i)**2 * Oc_i * (1 + 3 * b / 4) / cs2_i


def cs2_of(a, b, K):
    return 3 * Oc0 / a**3 * (1 + 3 * b / 4) / K


def gamma_max(alpha, b, K, cs, kmax=None):
    ks = np.logspace(-2, 12, 4000) * np.sqrt(K)
    v = w2f(alpha, b, K, ks, cs)
    ok = 2 * ks**2 > 30 * 3 * K * cs  # quasi-static region only
    v = np.where(ok, v, np.inf)
    i = int(np.argmin(v))
    return (np.sqrt(-v[i]) if v[i] < 0 else 0.0), ks[i]


res = {}
for f in ('canonical', 'alt'):
    for lab, b in betas[f].items():
        K = K2_of(b)
        g_an = np.sqrt(b * K / (2 * (4 + 3 * b)))
        g_num, kat = gamma_max(2.0, b, K, 1e-5)
        neon = np.sqrt(3 * b / (4 * (4 - 3 * b)) * Oc_i / 1e-5)
        res[f + '|' + lab] = {'beta': b, 'K2 [H0^2]': K, 'Gamma_max/H(1100) analytic (k->inf)': g_an / E(a_i),
                              'Gamma_max/H(1100) numeric over k': g_num / E(a_i),
                              'Neon formula Gamma_max/H(1100)': neon,
                              'ratio ours/Neon': g_an / E(a_i) / neon}
out['Q3b_rates_z1100'] = res


# ---- reduced FRW ODE
def efolds(alpha, b, K, kc):
    def rhs(lna, Y):
        a = np.exp(lna)
        H = E(a)
        kp = kc / a
        cs = cs2_of(a, b, K)
        w2v = w2f(alpha, b, K, kp, cs)
        da = 1e-4
        P1 = np.log(abs((a * np.exp(da))**3 * Tf(alpha, b, K, kc / (a * np.exp(da)), cs2_of(a * np.exp(da), b, K))))
        P0 = np.log(abs((a * np.exp(-da))**3 * Tf(alpha, b, K, kc / (a * np.exp(-da)), cs2_of(a * np.exp(-da), b, K))))
        dlnP = (P1 - P0) / (2 * da) * H
        y, lnpsi = Y
        dy = (-w2v - y * y - dlnP * y) / H
        return [dy, y / H]

    def big(lna, Y):
        return Y[1] - 200.0
    big.terminal = True
    sol = solve_ivp(rhs, (np.log(a_i), 0.0), [0.0, 0.0], method='LSODA', rtol=1e-8, atol=1e-10, events=big)
    N = sol.y[1, -1]
    return float(N), float(np.exp(-sol.t[-1]) - 1), sol.status


ode = {}


def lin_growth(alpha, b, K, kc):
    def rhs(lna, Y):
        a = np.exp(lna)
        H = E(a)
        cs = cs2_of(a, b, K)
        w2v = w2f(alpha, b, K, kc / a, cs)
        da = 1e-4
        P1 = np.log(abs((a * np.exp(da))**3 * Tf(alpha, b, K, kc / (a * np.exp(da)), cs2_of(a * np.exp(da), b, K))))
        P0 = np.log(abs((a * np.exp(-da))**3 * Tf(alpha, b, K, kc / (a * np.exp(-da)), cs2_of(a * np.exp(-da), b, K))))
        dlnP = (P1 - P0) / (2 * da) * H
        return [Y[1] / H, (-w2v * Y[0] - dlnP * Y[1]) / H]
    sol = solve_ivp(rhs, (np.log(a_i), 0.0), [1.0, 0.0], method='LSODA', rtol=1e-8, atol=1e-12, max_step=0.01)
    return float(np.log(abs(sol.y[0, -1])))

for f in ('canonical', 'alt'):
    for lab, b in betas[f].items():
        K = K2_of(b)
        for kh in (0.1, 1.0, 10.0):
            N, zstop, st = efolds(2.0, b, K, kh * kunit)
            ode[f'{f}|{lab}|k={kh}'] = {'N (ln growth; capped at 200)': N, 'z_reached': zstop,
                                         'Gamma_max*t-scale': None}
    # beta = 0, alpha = 2 (v3s structure) and GR + dust (alpha = 0) reference
    for lab, alpha in (('beta0_alpha2_v3s', 2.0), ('GRdust_alpha0', 0.0)):
        K = K2_of(0.0)
        for kh in (0.1, 1.0, 10.0):
            ode[f'{f}|{lab}|k={kh}'] = {'ln|Psi(z=0)/Psi(1100)| (linear integration)': lin_growth(alpha, 0.0, K, kh * kunit)}
out['Q3c_Q4_reduced_FRW_efolds'] = ode

# ---- Q4 analytic: beta = 0, alpha = 2: max growth rate vs Jeans rate sqrt(4 pi G rho) = sqrt(K2 cs2 / 2)
q4 = {}
for zz in (1100.0, 10.0, 0.0):
    a = 1 / (1 + zz)
    K = K2_of(0.0)
    cs = cs2_of(a, 0.0, K)
    gm, kat = gamma_max(2.0, 0.0, K, cs)
    q4[f'z={zz}'] = {'Gamma_max/Jeans_rate': gm / np.sqrt(K * cs / 2), 'Jeans_rate/H': np.sqrt(K * cs / 2) / E(a)}
out['Q4_beta0_rate_vs_jeans'] = q4

# ---- K2 window: Gamma_max <= H0 today
win = {}
for f in ('canonical', 'alt'):
    for lab, b in betas[f].items():
        Kmax = 2 * (4 + 3 * b) / b
        cs_i = 3 * Oc0 / a_i**3 * (1 + 3 * b / 4) / Kmax
        win[f + '|' + lab] = {'K2_max [H0^2]': Kmax, 'mu_K_max (K2=2 mu_K^2) [1/Mpc]': np.sqrt(Kmax / 2) * h / kunit,
                              'implied c_s^2(z=1100)': cs_i}
        # record's v3s mu_K readings, theta-extended
        for muK, nm in ((0.1, '0.1/Mpc'), (14.8 * h, '14.8h/Mpc')):
            Kv = 2 * (muK / h * kunit)**2
            win[f + '|' + lab]['Gamma_max/H0 at mu_K ' + nm] = np.sqrt(b * Kv / (2 * (4 + 3 * b)))
out['Q3_window'] = win

# ---- Q5 alpha = 2 - delta: band rate at z = 1100 over a delta grid (alpha >= 0 first, then beyond)
q5 = {}
for f in ('canonical', 'alt'):
    for lab, b in betas[f].items():
        K = K2_of(b)
        rows = []
        for dl in np.logspace(-4, 4, 161):
            alpha = 2.0 - dl
            ks = np.logspace(-6, 6, 6000) * np.sqrt(K)
            v = w2f(alpha, b, K, ks, 1e-5)
            ok = (2 * ks**2 > 90 * K * 1e-5) & (K + alpha * ks**2 > 0)
            v = np.where(ok, v, np.inf)
            gm = np.sqrt(-v.min()) if v.min() < 0 else 0.0
            rows.append((dl, gm / E(a_i)))
        need = [r_[0] for r_ in rows if r_[1] <= 1.0]
        q5[f + '|' + lab] = {'min Gamma_band/H over alpha in [0, 2)': min(r_[1] for r_ in rows if r_[0] <= 2.0),
                              'smallest delta with Gamma_band <= H': (min(need) if need else None),
                              'alpha_a there': (2 - min(need) if need else None),
                              'mu(0) = delta/2 there': (min(need) / 2 if need else None),
                              'delta=0.02 (mu(0)=0.01) Gamma_band/H': [r_[1] for r_ in rows if abs(np.log10(r_[0] / 0.02)) < 0.026][0]}
out['Q5_rescue'] = q5
print(json.dumps(out, indent=1, default=float))
json.dump(out, open('tcn1_frw.json', 'w'), indent=1, default=float)
