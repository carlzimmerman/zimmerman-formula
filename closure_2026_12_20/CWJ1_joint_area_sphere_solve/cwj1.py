"""CWJ1: joint area and sphere solve in Astra 63's Pauli model (FROZEN_CRITERIA.md).

python3 -B -W error cwj1.py            graded run
CWJ1_MUTATE=1 python3 -B cwj1.py       twin: fermion weight -13n per branch (S2 must FAIL)

Reuses Astra's lattice() and kernels() from astra_63_push/day20/pauli.py unedited; the model is rebuilt here with
the fermion weight as a parameter and checked equal to pauli.model at the unmutated weight.
"""
import os, sys
from math import pi, sqrt, log
import numpy as np
import sympy as sp
import mpmath as mpm
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'astra_63_push', 'day20'))
import pauli  # noqa: E402

MUTATE = os.environ.get('CWJ1_MUTATE') == '1'
FW = -13 if MUTATE else -12
results = {}


def model(c, N, levels, fw=-12):
    n = np.arange(1, levels+1)
    L, m = n*(n+1), 2*n+1
    d = np.sqrt(2*L)
    spectrum = np.r_[L, L+d, (L-d)[1:], (n-c)**2, (n+c)**2]
    weight = np.r_[9*m, 2*m, 2*m[1:], fw*n, fw*n]
    data = pauli.lattice(N)

    def R(b):
        P, _ = pauli.kernels(b*spectrum, data)
        return 4.5 + weight @ P
    return R


# fidelity: our rebuild equals Astra's model at the unmutated weight
for c in (0.8, 0.96):
    for b in (0.5, 30.):
        assert abs(model(c, 20, 12)(b) - pauli.model(c, 20, 12)(b)[0]) < 1e-12
print('fidelity: rebuilt model equals pauli.model (fermion weight -12n)')

# S1: symbolic joint equations
a, h, b, Lam, Phi, rho, beta, mu = sp.symbols('a h b Lambda Phi rho beta mu', positive=True)
Wp = sp.Function('Wp')
B = -4*sp.pi + 4*sp.pi*Lam/h + (Phi**2/(8*sp.pi) + rho)*h + beta*h*sp.log(h/mu**2)
# dI/da = B + h W'(b) = 0 ; dI/dh = a B' + a W'(b) = 0  ->  B = h B'
Lam_sol = sp.solve(sp.Eq(B, h*sp.diff(B, h)), Lam)[0]
rhs = sp.simplify(-sp.diff(B, h).subs(Lam, Lam_sol))
target = 2*sp.pi/h - Phi**2/(8*sp.pi) - rho - beta*(sp.Rational(1, 2) + sp.log(h/mu**2))
s1a = sp.simplify(Lam_sol - (h/2 + beta*h**2/(8*sp.pi)))
s1b = sp.simplify(sp.expand_log(rhs - target, force=True))
S1 = (s1a == 0) and (s1b == 0)
print('S1 Lambda(h) =', Lam_sol, '| residuals', s1a, s1b, '|', 'PASS' if S1 else 'FAIL')

# S2: small-b law b R(b) -> C = (3 pi/2) L(2, chi_-3)
Lchi = mpm.nsum(lambda k: 1/(3*k+1)**2 - 1/(3*k+2)**2, [0, mpm.inf])
C = float(3*mpm.pi/2*Lchi)
S2 = C > 0
for c in (0.0, 0.8, 0.96):
    for N, lev in ((24, 400), (32, 800)):
        with np.errstate(all='ignore'):
            bR = 1e-3*model(c, N, lev, FW)(1e-3)
        ok = abs(bR/C - 1) < 0.005
        S2 = S2 and ok
        print(f'S2 c={c} N={N} levels={lev}: b R(b=1e-3) = {bR:.5f} vs C = {C:.6f} rel {bR/C-1:+.4%}', 'ok' if ok else 'MISS')
print('S2', 'PASS' if S2 else 'FAIL')
results['C'] = C

# S3: joint solve. With rho = beta = 0, R(b)/b = 2 pi/h - Phi^2/(8 pi); the right side is largest at Phi = 0,
# and R(b)/b is decreasing on the small-b branch, so Phi = 0 gives the smallest b and the smallest a.
R96 = model(0.96, 32, 800)
for hh in (1e-2, 1e-4):
    f = lambda x: R96(x)/x - 2*pi/hh
    with np.errstate(all='ignore'):
        grid = np.geomspace(1e-3, 1., 60)
        vals = [f(x) for x in grid]
        i = next(k for k in range(len(grid)-1) if vals[k] > 0 > vals[k+1])
        bs = brentq(f, grid[i], grid[i+1], xtol=1e-14)
    amin = bs/hh
    print(f'S3 h={hh:g}: smallest b = {bs:.6g}, a_min = {amin:.6g}, sqrt(C/(2 pi h)) = {sqrt(C/(2*pi*hh)):.6g}')
    results[f'amin_{hh:g}'] = amin
hp = 1e-120
amin_phys = sqrt(C/(2*pi*hp))  # leading order; S2 fixes b R(b) -> C, subleading O(1) terms are relative O(sqrt h)
kappa_max = 1/(2*sqrt(amin_phys))
rho_need = 2*pi/hp - C/hp**2  # a = 1 means b = h: R(h)/h ~ C/h^2 must equal 2 pi/h - rho
beta_need = (C/hp**2 - 2*pi/hp)/abs(0.5 + log(hp))
print(f'S3 h=1e-120: a_min = {amin_phys:.4e}, kappa_proxy_max = {kappa_max:.4e}')
print(f'S3 a = 1 needs rho = {rho_need:.4e} or |beta| = {beta_need:.4e} (natural |rho|,|beta| <= 10)')
if not (S1 and S2):
    word = 'CWJ1-NOT-EVALUABLE'
elif abs(rho_need) <= 10 or beta_need <= 10:
    word = 'CWJ1-SELECTS-HALF'
elif abs(rho_need) >= 1e100 and beta_need >= 1e100:
    word = 'CWJ1-NO-SELECTION'
else:
    word = 'CWJ1-NOT-EVALUABLE'
print('WORD', word, '(MUTATE twin)' if MUTATE else '')
sys.exit(1 if MUTATE and not S2 else (0 if not MUTATE else 2))
