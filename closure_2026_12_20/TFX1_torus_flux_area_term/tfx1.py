"""TFX1: torus flux in Astra 63's Pauli model (FROZEN_CRITERIA.md).

python3 -B -W error tfx1.py          graded run
TFX1_MUTATE=1 python3 -B tfx1.py     twin: scalar tower weight 10(2n+1); S2 must FAIL (exit 1 = detected)

Lattice and kernel formulas are those of astra_63_push/day20/pauli.py (lattice() reused unedited); the kernel is
evaluated in chunks with K0 cut at z >= 700 (underflow) so that large lattices fit in memory.
"""
import os, sys
from math import pi, sqrt, log
import numpy as np
import sympy as sp
import mpmath as mpm
from scipy.special import k0

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'astra_63_push', 'day20'))
import pauli  # noqa: E402

MUTATE = os.environ.get('TFX1_MUTATE') == '1'
SW = 10 if MUTATE else 9

# ---------- S1: stationarity of I(a,b) = -4 pi a + 4 pi Lam a^2/b + U(b)
a, b, Lam = sp.symbols('a b Lambda', positive=True)
U = sp.Function('U')
I = -4*sp.pi*a + 4*sp.pi*Lam*a**2/b + U(b)
eqa, eqb = sp.diff(I, a), sp.diff(I, b)
Lsol = sp.solve(eqa, Lam)[0]                      # Lambda = b/(2a) = h/2
r1 = sp.simplify(Lsol - (b/a)/2)
r2 = sp.simplify(eqb.subs(Lam, Lsol) * b - (b*sp.diff(U(b), b) - 2*sp.pi*a))
S1 = r1 == 0 and r2 == 0
print('S1 Lambda =', Lsol, '; residuals', r1, r2, 'PASS' if S1 else 'FAIL')

# ---------- S2 analytic: k(c) = 9/2 + D(0)/2
x, c = sp.symbols('x c', real=True)
zS = sp.nsimplify(2*sp.zeta(-1, sp.Rational(3, 2)) + sp.Rational(1, 4))   # sum (2n+1) L^-z at z=0 (S^2, no zero mode)
ferm_one = sp.expand(sp.zeta(-1, 1+x).rewrite(sp.bernoulli) - x*sp.zeta(0, 1+x))  # sum_{n>=1} n (n+x)^-s at s=0
ferm = sp.expand(ferm_one.subs(x, -c) + ferm_one.subs(x, c))
D0 = 9*zS + 2*(zS + 1) + 2*(zS + 1 - 3) - 12*ferm
k_an = sp.simplify(sp.Rational(9, 2) + D0/2)
print('S2 analytic: zeta_S2(0) =', zS, '; fermion pair =', sp.simplify(ferm), '; k(c) =', k_an)
k_ok = sp.simplify(k_an - (sp.Rational(1, 6) - 6*c**2)) == 0 and zS == sp.Rational(-2, 3)


def lattice(N):
    return pauli.lattice(N)


def R(bv, cv, N, lev, sw=SW):
    n = np.arange(1, lev+1); L = n*(n+1.); m = 2*n+1; d = np.sqrt(2*L)
    spec = np.r_[L, L+d, (L-d)[1:], (n-cv)**2, (n+cv)**2]
    w = np.r_[sw*m, 2*m, 2*m[1:], -12*n, -12*n]
    ln, cnt = LAT[N]
    tot = 0.
    for i in range(0, len(spec), 100):
        s = bv*spec[i:i+100]
        z = np.sqrt(s)[:, None]*ln
        kz = np.zeros_like(z); ok = z < 700; kz[ok] = k0(z[ok])
        tot += float(np.sum(w[i:i+100] * (s/(4*pi)*np.sum(kz*cnt, axis=1))))
    return 4.5 + tot


# fidelity against Astra's model on a small lattice
LAT = {20: lattice(20)}
for cv in (0.8, 0.96):
    for bv in (0.5, 30.):
        assert abs(R(bv, cv, 20, 12, 9) - pauli.model(cv, 20, 12)(bv)[0]) < 1e-10
print('fidelity: chunked R equals pauli.model at scalar weight 9')

Lchi = mpm.nsum(lambda j: 1/(3*j+1)**2 - 1/(3*j+2)**2, [0, mpm.inf])
C = float(3*mpm.pi/2*Lchi)
for N in (220, 260):
    LAT[N] = lattice(N)
bs = np.array([0.04, 0.03, 0.02, 0.015, 0.01])
S2 = bool(k_ok)
kfit = {}
for cv in (0.0, 0.1, 0.3):
    target = 1/6 - 6*cv*cv
    for N, lev in ((220, 500), (260, 600)):
        y = np.array([R(bv, cv, N, lev) - C/bv for bv in bs])
        A = np.c_[np.ones_like(bs), bs*np.log(bs), bs]
        coef = np.linalg.lstsq(A, y, rcond=None)[0]
        ok = abs(coef[0] - target) < 0.02
        S2 = S2 and ok
        kfit[(cv, N)] = coef[0]
        print(f'S2 c={cv} N={N} lev={lev}: fitted k = {coef[0]:.5f} vs 1/6-6c^2 = {target:.5f}', 'ok' if ok else 'MISS')
print('S2', 'PASS' if S2 else 'FAIL')

# ---------- S3: joint solve with torus flux
hp = 1e-120
print(f'S3 C = {C:.6f}; torus flux shifts C_eff = C - 2 pi Psi^2')
for cv in (0.0, 0.1):
    k = 1/6 - 6*cv*cv
    Ceff_needed = hp*(2*pi - k)
    rel = Ceff_needed/C
    print(f'S3 c={cv}: k={k:.5f}; a=1 needs C_eff = h(2pi-k) = {Ceff_needed:.4e}, i.e. Psi^2 tuned to relative {rel:.3e}; '
          f'exact cancellation gives a = k/2pi = {k/(2*pi):.6f}, kappa_proxy = {1/(2*sqrt(k/(2*pi))):.5f}')
kmax = 1/6
print(f'S3 largest tuning-free area over real c: a = (1/6)/(2pi) = {kmax/(2*pi):.6f} (c = 0); kappa_proxy = sqrt(3 pi) = {sqrt(3*pi):.6f}')
for Ce in (1e-118, 0.0, -1e-125):
    k = 1/6
    disc = k*k + 8*pi*Ce/hp
    av = (k + sqrt(disc))/(4*pi) if disc >= 0 else float('nan')
    print(f'S3 family c=0: C_eff = {Ce:.1e} -> a = {av:.6g}')
rel_needed = hp*(2*pi - 1/6)/C
if not (S1 and S2):
    word = 'TFX1-NOT-EVALUABLE'
elif rel_needed > 1e-10:
    word = 'TFX1-SELECTS-HALF'
elif rel_needed <= 1e-100 and 1/6 < 2*pi:
    word = 'TFX1-NO-SELECTION'
else:
    word = 'TFX1-NOT-EVALUABLE'
print('WORD', word, '(MUTATE twin)' if MUTATE else '')
if MUTATE:
    sys.exit(1 if not S2 else 2)
