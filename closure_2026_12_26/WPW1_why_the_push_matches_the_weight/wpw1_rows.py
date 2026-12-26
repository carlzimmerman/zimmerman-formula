#!/usr/bin/env python3
"""WPW1: the numbers in RESULT.md that are not theorems, all in one place. No galaxy data. Usage: python3 -I wpw1_rows.py
Canonical a0 = 9.36e-11, alt 1.131e-10 m/s^2, never pooled. Dark energy from the record's own a0 = kappa c sqrt(G rho), kappa = 1/2 (fitted), canonical."""
import math
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp, quad
G, c, Msun, Mpc = 6.6743e-11, 2.99792458e8, 1.98841e30, 3.0856776e22
FOOT = (('canonical', 9.36e-11), ('alt', 1.131e-10))
crho = 9.36e-11/0.5                                   # c sqrt(G rho)
cH = math.sqrt(8*math.pi/3)*crho                      # c H of empty space with this dark energy

print('1. A black hole (weight M, push m, both as masses, edge between G M/c^2 and 2 G M/c^2) whose flux G m/r^2 nowhere exceeds a0, so M/m >= c^4/(4 G M a0) = c^2/(2 sqrt(G m a0))')
for n, a0 in FOOT:
    print(f'   {n}: one that weighs 1e12 kg weighs at least {c**4/(4*G*1e12*a0):.2g} times its push; one that pushes like 1e12 kg weighs at least {c*c/(2*math.sqrt(G*1e12*a0)):.2g} times its push; only one of {c**4/(4*G*a0):.3g} kg = {c**4/(4*G*a0)/Msun:.2g} Msun could have weight = push')
print(f'   with the push on record, Q = a0 g/(a0+g) + eps g, eps = 0.003, the flux can pass a0; there Q = eps s, the field weighs 1/eps times Maxwell\'s, and weight/push is at least 1/sqrt(eps) = {1/math.sqrt(.003):.1f}')

print('2. All fluid matched from the start: how much the clumps of all matter grow until today (linear; one size, one that is already inside the horizon at a = 1e-5; standard numbers for the mean densities)')
Om, Ob, Or = 0.315, 0.0493, 9.2e-5; OL, fb = 1-Om-Or, Ob/Om
def grow(push_from):
    def rhs(N, y):
        a = math.exp(N); e2 = Om/a**3+Or/a**4+OL; dl = .5*(-3*Om/a**3-4*Or/a**4)/e2; om = Om/a**3/e2; on = 1. if a > 1/1090 else 0.; own = 0. if a > push_from else 1.
        db, vb, dc, vc = y
        return [vb*on, (-(2+dl)*vb+1.5*om*(fb*db+(1-fb)*dc))*on, vc, -(2+dl)*vc+1.5*om*(fb*db+(1-fb)*dc*own)]
    y, cuts = [0, 0, 1, 1], sorted({1e-5, 1/1090, min(max(push_from, 1e-5), 1), 1})
    for a, b in zip(cuts, cuts[1:]): y = solve_ivp(rhs, (math.log(a)+1e-12, math.log(b)), y, rtol=1e-8, atol=1e-10, max_step=.05).y[:, -1]
    return fb*y[0]+(1-fb)*y[2]
g = [grow(2), grow(0), grow(1/1090)]; print(f'   no push {g[0]:.4g}; matched from the start {g[1]:.4g} = 1/{g[0]/g[1]:.0f}; matched from recombination on 1/{g[0]/g[2]:.0f}')

print('3. A hidden direction (five dimensions, everything the same along it), weak fields')
eta = sp.diag(-1, 1, 1, 1, 1)
def h(T): return T-eta*sum(eta[i, i]*T[i, i] for i in range(5))/3
rest, light = sp.zeros(5), sp.zeros(5); rest[0, 0] = 1; light[0, 0] = light[4, 4] = 1; light[0, 4] = light[4, 0] = -1
r, l, k = h(rest), h(light), sp.Matrix([1, 0, 0, 0, 1])
print(f'   ordinary matter bends light by {(r[0, 0]+r[1, 1])/(2*r[0, 0])} of what Einstein gives for its pull; light along the hidden direction by {(l[0, 0]+l[1, 1])/(2*l[0, 0])}; one such stream pulls on another with {(k.T*l*k)[0]}')

print('4. Sizes')
H0 = 67.4e3/Mpc
for n, a0 in FOOT:
    print(f'   {n}: warmth of empty space, 2 c H = {2*cH:.3e} = {2*cH/a0:.1f} a0; a free ruler with dark energy as the cost, sqrt(24 pi G rho) c = 3 c H = {3*cH:.3e} = {3*cH/a0:.1f} a0 (a cost that fits: 1/{(3*cH/a0)**2:.0f} of dark energy); Verlinde, c H0/6 with 67.4 km/s/Mpc = {c*H0/6/a0:.2f} a0')
    print(f'      dark energy\'s own three pressures added up, against gravity\'s own g^2/(8 pi G): {24*math.pi*crho**2/a0**2:.0f} times at g = a0, {24*math.pi*crho**2/(.1*a0)**2:.0f} times at a0/10')

print('5. Selection: ordinary matter 1e11 Msun with a halo; fluid inside r per ordinary matter, and how closely the push of all of it and its weight must agree. There is 5.41 of it per ordinary matter, so 54 per ordinary matter in galaxies IF a tenth of that is in galaxies')
for n, a0, end in (FOOT[0]+(.155,), FOOT[1]+(.141,)):
    for d, name in ((end, 'where the halo on record ends'), (.5, 'if the law went on')):
        gN = G*1e11*Msun/(d*Mpc)**2; pull = (gN+math.sqrt(gN*gN+4*gN*a0))/2; print(f'   {n}, r = {d} Mpc, {name}: {pull/gN-1:.1f} = {(pull/gN-1)/54.1:.2f} of all; agree to {gN/pull*100:.1f} per cent')

print("6. The halo's pressures added up, gravity's own counted, on the push curve on record: Q = a0 max(D0, g/(a0+g)) + eps g with D0 = 0.0741 and eps = 0.003, and without both; as a share of gravity's own g^2/2")
def added(x, D0, eps):
    xt = D0/(1-D0); F = lambda z: z-math.log1p(z); I = (D0*x if x <= xt else D0*xt+F(x)-F(xt))+eps*x*x/2
    return (3*I-x*(max(D0, x/(1+x))+eps*x)-x*x/2)/(x*x/2)
for x in (10, 3, 1, .5, .3, .2, .16, .0801, .01): print(f'   g = {x:.3g} a0: ' + (f'{added(x, .0741, .003):+.3f}' if x > .0741/(1-.0741) else 'the push lets go') + f'   without threshold and eps {added(x, 0., 0.):+.5f}')
lo, hi = .08, 1.
for _ in range(60): mid = (lo+hi)/2; lo, hi = (mid, hi) if added(mid, .0741, .003) > 0 else (lo, mid)
print(f'   it passes through nothing at {lo:.2f} a0, once. Below the threshold pull, 0.08 a0, the push lets go. The law all the same, g_N = g^2/(a0+g), is kept but for eps (a0+g)/g: {.003*1.08/.08*100:.1f} per cent at 0.08 a0, {.003*1.36/.36*100:.1f} at 0.36 a0')
print(f"   it is measured against g^2/(8 pi G), which itself is v^2/(2 c^2) of the halo's weight: {(2e5/c)**2/2:.1e} at 200 km/s")

print('7. How closely push and weight must agree = the stars\' share of the pull, on the curve on record')
for y in (1e-3, 1e-2, .1, 1): x = (y+math.sqrt(y*y+4*y))/2; print(f'   ordinary matter pulls with {y:g} a0: share {y/x*100:.1f} per cent')
