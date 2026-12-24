"""The step that kills each route, worked out again without the workers' programs (their pages had been read). U = a0^2/(4 pi G), a0 = 4 pi G = c = 1 where not shown."""
import sympy as sp
from math import pi, sqrt, log, isclose
import numpy as np
r, E, D, x, L, k, y, m, eps, a, C, M, t = sp.symbols('r E D x L k y m eps a C M t', positive=True)
def say(name, ok, text): print(f"{name:12s} {'STANDS' if bool(ok) else 'DOES NOT STAND'}: {text}")
def arg(name, text): print(f"{name:12s} by argument, not computed: {text}")
Ef = lambda d: d/(1-d)
# ELAST-009: a thread with tension = energy density; and its own gravity
e, T, N, Np = sp.symbols('e T N Np', positive=True)
say('ELAST-009', sp.simplify(((e-T)*Np/N).subs(T, e)) == 0, "rest in a field asks dT/dz = (e - T) N'/N, zero for e = T: no weight")
u = sp.symbols('u', positive=True)
gain = sp.integrate((L-u)*k**2*u/24, (u, 0, L)); say('  ', sp.simplify(gain - k**2*L**3/144) == 0, f"bending raises the sum of 1/r by {gain}: gravity helps the bend")
# FLUID-010: heat crossing time over 1/H
q, l, Rc = sp.symbols('q l R_c', positive=True)
say('FLUID-010', sp.simplify((q*(q/l)).subs(l, q**2/sp.sqrt(Rc)) - sp.sqrt(Rc)) == 0, "thickness q c/H, path l: crossing time x H = sqrt(Ra_c), l gone")
# SELF-016: force on a falling shell of calm charge, flux = charge inside
gN = sp.symbols('g_N', positive=True)
say('SELF-016', sp.simplify((gN + D - Ef(D)).subs(gN, D**2/(1-D))) == 0, "stop at D^2/(1-D) = g_N/a0: the law itself, no mass flow in it")
# GLOBAL-061 and CHANCE-037: small waves on calm charge
say('GLOBAL-061', sp.diff(Ef(D), D).subs(D, 0) == 1 and sp.simplify(sp.diff(Ef(D), D) - (1-D)**-2) == 0, "push over pull of a wave = 1/(1-D)^2 along the flux: 1 at D = 0, no wavelength in it")
G, P, a0 = sp.symbols('G P a_0', positive=True)
say('CHANCE-037', sp.limit(a0*Ef(4*sp.pi*G*P/a0)/P, P, 0) == 4*sp.pi*G, "weak push = 4 pi G P, a0 cancels")
# GEOM-059: units and number
b, g = sp.symbols('beta gamma', positive=True); R = sp.sqrt(b/g)
say('GEOM-059', sp.simplify(4*sp.pi*(8*sp.pi*b)/(sp.Rational(4,3)*sp.pi*R**3) - 24*sp.pi*g**sp.Rational(3,2)/sp.sqrt(b)) == 0, "with a stiffness beta c^6/(G a0) put in, s = 24 pi gamma^1.5/sqrt(beta): beta is free")
# MATH-019: closed loop of a field that is a slope; length drops out
arg('MATH-019', "div P = 0 inside a closed tube, so no calm charge; and the way round adds a0 E L > 0 to a potential that must return")
# PART-051, PART-044: least of straight lines in n
rng = np.random.default_rng(1); s, c0 = rng.uniform(0, 3, 400), rng.uniform(0, 2, 400); n = np.linspace(0, 2, 401); low = (c0[:, None] + s[:, None]*n).min(0)
say('PART-051/044', (np.diff(low, 2) < 1e-12).all(), "least over a hidden field of (energy + n x value) always bends down in n: like attracts like")
# PART-039: charge on a flattening potential
V = sp.log(1+x); say('PART-039', all(float((x*sp.diff(V, x)-V).subs(x, v)) < 0 for v in (.01, .1, 1, 10, 100)), "pressure u V' - V < 0 for a potential that flattens (tried on ln(1+u))")
# PART-038: positive quartic term
bb, F = sp.symbols('b F', positive=True); say('PART-038', sp.simplify(sp.diff(F**2/2+bb*F**4, F) - F).is_positive, "flux F + 4 b F^3 > F for b > 0: push slower than flux; the law has push E = D/(1-D) > D")
# PART-018
f = sp.symbols('f', positive=True); say('PART-018', sp.limit(f**4*sp.log(f**2), f, 0) == 0, "no field, no mass, no energy")
# PART-053
say('PART-053', all((v - v/(1+v*log(v))) < 0 for v in (.01, .1, .5, .9)), "D = E/(1 + E ln E) exceeds E below 1, so g_N = E - D < 0")
# PART-067 / QGRAV-073
ph, V0 = sp.symbols('phidot V_0', positive=True); rho = ph**2/(2*eps**2)+V0; p = ph**2/(2*eps**2)-V0
say('QGRAV-073', sp.simplify(rho+p-ph**2/eps**2) == 0, "rho + p = phidot^2/eps^2: V drops out, zero at rest")
arg('PART-067', "same fact: the state looks like a vacuum only if rho + p = 0, and the sum rule's right side is rho + p")
# QGRAV-056
TQ, gg = sp.symbols('TrQ g_c', positive=True); Mp2 = 1/(8*sp.pi*G); xi = TQ*Mp2/(192*sp.pi**2); m2 = gg**2*xi; H2 = gg**2*xi**2/2/(3*Mp2)
say('QGRAV-056', sp.simplify(gg**2/(4*sp.pi*G*m2) - 384*sp.pi**2/TQ) == 0 and sp.simplify(m2/H2 - 1152*sp.pi**2/TQ) == 0, f"push over gravity {384*pi**2:.0f}, mass {sqrt(1152)*pi:.0f} H_L; the force itself is linear and never saturates")
# CRIT-035
sp_, ll = sp.symbols('s l', positive=True)
pr = sp.simplify(sp.diff(r**2*(1/r)*2*sp.diff(r**sp_, r), r)/r**(sp_-1)); say('CRIT-035', sp.simplify(pr - 2*sp_**2) == 0, "ripple r^s on the deep halo: 2 s^2 = l(l+1), s real; no steps")
gt = Ef(D); say('  ', sp.simplify((2*D*sp.diff(Ef(D), D) - 2*gt) - 2*Ef(D)**2) == 0, "shell moved out: force changes by -2 g^2/(a0 r): pushed back")
# OWN-002
GM, c = 6.674e-11*4.3e6*1.989e30, 2.998e8; r1 = 3.0857e16
for A in (9.36e-11, 1.131e-10): print(f"{'OWN-002':12s} 1 pc from the Milky Way's black hole E = {GM/r1**2/A:.0f}; E/(rest energy) = {GM/(2*r1*c**2):.1e}, so no floor is asked for")
# ELAST-044
hb, HL, rL = 1.0546e-34, 1.80e-18, 8*pi*6.674e-11; rho_c2 = 3*HL**2*c**2/rL
print(f"{'ELAST-044':12s} hbar H^4/c^3 over rho_DE c^2 = {hb*HL**4/c**3/rho_c2:.0e}: the waves of the horizon carry next to nothing")
# SELF-039 as energies: slightly flattened ball, a = b = R/(c/R)^(1/2)
def energy(z, xL):   # z = polar over round radius; self-gravity of a spheroid and vacuum pull, units of GM^2/R
    A2, C2 = 1/z, z*z
    f = lambda s: 1/((A2+s)*np.sqrt(C2+s)); tt = np.linspace(0, 1, 20001)[1:-1]; s = (tt/(1-tt))**2; w = 2*tt/(1-tt)**3
    I = np.sum(f(s)*w)*(tt[1]-tt[0]); return -0.3*I - xL*(2*A2+C2)/5
c2 = lambda xL: energy(1.03, xL)+energy(.97, xL)-2*energy(1, xL)
lo, hi = 0., 1.
for _ in range(40):
    mid = (lo+hi)/2; lo, hi = (mid, hi) if c2(mid) > 0 else (lo, mid)
print(f"{'SELF-039':12s} round ball stops being the least energy at rho_DE/rho = {lo:.3f} (vacuum pull (8 pi G/3) rho_DE r gives energy -x M r^2 mean, x = rho_DE/rho)")
# OWN-079, one of the hidden three
arg("OWN-079", "layers: rest asks 1/(1-D) = (1+y)^2. D is 0 at the inside and grows outward, y falls outward and is > 0 inside. At the inside 1 = (1+y)^2 fails: the inner layer falls in. So no hollow body of calm charge alone rests, and without the threshold no solid one either; at the threshold E is not fixed by D and a solid body with density like 1/r can rest.")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
