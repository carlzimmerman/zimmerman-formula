# GEOM-006: the deep law's cubic energy c^6/(12 pi G a0) Int |grad u|^3 (u = Phi/c^2) against rho_DE c^2 V x ln< e^(u - mean u) >.
# Critical coupling: c^6/(12 pi G a0) = C rho_DE c^2 V, C the sharp constant. Units c = H_L = 1 below; q = a0/(c H_L), kappa = q sqrt(8 pi/3).
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
pi = np.pi; F = np.sqrt(8 * pi / 3); ALT = np.sqrt(.685)
print("1. Sharp constant C in ln<e^(u-mean)> <= C Int|grad u|^3 + const")
way1 = 4 / (27 * (3 * np.sqrt(4 * pi))**2)                                 # from Moser-Trudinger, alpha = 3 sqrt(4 pi), by Young's inequality
r = minimize_scalar(lambda p: -(p - 3) / (4 * pi * p**3), bounds=(3, 9), method="bounded")   # from a peak u = p ln(1/r): cost 4 pi p^3, gain p - 3 per unit of ln(1/size)
print(f"   from alpha = 3 sqrt(4 pi): {way1:.7f};  from a sharp peak, best steepness p = {r.x:.3f}: {-r.fun:.7f};  1/(243 pi) = {1/(243*pi):.7f}")
print("   a peak sitting on a free border fills half the angle: twice that, 2/(243 pi)")
print("2. kappa at the critical coupling, q = 54 pi/(k v p^3): k = 1 fixed or no border, 2 free border; v = V H^3/c^3; p: the vacuum's weight goes as exp(p Phi/c^2)")
def q_formula(k, v, p): return 54 * pi / (k * v * p**3)
def q_units(k, v, p):                                                       # second way: SI numbers put into the two energies
    c, G, H = 2.99792458e8, 6.6743e-11, 1.807e-18; rho = 3 * H**2 / (8 * pi * G); L = c / H
    return c**6 / p**3 / (12 * pi * G * (k / (243 * pi)) * rho * c**2 * v * L**3) / (c * H)
print("   region                                        " + "".join(f"    p={p}: canon/alt " for p in (1, 2, 3, 4)))
for name, k, v in (("half three-sphere, free border", 2, pi**2), ("whole three-sphere", 1, 2 * pi**2), ("half three-sphere, fixed at the horizon", 1, pi**2), ("volume weighted by the clock 4pi/3, free", 2, 4 * pi / 3), ("volume weighted by the clock 4pi/3, fixed", 1, 4 * pi / 3)):
    s = ""
    for p in (1, 2, 3, 4):
        a, b = q_formula(k, v, p), q_units(k, v, p); assert abs(a / b - 1) < 1e-9
        s += f"{a*F:9.3f}/{a*F*ALT:7.3f} "
    print(f"   {name:44s} {s}")
print("3. Is even, empty space the neutral state at the critical coupling?  u = e cos(chi) on the half three-sphere, free border")
def J(e, how):
    f = lambda x: np.sin(x)**2
    if how == "quad": I = lambda g: quad(g, 0, pi / 2, epsabs=1e-13, epsrel=1e-12)[0]
    else:
        x, w = np.polynomial.legendre.leggauss(80); x = (x + 1) * pi / 4; w = w * pi / 4; I = lambda g: np.sum(w * g(x))
    V = I(f); m = I(lambda x: f(x) * np.cos(x)) / V
    return 2 / (243 * pi) * 4 * pi * abs(e)**3 * I(lambda x: np.sin(x)**3 * f(x)) - np.log(I(lambda x: f(x) * np.exp(e * (np.cos(x) - m))) / V)
for e in (.1, .5, 1, 2, 3, 5): print(f"   e = {e:3}: energy {J(e,'quad'):+.5f}, second way {J(e,'gauss'):+.5f}   (even space = 0)")
b = minimize_scalar(lambda e: J(e, 'gauss'), bounds=(.1, 9), method="bounded"); print(f"   lowest in this family at e = {b.x:.2f}, energy {b.fun:+.4f}")
print("4. With the whole law (cubic at weak, quadratic at strong pull) and q = 0.173 (kappa = 1/2), flat ball of radius c/H, peak u = 4.5 ln(1/r) cut at size d")
q = .5 / F; p = 4.5; v = 4 * pi / 3
full = lambda x: x * x / 2 - x + np.log1p(x); deep = lambda x: x**3 / 3
def total(W, l, how):                                                       # t = ln(1/r), energies in a0^2/(4 pi G) x (c/H)^3
    g = lambda t: 4 * pi * np.exp(-3 * t) * W(p * np.exp(t) / q)
    if how == "quad": cost = quad(g, 0, l, limit=400)[0]
    else: t = np.linspace(0, l, 200001); y = g(t); cost = (t[1] - t[0]) * (y.sum() - (y[0] + y[-1]) / 2)
    mean = p * (1 - np.exp(-3 * l)) / 3
    lnavg = np.log(3 * (np.exp((p - 3) * l) - 1) / (p - 3) + np.exp((p - 3) * l))
    return cost - 1.5 * v / q**2 * (lnavg - mean)
for l in (5, 20, 40, 80): print(f"   ln(1/d) = {l:3d}: cubic alone {total(deep,l,'quad'):+.3e} ({total(deep,l,'sum'):+.3e}), whole law {total(full,l,'quad'):+.3e} ({total(full,l,'sum'):+.3e})")
print("   cubic alone: rises without end (safe).  whole law: falls without end, so no coupling is critical.")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
