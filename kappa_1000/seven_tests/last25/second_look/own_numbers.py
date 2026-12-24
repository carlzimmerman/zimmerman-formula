"""A separate working of the deciding steps, written before any worker's page was seen.
U = a0^2/(4 pi G). kappa = sqrt(4 pi/s), s = vacuum energy in U; kappa = q sqrt(8 pi/3), a0 = q c H_L. Second number: alt (/1.21)."""
from math import pi, sqrt, log, exp
from scipy.optimize import brentq
ks = lambda s: sqrt(4*pi/s)
kq = lambda q: q*sqrt(8*pi/3)
def show(t, k): print(f"  {t}: {k:.3g} / {k/1.21:.3g}")

print("OWN-002  sideways pressure not above energy: s = (E + E/(1+E) - 2 ln(1+E))/2, E the largest pull over a0")
f = lambda E: (E + E/(1+E) - 2*log(1+E))/2
for E in (1, 10, 50, 100, 1000): show(f"E = {E}, s = {f(E):.4g}, kappa at most", ks(f(E)))
print(f"  s = 50.3 (kappa 1/2) asks for E = {brentq(lambda E: f(E)-16*pi, 1, 1e4):.1f}; every other E gives another kappa")

print("GEOM-041  other slices exist from trace K = 2 sqrt2 H_L up, flat slicing has 3 H_L")
show("leftover of the traces, 3 - 2 sqrt2", kq(3-2*sqrt(2)))
show("leftover of the squares over 9, 1/9", kq(1/9))
show("leftover per direction, 1 - sqrt(8/9)", kq(1-sqrt(8/9)))
show("root of the leftover, 1/3", kq(1/3))
# the slice line x sphere has curvatures (1/t, t, t) H_L; trace 3 at t = 1 or t = 1/2
t = 0.5; K2 = 1/t**2 + 2*t*t
print(f"  slice with trace 3 that is not round: t = {t}, K_ij K^ij = {K2}; constant trace asks N'' = (K^2 - 3) N, pull = {sqrt(K2-3):.4f} c H_L")
show("the calculation the row asks for", kq(sqrt(K2-3)))

print("GLOBAL-061  small waves on calm charge at rest: gravity +4 pi G rho, push -4 pi G rho E'(D); neither has k^2 in it")
print("  so the eigenvalue 8 never enters; at small load E'(0) = 1 and every wave is marginal for every a0 and every rho_DE")
print(f"  if a pressure is put in instead: c_s^2 = 1/8 (Newton) in the static world, no a0 in it")

print("SELF-039  uniform ball with vacuum pull, l = 2 mode: (1/3)(1 - x) - 1/5 = 0, x = 2 rho_DE/rho")
x = brentq(lambda x: (1-x)/3 - 1/5, 0, 1)
print(f"  x = {x:.3f}, so rho = {2/x:.2f} rho_DE: a non-round mode does exist")
show("size c^2/a0, plain surface pull = a0", sqrt(4*pi/3*2/x))
show("size c^2/a0, net surface pull = a0", sqrt(4*pi/3*2/x*(1-x)))

print("SELF-086  neighbours in a random net")
n = 2 + 48*pi**2/35
print(f"  mean number of neighbours 2 + 48 pi^2/35 = {n:.3f}")
show("a0^2/G over rho c^2 = n", sqrt(n)); show("one unit over rho c^2 = n", sqrt(4*pi*n)); show("upside down, one unit", sqrt(4*pi/n)); show("upside down, a0^2/G", 1/sqrt(n))

print("SELF-023  settling time c/a0 = m free-fall times")
for m in (5, 10, 30):
    show(f"m = {m}, free fall 1/sqrt(G rho)", 1/m); show(f"m = {m}, free fall sqrt(3 pi/(32 G rho))", 1/(m*sqrt(3*pi/32)))

print("ELAST-009  Greenhill: weight x L^3 = 7.837 x stiffness, stiffness rho c^2 A^2/(4 pi), weight rho A g, L = c/H_L")
for a in (0.01, 0.1, 1, pi): show(f"cross-section A = {a} L^2", kq(7.8373*a/(4*pi)))

print("OWN-088  second load E = c/w_b = 333, slope 0.003")
E, eps = 299792.458/900, 0.003
s1 = log(1+E)-E/(1+E); s2 = s1 + eps*E*E/2
show(f"law part only, s = {s1:.3g}", ks(s1)); show(f"with the slope's own energy, s = {s2:.4g}", ks(s2))

print("MATH-019  closed tube: no charge at all (flux without ends). If flux is read as its mass: L (W + V) = P c^2, sideways E - ln(1+E) = s")
for s in (5, 50.27, 150):
    E = brentq(lambda E: E-log(1+E)-s, 1e-6, 1e4); w = log(1+E)-E/(1+E); L = (E/(1+E))/(w+s)
    print(f"  s = {s}: E = {E:.1f}, length {L:.4f} c^2/a0, width {L/16.37:.5f}: a tube exists for every s")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
