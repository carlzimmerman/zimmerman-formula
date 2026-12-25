"""The deciding steps of the strongest chains, worked out again apart from the workers' programs. Usage: python3 -B checks.py"""
from math import pi, sqrt, log, log1p, sin, cos, exp, atanh, isclose

def integral(f, a, b, n=20000):
    h = (b - a) / n
    return h / 3 * (f(a) + f(b) + 4 * sum(f(a + (2 * i + 1) * h) for i in range(n // 2)) + 2 * sum(f(a + 2 * i * h) for i in range(1, n // 2)))

def root(f, a, b):
    fa = f(a)
    for _ in range(200):
        m = (a + b) / 2
        if (f(m) > 0) == (fa > 0): a = m
        else: b = m
    return (a + b) / 2

W = lambda D: -log1p(-D) - D            # push energy in units a0^2/(4 pi G)
E = lambda D: D / (1 - D)
loads = [i / 1000 for i in range(1, 1000)]
Q = sqrt(8 * pi / 3)
failed = []

def say(name, good, text):
    if not good: failed.append(name)
    print(('stands  ' if good else 'FAILS   ') + name + ': ' + text)

# ELAST-074: fibres of all ages, spread as 3 u^-4 du, so with s = 1/u as 3 s^2 ds; pull per fibre x/(1+x) = 1 - s, length u = 1/s
pull = integral(lambda s: 3 * s**2 * (1 - s), 0, 1)
tension = integral(lambda s: 3 * s * (1 - s), 0, 1) / 3
say('ELAST-074 new fibres for new space', isclose(pull, 1/4, rel_tol=1e-9) and isclose(tension, 1/6, rel_tol=1e-9),
    f'mean pull {pull:.6f} (1/4), tension {tension:.6f} (1/6), kappa {sqrt(4*pi/tension):.3f} = sqrt(24 pi)')

# FLUID-035: marginal ball. A = -GM/r^2 + a0 D^2/(1-D) + H^2 r, D = k/r^2, edge load 1/2, so E = 1 there; R = a0 = 1
k, h = 0.5, 1e-5
push = lambda r: (k / r**2)**2 / (1 - k / r**2)
def slope_at_rest(H2):
    GM = push(1.0) + H2
    A = lambda r: -GM / r**2 + push(r) + H2 * r
    return (A(1 + h) - A(1 - h)) / (2 * h)
H2 = root(slope_at_rest, 1e-6, 10)
GM = push(1.0) + H2
share = (H2 / (8 * pi / 3)) / (GM / (4 * pi / 3))
say('FLUID-035 marginal ball', isclose(3 * H2, 2, rel_tol=1e-4) and isclose(share, 2/7, rel_tol=1e-4),
    f'3 H^2 R/(2 a0 E^2) = {3*H2/2:.6f}; vacuum over mean density {share:.6f} (2/7 = {2/7:.6f}); the size stays free')

# SELF-039: lowest bulge (l = 2) of an even ball: surface pull goes as rho - 2 rho_DE, the bulge's own pull as 3 rho/(2 l + 1)
x = root(lambda x: (1 - 2 * x) - 3 / 5, 0, 1)
say('SELF-039 a ball loses its round shape', isclose(x, 0.2, rel_tol=1e-9), f'at rho_DE/rho = {x:.4f}; the size stays free')

# Ripples of the push, averaged over all directions (QINF and GRAV rows): pressure (-W + 2 (E P - W))/3
ratio = [(2 * E(d) * d - 3 * W(d)) / 3 / W(d) for d in loads]
say('ripples of the push are no vacuum', min(ratio) > 1/3 - 1e-9, f'mean pressure over energy is {min(ratio):.4f} or more at every load; a vacuum has -1')

# GAUGE-030: product space with one flat direction asks rho_DE c^2 = E P - W
say('GAUGE-030 flat product space', all(isclose(E(d) * d - W(d), E(d) - log1p(E(d)), rel_tol=1e-9) for d in loads[50:]),
    f'E P - W = E - ln(1+E) at every load; at E = 1 kappa {sqrt(4*pi/(1-log(2))):.3f}, at another field another')

# OWN-003: weight of the push field round a point mass, E^2/(1+E) = 1/r^2 in units of sqrt(G M/a0)
def weight(D_edge):
    e = E(D_edge)
    r_edge = sqrt((1 + e) / e**2)
    field = lambda r: (1 / r**2 + sqrt(1 / r**4 + 4 / r**2)) / 2
    whole = integral(lambda r: 3 * r**2 * (field(r) - log1p(field(r))), 1e-6, r_edge) / r_edge**3
    closed = e - log1p(e) + e**3 * (1 + e)**-1.5 * (sqrt(1 + e) / e + atanh(1 / sqrt(1 + e)))
    return whole, closed
a, b = weight(0.07)
say('OWN-003 the push weighs twice its dual energy', isclose(a, b, rel_tol=1e-3), f'mean by integral {a:.5f}, closed form {b:.5f}; at load 0.5 at the edge it is {weight(0.5)[1]:.3f}: it hangs on the edge')

# OWN-079: a still hollow shell needs D^2/2 - W(D) of zero or more
say('OWN-079 hollow calm shell', all(d * d / 2 - W(d) < 0 for d in loads), 'D^2/2 - W is below zero at every load, so no shell stands still')

# QMAT-086: 3/(2 q^2) = E - ln(1 + E) with E = 1/(2 q - 1)
f = lambda q: 1.5 / q**2 - (1 / (2*q - 1) - log1p(1 / (2*q - 1)))
q = root(f, 0.501, 5)
turns = sum((f(0.501 + 0.001*i) > 0) != (f(0.502 + 0.001*i) > 0) for i in range(5000))
say('QMAT-086 step at the edge', isclose(q, 0.57655, rel_tol=1e-4) and turns == 1, f'q = {q:.5f}, one solution, kappa {q*Q:.3f}')

# SELF-048: the two ends of the ladder of bound objects meet at y = Lambda R^2 = 1
y = root(lambda y: 2/9 - y/3 + 2/9 * sqrt(1 + 3*y) - y/3, 0.01, 5)
say('SELF-048 ladder of bound objects', isclose(y, 1, rel_tol=1e-9), f'y = {y:.6f}, kappa {sqrt(8*pi/9):.3f}')

# GLOBAL-011: round wall in de Sitter space (r in c/H) whose mean bending K is held fixed, moved a little
def K(R, speed, accel):
    s = sqrt(1 - R*R + speed*speed)
    return (accel - R) / s + 2 * s / R
good = True
for r in (0.1, 0.3, 0.5, 0.8, 0.95):
    dr = (K(r + h, 0, 0) - K(r - h, 0, 0)) / (2 * h)
    da = (K(r, 0, h) - K(r, 0, -h)) / (2 * h)
    good = good and isclose(-dr / da, (2 - r*r) / (r*r * (1 - r*r)), rel_tol=1e-3)
say('GLOBAL-011 box with a wall', good, 'rate^2 = (2 - r^2)/(r^2 (1 - r^2)) > 0: the wall runs away wherever it stands')

# GEOM-076: clock N = sin/cos^(1/3) on flat sheets; pull (3/2) d ln N/d angle at 45 degrees
N = lambda t: sin(t) / cos(t)**(1/3)
p = 1.5 * (log(N(pi/4 + 1e-6)) - log(N(pi/4 - 1e-6))) / 2e-6
say('GEOM-076 stopping bubble', isclose(p, 2, rel_tol=1e-6), f'pull {p:.6f} c H_L on flat sheets')

# MATH-035: Z(b) = (sinh 2b)^(faces/2) x Z(b'), so at the point that is its own dual the two mean faces add up to the slope of ln sinh(2b)/2 there
b0 = 0.5 * log(1 + sqrt(2))
dual = -0.5 * log((exp(2*b0) - 1) / (exp(2*b0) + 1))
c = lambda b: 0.5 * log((exp(2*b) - exp(-2*b)) / 2)
s = (c(b0 + 1e-5) - c(b0 - 1e-5)) / 2e-5
say('MATH-035 lattice equal to its dual', isclose(dual, b0) and isclose(s / 2, 1/sqrt(2), rel_tol=1e-6), f'mean face {s/2:.5f} = 1/sqrt 2; a constant per face would leave the dual point where it is')

# OPT-049: S = k^2 exp(-k^2) is never negative; where does its correlation change sign?
corr = lambda r: integral(lambda q: q**4 * exp(-q*q) * sin(q*r) / (q*r), 1e-9, 9, 4000)
r0 = root(corr, 1, 4)
say('OPT-049 sign rules', isclose(r0, sqrt(6), rel_tol=1e-6), f'once, at {r0:.5f} = sqrt 6, while the spectrum never does: the product of the two radii is zero')

# FLUID-071: spacing of flat layers under the slope F of the push and the vacuum, in units of H_L; it reaches zero only if the start is faster than sqrt(1 + 2 F)
crosses = lambda F, start: start > sqrt(1 + 2 * F)
say('FLUID-071 smooth for ever', not any(crosses(F, 1.0) for F in (0, 1e-9, 1e-3, 1)) and crosses(0, 1.01), 'the start at the edge of the theorem never crosses, for any push from zero up')

# PART-074: heaviest body with pressure = energy - 2 V, G = c = V = 1
def body(p):
    r, m, dr = 1e-6, 0.0, 1e-4
    d = lambda r, m, p: (4*pi*r*r*(p + 2), -(2*p + 2) * (m + 4*pi*r**3*p) / (r * (r - 2*m)))
    while True:
        a = d(r, m, p)
        b = d(r + dr/2, m + dr/2*a[0], p + dr/2*a[1])
        if p + dr*b[1] <= 0: return m, r
        r, m, p = r + dr, m + dr*b[0], p + dr*b[1]
lo, hi = 0.5, 6.0                                                        # the mass has one top in between: close in on it
for _ in range(30):
    a, b = lo + 0.382 * (hi - lo), lo + 0.618 * (hi - lo)
    if body(a)[0] < body(b)[0]: lo = a
    else: hi = b
M, R = body((lo + hi) / 2)
g = M / R**2 / sqrt(1 - 2*M/R)
say('PART-074 stiff body', abs(M/R - 0.354) < 0.002 and abs(g - 3.858) < 0.03, f'GM/(R c^2) = {M/R:.3f}, pull at the surface {g:.2f} c sqrt(G V)')

# OPT-062: the large root
n = root(lambda n: n - log(n)**2 / (pi*pi/8 - 1), 20, 500)
say('OPT-062 search time', isclose(n, 84.0101, rel_tol=1e-4), f'n = {n:.3f}, kappa {n*Q:.0f}')

print('The four first readings in the window, canonical / alt:', ', '.join(f'{v:.3f} / {v/1.21:.3f}' for v in
      (Q / (2*pi*(6*0.77974/pi)**(2/3)), sqrt(4*pi/64), sqrt(3/(2*pi)), Q / (2*pi*0.586))))
print(len(failed), 'of the steps fail', failed or '')
print('Adopts nothing. kappa = 1/2 FITTED; not theory closed.')
