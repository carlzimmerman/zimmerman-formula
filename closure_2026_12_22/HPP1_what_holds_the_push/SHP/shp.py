"""SHP: form B's shape from the smallest gapped pieces with random 1/r^3 neighbours. numpy only."""
import math, os, sys, itertools
import numpy as np
MUT = os.environ.get('SHP_MUTATE') == '1'; bad = 0; rng = np.random.default_rng(5)
def ok(name, c, note=''):
    global bad; bad += (not c); print(('  PASS  ' if c else '  FAIL  ') + name + (': ' + note if note else ''))
print('1. the smallest piece')
s0, sx, sy, sz = np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1])
G = [np.kron(sx, s) for s in (sx, sy, sz)] + [np.kron(sz, s0), np.kron(sy, s0)]        # three for the pull, two for the gap
anti = all(np.allclose(a@b + b@a, 2*np.eye(4)*(i == j)) for i, a in enumerate(G) for j, b in enumerate(G)); ok('five 4 x 4 matrices exclude each other', anti)
def room(M):                                                              # how many matrices exclude all of M: solve M X + X M = 0
    n = len(M[0]); A = np.vstack([np.kron(m, np.eye(n)) + np.kron(np.eye(n), m.T) for m in M]); return n*n - np.linalg.matrix_rank(A, 1e-9)
ok('there is no sixth', room(G) == 0); ok('beside the pull there is room for the gap', room(G[:3]) >= 2, f'{room(G[:3])} matrices exclude all three pull matrices')
ok('two states: no room for a gap', room([sx, sy, sz]) == 0)
g, D = np.array([.3, -.5, .2]), np.array([.7, .4]); ev = np.linalg.eigvalsh(sum(c*m for c, m in zip([*g, *D], G)))
ok('energy is sqrt(X^2 + D^2), twice up and twice down', np.allclose(ev, np.array([-1, -1, 1, 1])*math.sqrt(g@g + D@D)))
print('2. gaps from random neighbours, A = n = 1')
w = 4*math.pi/3 * (1.3 if MUT else 1)
def gaps(N, R, phase):
    m = 4*math.pi/3*R**3; out = np.zeros(N, complex)
    for i in range(N):
        k = rng.poisson(m); r3 = R**3*rng.random(k); out[i] = np.sum(phase(k)/r3)
    return np.abs(out)
F = lambda x: 1 - w/np.sqrt(w*w + x*x)                                     # share of pieces with a gap below x
for name, ph in (('free phase', lambda k: np.exp(2j*math.pi*rng.random(k))), ('strength also random, 0 to 2', lambda k: 2*rng.random(k)*np.exp(2j*math.pi*rng.random(k)))):
    d = np.sort(gaps(20000, 4.5, ph)); ks = np.max(np.abs(np.arange(len(d))/len(d) - F(d))); ok(f'spread D w/(w^2 + D^2)^(3/2), {name}', ks < 0.0136, f'largest gap between the two curves {ks:.4f} (1 per cent chance line 0.0115, wide line 0.0136)')
print('3. the mean answer')
def mean(X):                                                              # u = D^2 = tan^2; exact antiderivative used only in Lean
    t = (np.arange(200000) + .5)/200000*math.pi/2; D = np.tan(t); return float(np.sum(X/np.sqrt(X*X + D*D)*D/(1 + D*D)**1.5*(1 + D*D))*math.pi/2/200000)
ok('X/(1 + X)', all(abs(mean(X)/(X/(1 + X)) - 1) < 1e-4 for X in (.01, .1, 1., 10.)))
print('4, 5. the law b = g - e g w/(w + g), and how near to the edge it must be')
b = lambda y, e: y - e*y/(1 + y)
gB = lambda b_: b_/2 + math.sqrt(b_*b_/4 + b_)
def solve(b_, e):
    lo, hi = 0., 1e3
    for _ in range(200): m = (lo + hi)/2; lo, hi = (m, hi) if b(m, e) < b_ else (lo, m)
    return lo
for e in (.9, .99, .999):
    x = 1.
    while x > 1e-9 and abs(solve(x, e)/gB(x) - 1) < .05: x /= 1.02
    print(f'    e = {e}: total pull 5 per cent off form B below b = {x:.2g} a0; weakest pulls: Newton with G {1/(1 - e):.0f} times larger')
print('    e above 1: the medium leans by itself, with a pull of (e - 1) w')
print('6. gravity itself, neighbours all leaning along the pull, their sideways pull as the gap')
u = 2*rng.random(400000) - 1; A = np.mean(3*np.abs(u)*np.sqrt(1 - u*u)); ok('mean sideways strength A = G d^2', abs(A - 1) < .005, f'{A:.4f}; so e = 3')
print(f"\n{'ALL PASS' if not bad else str(bad) + ' FAILED'}"); sys.exit(1 if bad else 0)
