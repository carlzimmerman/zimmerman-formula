"""SHP, after the review: point pieces feel the local pull; other smallest pieces; the edge number in the plan's units. numpy only."""
import math, sys
import numpy as np
bad = 0
def ok(n, c, t=''):
    global bad; bad += (not c); print(('  PASS  ' if c else '  FAIL  ') + n + (': ' + t if t else ''))
gB = lambda b, a: b/2 + np.sqrt(b*b/4 + a*b)
print('1. local pull x = g - (4 pi G/3) P, strength 4 pi G n q d = e w, w = 1')
x = np.logspace(-6, 4, 4001); law = lambda e: (x + e*x/(3*(1 + x)), x - 2*e*x/(3*(1 + x)))              # g, b
g, b = law(1.5); ok('e = 3/2 is the edge: b = x^2/(x + w)', np.allclose(b, x*x/(1 + x), rtol=1e-9))
weak, strong = (g*g/b)[0], (g - b)[-1]; ok('a0 read at weak pulls is 1.5 times a0 read at strong pulls', abs(weak/strong - 1.5) < 1e-3, f'{weak:.4f} and {strong:.4f}')
m = (b > 1e-3*strong) & (b < 30*strong); best = min((np.max(np.abs(np.log10(g[m]/gB(b[m], a)))), a) for a in np.linspace(1.3, 2.5, 1201)); print(f'  form B with the best single a0 ({best[1]:.3f} w): total pull off by at most {best[0]:.3f} dex for b = 0.001 to 30 a0')
g, b = law(1.0); print(f'  at e = 1 with the local pull the weakest pulls are Newton with G {(g/b)[0]:.1f} times larger, not form B')
print('2. other pieces with one or three gap parts, same single-piece answer X/sqrt(X^2 + D^2), Cauchy spreads')
def mean(X, k):
    u = (np.arange(1000000) + .5)/1000000*math.pi/2; D = np.tan(u); p = {1: 2/math.pi/(1 + D*D), 2: D/(1 + D*D)**1.5, 3: 4/math.pi*D*D/(1 + D*D)**2}[k]; return float(np.sum(X/np.sqrt(X*X + D*D)*p*(1 + D*D))*math.pi/2/1000000)
for k in (1, 2, 3):
    A = [mean(X, k)/X for X in (.01, .02, .04)]; print(f'  {k} part(s): lean/pull at 0.01, 0.02, 0.04: ' + ', '.join(f'{a:.4f}' for a in A))
S = [np.array([[0, 0, 0, i == 0], [0, 0, 0, i == 1], [0, 0, 0, i == 2], [i == 0, i == 1, i == 2, 0]], float) for i in range(3)]
v = np.array([.3, -.5, .2]); D = .7; ev = np.linalg.eigvalsh(sum(a*m for a, m in zip(v, S)) + D*np.diag([1., 1, 1, -1])); ok('one s and three p levels: lowest energy -sqrt(X^2 + D^2) with ONE gap part', abs(ev[0] + math.sqrt(v@v + D*D)) < 1e-12)
print("3. e below 1, pulls in the plan's a0 = 4 pi G n q d = e w")
for e in (.9, .99, .999):
    y = np.logspace(-8, 3, 200001); b = y - e*y/(1 + y); off = np.abs(y/gB(b, e) - 1) > .05; print(f'  e = {e}: 5 per cent off below b = {b[off][-1]/e:.2g} a0')
print('ALL PASS' if not bad else f'{bad} FAILED'); sys.exit(1 if bad else 0)
