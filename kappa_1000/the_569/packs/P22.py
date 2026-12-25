"""Pack P22: numbers for T529, T531, T539, T549, T550. Standard library only, one thread."""
import cmath, math
ln, sq = math.log, math.sqrt
W  = lambda D: -ln(1 - D) - D            # push energy, unit a0^2/(4 pi G)
Ws = lambda E: E - ln(1 + E)             # its dual
kap = lambda s: sq(4 * math.pi / s)

def simpson(f, a, b, n=2000):
    h = (b - a) / n
    return h / 3 * (f(a) + f(b) + 4 * sum(f(a + (2*i+1)*h) for i in range(n//2)) + 2 * sum(f(a + 2*i*h) for i in range(1, n//2)))

def bisect(f, a, b, n=80):
    fa = f(a)
    for _ in range(n):
        m = (a + b) / 2; fm = f(m)
        if fa * fm <= 0: b = m
        else: a, fa = m, fm
    return (a + b) / 2

print('T529  mean of W* inside the edge, point mass, law E^2/(1+E) = (r_M/r)^2; the mass drops out')
def s529(E):
    return Ws(E) + E**3 / (1+E)**1.5 * (sq(1+E)/E + math.atanh(1/sq(1+E)))
def s529_num(E0):   # direct integral, u = 1/E from 0 to 1/E0
    r3 = lambda E: ((1+E)**.5 / E)**3
    def f(v):       # u = v^2 smooths the centre
        if v == 0: return 0.0
        E = 1 / v**2
        dr3 = r3(E) * (1.5/(1+E) - 3/E)          # d r^3 / dE
        return Ws(E) * dr3 * (-2 / v**3)
    return simpson(f, 0, 1/sq(E0), 20000) / r3(E0)
for D in (0.07, 0.3, 0.5):
    E = D/(1-D); print('  D0 %.2f  s closed %.6f  s direct %.6f  kappa %.4f' % (D, s529(E), s529_num(E), kap(s529(E))))

print('T531  lowest real level of k p^2 + i (t - sin t)')
def mis(lam, k, T=30.0, n=6000):
    V = lambda t: (1j*(t - math.sin(t)) - lam) / k
    y = -cmath.sqrt(V(T)); h = -T/n; t = T
    g = lambda t, y: V(t) - y*y
    for _ in range(n):
        k1 = g(t, y); k2 = g(t+h/2, y+h/2*k1); k3 = g(t+h/2, y+h/2*k2); k4 = g(t+h, y+h*k3)
        y += h/6*(k1 + 2*k2 + 2*k3 + k4); t += h
    return y.real                                 # zero for a level (reflection plus conjugation)
for k in (0.01, 0.1, 0.3, 1.0, 3.0, 10.0):
    guess = 1.15627 * (k**3 / 36) ** .2
    grid = [guess * (0.3 + 0.1*i) for i in range(60)]
    prev = mis(grid[0], k, n=3000); root = None
    for a, b in zip(grid, grid[1:]):
        now = mis(b, k, n=3000)
        if prev * now < 0 and abs(prev) + abs(now) < 50 / sq(k):
            root = bisect(lambda l: mis(l, k), a, b, 25); break
        prev = now
    print('  k %.3f  cubic estimate %.5f ' % (k, guess), 'level %.5f' % root if root else 'no real level below %.2f' % grid[-1])

print('T550  triple horizon with charge equal to mass, field energy outside and vacuum inside counted')
def J(D):           # integral of t^2 w(D/t^2), t from 1 to infinity; t = 1/u
    return simpson(lambda u: W(D*u*u) / u**4 if u > 1e-2 else D*D/2 + D**3*u*u/3, 0, 1)
def triple(E, field=True):
    r2 = (1+E) / E**2                             # 2 (a0 r / c^2)^2
    return sq(2/(1+E)) - (r2*J(E/(1+E)) if field else 0) + r2*Ws(E)/3 - 1
for f in (True, False):
    print('  field energy', f, [(E, round(triple(E, f), 5)) for E in (.05, .2, .38, .5, 1, 2, 5)])
E = bisect(triple, .05, 2); print('  root E %.6f  s %.6f  kappa %.6f  a0 r/c^2 %.4f' % (E, Ws(E), kap(Ws(E)), sq((1+E)/2)/E))
E = bisect(lambda e: triple(e, False), .05, 50); print('  without field energy outside: root E %.6f  s %.6f  kappa %.6f' % (E, Ws(E), kap(Ws(E))))

print('T539  only two horizons meeting, charge equal to mass: a whole range of V has solutions, largest V at the triple point of T550, never a load near 1')
# with R = 2 (a0 r)^2: R (w + v) = 1 and 1 = 2 a0 D r - R J + R v/3
def two(D, sol):
    f = lambda R: 1 - sq(2*R)*D + R*J(D) - (1 - R*W(D))/3
    Rm = 1 / W(D); g = [Rm*i/400 for i in range(1, 401)]; v = [f(R) for R in g]
    for a, b, p, q in zip(g, g[1:], v, v[1:]):
        if p*q < 0: R = bisect(f, a, b, 50); sol.append((round(R, 4), round(1/R - W(D), 5)))
    return sol
for D in (.05, .1, .2, .25, .27, .28, .3, .305, .31, .32, .35, .5, .9, .99): print('  D %.3f  (R, V in a0^2/(4 pi G))' % D, two(D, []))
print('T549  flux held at a threshold load x: energy with W counted from the threshold +x^2/(1-x), with W depending on load alone -W*')
for x in (.07, .3): print('  x %.2f  %+.5f  %+.5f' % (x, x*x/(1-x), -Ws(x/(1-x))))
