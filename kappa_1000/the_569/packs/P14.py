"""Pack P14: the small calculations behind some rows. One thread, a few seconds. Prints the same each time."""
import math, random
from math import pi, sqrt, log, exp

print("T332 melonic sum G = 1 + lam G^(D+1), at its end point")
for D in (3, 4):
    lc = D**D/(D+1)**(D+1); Gc = (D+1)/D
    K = sqrt(2*(D+1)/D**3); F = (D+1)*log((D+1)/D) - 1
    # check K and F by solving the equation close to the end point and by integration
    def G(l):
        lo, hi = 1.0, Gc
        for _ in range(200):
            m = (lo+hi)/2
            if (m-1)/m**(D+1) < l: lo = m
            else: hi = m
        return lo
    e = 1e-6; Kn = (Gc-G(lc*(1-e)))/sqrt(e)
    n = 20000; I = 0
    for i in range(n):          # integral of (G-1)/lam dlam, with G as variable
        g = 1 + (i+.5)/n*(Gc-1); I += (g-1)*(1/(g-1)-(D+1)/g)*(Gc-1)/n
    print(f"  D={D}: 1/lam_c={1/lc:.4f} Gc={Gc:.4f} K={K:.5f} (numeric {Kn:.5f}) F={F:.5f} (numeric {I:.5f}) K/F={K/F:.4f} kappa={sqrt(4*pi*K/F):.4f}")

print("T338 Jacobi identities of the deformed algebra with one charged tower of any self-coupling e")
random.seed(1)
# generators ('w',p,m,a) and ('S',q,n,b,i) with i = 0,1,2 an su(2) label
eps = {(0,1,2):1,(1,2,0):1,(2,0,1):1,(0,2,1):-1,(2,1,0):-1,(1,0,2):-1}
def br(x, y, L, e):
    out = {}
    def add(k, v):
        if v: out[k] = out.get(k, 0)+v
    if x[0] == 'w' and y[0] == 'w':
        _, p, m, a = x; _, q, n, b = y
        add(('w', p+q-2, m+n, a+b), m*(q-1)-n*(p-1)); add(('w', p+q-1, m+n, a+b), -L*(a*(q-2)-b*(p-2)))
    elif x[0] == 'w':
        _, p, m, a = x; _, q, n, b, i = y
        add(('S', p+q-2, m+n, a+b, i), m*(q-1)-n*(p-1)); add(('S', p+q-1, m+n, a+b, i), -L*(a*(q-1)-b*(p-2)))
    elif y[0] == 'w':
        for k, v in br(y, x, L, e).items(): add(k, -v)
    else:
        _, p, m, a, i = x; _, q, n, b, j = y
        for k in range(3): add(('S', p+q-1, m+n, a+b, k), e*eps.get((i, j, k), 0))
    return out
def dbl(x, y, z, L, e):
    t = {}
    for u, v, w in ((x, y, z), (y, z, x), (z, x, y)):
        for k, c in br(u, v, L, e).items():
            for k2, c2 in br(k, w, L, e).items(): t[k2] = t.get(k2, 0)+c*c2
    return max([abs(v) for v in t.values()] or [0])
def rnd(s):
    p, m, a = random.randint(1, 6), random.randint(-5, 5), random.randint(-5, 5)
    return ('w', p, m, a) if s == 'w' else ('S', p, m, a, random.randint(0, 2))
for L, e in ((0, 1), (1, 1), (1, 7), (3, -2), (2, 0)):
    print(f"  Lambda={L} e={e}: worst failure", max(dbl(*[rnd(s) for s in t], L, e) for t in ('www', 'wwS', 'wSS', 'SSS') for _ in range(500)))

print("T344 Z from D=0 to 1 with Z' = sqrt((w+v+b Z^2)), lengths in units of sqrt(A), b=B/A")
def w(D): return -math.log1p(-D)-D
for b in (0.0, 1.0, 3.0):
    for v in (0.0, 0.01, 0.5, 1.0, 3.0, 30.0):
        Z = 0.0; S = 0.0; n = 4000                # D = 1-(1-t)^2 so that the end is smooth
        f = lambda t, Z: sqrt(max(w(1-(1-t)**2)+v+b*Z*Z, 0))*2*(1-t) if t < 1 else 0.0
        h = 1/n
        for i in range(n):
            t = i*h; k1 = f(t, Z); k2 = f(t+h/2, Z+h/2*k1); k3 = f(t+h/2, Z+h/2*k2); k4 = f(t+h, Z+h*k3)
            Z += h*(k1+2*k2+2*k3+k4)/6
        print(f"  b={b} v={v}: Z(1)={Z:.4f}, finite")

print("T348 two Gaussian lumps of V = phi^2/2 - phi^2 ln phi, in d directions: E(two)-2E(one)")
def V(p): return 0.0 if p <= 0 else p*p/2-p*p*log(p)
def en(d, s, n=240, R=8.0):
    A = exp(d/2)                                # field A exp(-r^2/2): -lap phi + V'(phi) = 0
    hx = (2*R+s)/n; tot = 0
    hr = R/160 if d > 1 else 1; m = 160 if d > 1 else 1
    for i in range(n):
        x = -R-s/2+(i+.5)*hx
        g1, g2 = exp(-(x+s/2)**2/2), exp(-(x-s/2)**2/2)
        for j in range(m):
            r = (j+.5)*hr if d > 1 else 0; q = A*exp(-r*r/2)
            a, b = q*g1, q*g2
            gx = -(x+s/2)*a-(x-s/2)*b; gr = -r*(a+b)
            u = lambda a, b, gx, gr: (gx*gx+gr*gr)/2+V(a+b)
            dE = u(a, b, gx, gr)-u(a, 0, -(x+s/2)*a, -r*a)-u(0, b, -(x-s/2)*b, -r*b)
            tot += dE*hx*(2*pi*r*hr if d == 3 else 1)
    return tot
for d in (1, 3):
    print(f"  d={d}:", ", ".join(f"s={s}: {en(d, s):.4f}" for s in (1, 2, 3, 4, 5, 6)))

print("T341 fold of R x^2 = B x^3 + A (momentum term) and of R x = B x^2 + C (term falling as phi^-8)")
R = 6.0
for B in (0.5, 2.0):
    A = max(R*(i*1e-3)**2-B*(i*1e-3)**3 for i in range(1, 20000)); x = 2*R/(3*B)
    C = max(R*(i*1e-3)-B*(i*1e-3)**2 for i in range(1, 20000)); y = R/(2*B)
    print(f"  B={B}: energy of the flow over vacuum energy {A/x**3/B:.4f}; of the second kind {C/y**2/B:.4f}")

print("T342 largest uniform field: min over r of sqrt(1-r^2)/(1-r), zero of the potential at the horizon")
print("  ", min((sqrt(1-r*r)/(1-r), r) for r in [i/1000 for i in range(1000)]))
