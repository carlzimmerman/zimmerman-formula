"""Pack P15: the small calculations behind T359, T361, T369, T375. Standard library only; no random numbers without a fixed seed."""
import math, random
pi = math.pi

print('T359 double root of the horizon function 1 - 2M/r + Q^2/r^2 - r^2/L^2 with L = 1')
best = (0, 0)
for i in range(1, 100000):
    r = i * 1e-5 / math.sqrt(3)
    q2 = r*r*(1 - 3*r*r)
    if q2 > best[0]: best = (q2, r)
print('  largest Q^2 = %.6f (1/12 = %.6f) at r^2 = %.6f; push Q/r^2 there = %.5f (sqrt 3 = %.5f)' % (best[0], 1/12, best[1]**2, math.sqrt(best[0])/best[1]**2, math.sqrt(3)))
for r in (0.001, 0.01, 0.1): print('  root closing at r = %.3f: push = %.3f  (goes as 1/r)' % (r, math.sqrt(1 - 3*r*r)/r))

print('T361 percolation: mean links to the past, exact sum, against simulation; mean size of a cycle')
def links(p):
    q = 1 - p; s = 0; m = 1
    while q**m > 1e-15: s += q**(m-1)/(1 - q**m); m += 1
    return p*s
def simulate(p, n=1200, seed=1):
    rnd = random.Random(seed); past = []; tot = cnt = 0
    for i in range(n):
        mask = 0; chosen = []
        for j in range(i-1, -1, -1):
            if rnd.random() < p: chosen.append(j)
        nl = 0
        for j in chosen:            # latest first: a link if not already below a chosen one
            if not (mask >> j) & 1: nl += 1
            mask |= past[j] | (1 << j)
        past.append(mask)
        if i > n//2: tot += nl; cnt += 1
    return tot/cnt
def cycle(p):
    q = 1 - p; ln = 0; m = 1
    while q**m > 1e-17: ln += math.log1p(-q**m); m += 1
    return math.exp(-2*ln)
for p in (0.3, 0.1, 0.05):
    print('  p = %.2f: links %.3f (simulated %.3f; ln(1/p)+0.577 = %.3f); cycle %.4g (t/(2 pi) exp(pi^2/(3t)), t = -ln(1-p): %.4g)' % (p, links(p), simulate(p), math.log(1/p)+0.5772, cycle(p), -math.log(1-p)/(2*pi)*math.exp(-pi*pi/(3*math.log(1-p)))))

print('T369 fivebrane potential, w = p/M, b2 = b0^2 = 0.93266')
b2 = 0.93266
def V(psi, w):
    a = pi*w - psi + 0.5*math.sin(2*psi)
    return (math.sqrt(b2*b2*math.sin(psi)**4 + a*a) - psi + 0.5*math.sin(2*psi))/pi + w
def minimum(w):
    prev = V(0, w); n = 20000
    for i in range(1, n):
        v = V(i*(pi/2)/n, w)
        if v > prev:
            lo, hi = max(i-2, 0)*(pi/2)/n, i*(pi/2)/n
            for _ in range(100):
                a, b = lo+(hi-lo)*0.381966, lo+(hi-lo)*0.618034
                if V(a, w) < V(b, w): hi = b
                else: lo = a
            return (lo+hi)/2
        prev = v
    return None
lo, hi = 0.05, 0.12
for _ in range(40):
    mid = (lo+hi)/2
    if minimum(mid) is None: hi = mid
    else: lo = mid
wc = lo; psic = minimum(wc)
print('  critical p/M = %.4f at psi = %.3f, V = %.5f (2p/M = %.5f)' % (wc, psic, V(psic, wc), 2*wc))
for w in (0.02, 0.04, 0.06, 0.075, 0.08):
    h = 1e-4*5; e = [V(minimum(w+d), w+d) for d in (-h, 0, h)] if w+h < wc else None
    if e: print('  w = %.3f: energy at rest %.6f, its second slope %.3f' % (w, e[1], (e[0]-2*e[1]+e[2])/h/h))
h = 1e-4; vpp = (V(psic, wc+h) - 2*V(psic, wc) + V(psic, wc-h))/h/h
s = V(psic, wc)/(wc*wc*vpp)
print('  shape held stiff at the edge: second slope %.4f, s = V/(w^2 V_ww) = %.4f, sqrt(4 pi/s) = %.4f' % (vpp, s, math.sqrt(4*pi/s)))

print('T375 graph with valence cost g exp(p (v0 - v)^2): two extra links sharing a site, repulsion over leftover energy per site')
for p in (0.1, 0.5, 1, 2):
    e = lambda k: math.exp(p*k*k) - 1
    print('  p = %.1f: %.4f (formula %.4f)' % (p, (e(2)+2*e(1)) - 4*e(1), math.exp(4*p) - 2*math.exp(p) + 1))
