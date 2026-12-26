#!/usr/bin/env python3
"""WPW1, known answers: every statement of WPW1_Statement.lean tried on numbers, the altered ones (X) too, and wrong versions that must be caught. "pressure" is short for all the halo's pressures added up, gravity's own counted. No galaxy data. G = c = 1.
Usage: python3 -I wpw1_known.py"""
import math, random, sys
from mpmath import mp, mpf, quad, diff, sqrt, pi, atan, log
mp.dps = 25
b = mpf(1)/2
# name: (Q, a0 or None if it gives no law, does push match weight)
LAWS = {
 'a0 s/(a0+s), a0 = 1':   (lambda s: s/(1+s), 1, True),
 'warm (R3), H = 1/2':    (lambda s: s-(sqrt(s*s+b*b)-b), 1, True),
 'cold below 1/2 (W9)':   (lambda s: s-s*s if s <= b else mpf(1)/4, 1, True),
 's/sqrt(1+s^2)':         (lambda s: s/sqrt(1+s*s), None, True),
 's/2':                   (lambda s: s/2, None, False),
}
def I(Q, s): return quad(Q, [0, b, s]) if s > b else quad(Q, [0, s])

def run(MUT):
    """MUT: '' for the statements as they stand, or the name of one wrong version; returns the names of the checks that fail"""
    rng, bad, say = random.Random(7), [], (print if not MUT else (lambda *a: None))
    def check(name, ok, note=''):
        say(('ok   ' if ok else 'MISS ')+name, note)
        if not ok: bad.append(name)
    three, own = (2 if MUT == 'two pressures for three' else 3), (0 if MUT == "gravity's own pressure left out" else 1)
    def press(Q, s): return three*I(Q, s)-s*Q(s)-own*s*s/2

    # W1: exact round galaxies made from a pull g(r). A from the equation along the radius, N'/N = A g, fluid and stars from the other two; then the curvature of the space of threads (N = 1 at the place)
    worst = eq = ten = 0
    for n, (Q, a0, m) in LAWS.items():
        for g in (lambda t, k: k, lambda t, k: k/(1+t), lambda t, k: k*k/t):
            k, r = mpf(rng.uniform(.02, .3)), mpf(rng.uniform(.05, .3)); f = lambda t: g(t, k)
            en = lambda t: f(t)*Q(f(t))-I(Q, f(t))
            A = lambda t: 1/(sqrt(1+(t*f(t))**2-2*t*t*en(t))-t*f(t))
            a, a1 = A(r), diff(A, r); nu = a*f(r); ka = nu**2+diff(lambda t: A(t)*f(t), r); v2 = r*nu
            ein = [(1-1/a**2)/r**2+2*a1/(r*a**3), 2*nu/(r*a*a)-(1-1/a**2)/r**2, (ka-nu*a1/a+nu/r-a1/(r*a))/a**2]
            rc = diff(lambda t: t*t*Q(f(t)), r)/(4*pi*r*r*a); rs = (ein[0]/(8*pi)-rc-en(r)/(4*pi))*(1-v2)
            eq = max(eq, abs(ein[2]/(8*pi)-(I(Q, f(r))/(4*pi)+rs*v2/(1-v2)/2)))     # the equation across the radius was not used: it must come out by itself
            q1, q2, p1 = nu*r+1, ka*r+2*nu, nu*a+a1
            curv = 2/r**2-2*q1**2/(a*a*r*r)-4*(q2/a-q1*p1/a**2)/(a*r)
            worst = max(worst, abs(curv+16*pi*(rs*v2/(1-v2)+press(Q, f(r))/(4*pi))))
            # W10a, along and across the pull, in the space's own unit lengths: G_along = (q'/(p q))^2 - 1/q^2, G_across = (q'/p)'/(p q); N = 1 here
            along, across = (q1/(a*r))**2-1/r**2, (q2/a-q1*p1/a**2)/(a*r)
            T1, T2 = -en(r)/(4*pi)+f(r)**2/(8*pi)*(1 if own else 0), I(Q, f(r))/(4*pi)+rs*v2/(1-v2)/2-f(r)**2/(8*pi)*(1 if own else 0)
            ten = max(ten, abs(along-8*pi*T1), abs(across-8*pi*T2))
    check('W1 all pressures, gravity counted = -N^2 curvature/(16 pi G)', worst < 1e-10 and eq < 1e-10, 'worst %.0e; the equation left over %.0e' % (worst, eq))
    check('W10a direction by direction', ten < 1e-10, 'worst %.0e' % ten)
    Q, s = LAWS['cold below 1/2 (W9)'][0], mpf(3)/10; e = s*Q(s)-I(Q, s)
    check('W10b what is left direction by direction, and X5 is false', abs(-e+s*s/2-2*s**3/3) < 1e-15 and abs(I(Q, s)-s*s/2+s**3/3) < 1e-15, 'at g = 0.3 a0: %.4f along, %.4f and %.4f across, times a0^2/(4 pi G)' % (-e+s*s/2, I(Q, s)-s*s/2, I(Q, s)-s*s/2))
    for n, (Q, a0, m) in LAWS.items():
        s = mpf(10)**-5; t = abs(press(Q, s)/s**2)
        check('W2 '+n, (t < 1e-4) == m and (abs(Q(s)/s-1) < 1e-4) == m, 'Q/s-1 %.1e, pressure/pull^2 %.1e' % (Q(s)/s-1, t))
        s = mpf(3)/10; F = lambda l: l**3*((s/l)**2/2-I(Q, s/l))
        check('W3a '+n, abs(diff(F, 1)+press(Q, s)) < 1e-8)
        if m:
            f = max(abs(press(Q, mpf(10)**-j))/mpf(10)**(-4*j) for j in (1, 2, 3)); s = mpf(10)**-4; k = (s-Q(s))/s**2
            check('W5, W6, W7 '+n, f < 1 and abs(k-(1/mpf(a0) if a0 else 0)) < 1e-3 and abs(press(Q, s))/s**3 < 1e-3, 'pressure/pull^4 up to %.2g, (s-Q)/s^2 %.4f' % (f, k))
    Q = LAWS['cold below 1/2 (W9)'][0]
    check('W3b, W4, W9', max(abs(press(Q, mpf(j)/20)) for j in range(1, 11)) < 1e-15 and abs(press(Q, mpf(3)/4)) > 1e-3, 'pressure at 3/4: %.3g' % press(Q, mpf(3)/4))
    # W8: galaxies with one pull k at every r; everyday gravity's stars' mass r^2 (k-Q) is what the statement compares with, the exact mass by adding up the shells
    for n, (Q, a0, m) in LAWS.items():
        k, r = mpf(3)/100, mpf(1)/50; e = k*Q(k)-I(Q, k)
        def shell(t):
            x = sqrt(1+(t*k)**2-2*t*t*e); A = 1/(x-t*k); a1 = -((t*k*k-2*t*e)/x-k)*A*A; v2 = t*A*k
            return 4*pi*t*t*A*((((1-1/A**2)/t**2+2*a1/(t*A**3))/(8*pi)-2*t*Q(k)/(4*pi*t*t*A)-e/(4*pi))*(1-v2))/sqrt(1-v2)
        M = quad(shell, [mpf(10)**-8, r]); w = r*k/(sqrt(1+(r*k)**2-2*r*r*e)-r*k); err = abs((1-Q(k)/k)-M/(r*r*k))
        check('W8 '+n, err <= 4*w**2/(r*k), 'share %.5f, off by %.0e, allowed %.0e' % (1-Q(k)/k, err, 4*w**2/(r*k)))
    # R1: (a) Einstein's tensor of the hole; (b) which is warmer
    worst = 0
    for _ in range(50):
        M, q, h, r = (rng.uniform(.1, 2), rng.uniform(0, 2), rng.uniform(0, .05), rng.uniform(.3, 6)); M, q, h, r = map(mpf, (M, q, h, r))
        f = 1-2*M/r+q*q/r**2-h*r*r; f1 = 2*M/r**2-2*q*q/r**3-2*h*r; f2 = -4*M/r**3+6*q*q/r**4-2*h; s = q/r**2
        worst = max(worst, abs((1-f)/r**2-f1/r-(s*s+3*h)), abs(f2/2+f1/r-(s*s-3*h)))
    check('R1a the hole solves Einstein', worst < 1e-15)
    n = miss = 0
    while n < 20000:
        p, c = sorted(rng.uniform(.01, 5) for _ in range(2)); h = rng.uniform(0, 1/(c*c+c*p+p*p)); M, q2 = (c+p)*(1-h*(c*c+p*p))/2, c*p*(1-h*(c*c+c*p+p*p))
        if c-p < 1e-3 or q2 <= 0: continue
        f1 = lambda r: 2*M/r**2-2*q2/r**3-2*h*r
        if f1(p) < 0 and MUT != 'any edge of the hole (X4)': continue
        n += 1; d, e = f1(p)+f1(c), M-math.sqrt(q2)
        if abs(d) > 1e-9 and abs(e) > 1e-9 and (d > 0) != (e > 0): miss += 1
    check('R1b warmer than the universe = heavier than its push', miss == 0, '%d holes, %d misses' % (n, miss))
    H, H1 = (lambda r: 1-2/r+1/r**2-mpf(9)/256*r**2), (lambda r: 2/r**2-2/r**3-mpf(9)/128*r); p, c = mpf(4)/3, mpf(4)
    check('R1c the example', max(abs(H(p)), abs(H(c)), abs(H1(p)-mpf(3)/16), abs(H1(c)+mpf(3)/16)) < 1e-20)
    # R2, R3, R4
    m = lambda eps, m0, e: -eps+math.sqrt(eps**2+2*m0*eps+e*e)
    check('R2 a point weighs its push', all(abs(m(1e-9, m0, e)-abs(e)) < 1e-4 for m0 in (0, .3, 7) for e in (.2, -1.5)) and abs(m(.1, .3, .2)-(.3+.04/.2-m(.1, .3, .2)**2/.2)) < 1e-12)
    # (b) the same shell by its true radius R: the clock rate just outside is 1 - m0/R times that inside; and the true radius of the shell at eps -> 0
    far = lambda R, m0, e: m0+(e*e-m0*m0)/(2*R); size = lambda eps, m0, e: eps*((1+m(eps, m0, e)/(2*eps))**2-e*e/(4*eps*eps))
    check('R2b not in the true radius', abs(math.sqrt(1-2*far(9., 1., 2.)/9+4/81)-(1-1/9)) < 1e-12 and far(1e-3, 1., 2.) > 1e3 and abs(size(1e-6, 1., 2.)-1.5) < 1e-3 and abs(far(size(1e-2, .3, .7), .3, .7)-m(1e-2, .3, .7)) < 1e-9, 'm0 = 1, e = 2: %.0f at R = 0.001; the shell of R2a ends at R = 1.5' % far(1e-3, 1., 2.))
    a0 = {'': 2*b, 'a0 = H for 2 H': b}.get(MUT, 2*b); s = mpf(10)**-6; Q = LAWS['warm (R3), H = 1/2'][0]
    check('R3 a0 = 2 H', abs((s-Q(s))/s**2-1/a0) < 1e-3)
    V = mpf(7)/10; C = 1/(3*sqrt(6*V)); top = lambda F, s: max(l**3*F(s/l) for l in (s*mpf(j)/2000 for j in range(1, 4001)))
    F, H = (lambda s: s*s/2-V), (lambda s: s/(1+s**3))
    check('R4a, c a free ruler leaves the cube', abs(top(F, 1)-C) < 1e-5 and all(abs(top(f, s)/(top(f, 1)*s**3)-1) < 1e-12 for f in (F, H) for s in (mpf(2), mpf(1)/3)), 'C %.5f, found %.5f' % (C, top(F, 1)))
    grow = lambda F: [l**3*F(1/l) for l in (mpf(10), mpf(100), mpf(1000))]
    for n, (Q, a0, m) in LAWS.items():
        g = grow(lambda s: s*s/2-I(Q, s)); check('R4b '+n, (g[2] < 2*g[1]+1) == m, 'l^3 F(1/l) at l = 10, 100, 1000: %.3g %.3g %.3g' % tuple(g))
    g = grow(lambda s: s*s/2+V); check('R4c with the other sign no greatest value', g[2] > 100*g[1] > 1e4)
    # altered statements: the numbers that break them
    Q = lambda s: s*s; check('X1 is false', abs(3*I(Q, b/5)-b/5*Q(b/5)) < 1e-20 and Q(mpf(1)/1000)*1000 < .01)
    Q = LAWS['s/sqrt(1+s^2)'][0]; s = mpf(10)**-5; check('X2 is false', abs(press(Q, s)/s**2) < 1e-4 and (s-Q(s))/s**2 < 1e-4)
    Q = lambda s: s-s*s/3; s = mpf(10)**-3; check('X3 is false', abs(press(Q, s)) < 1e-20 and abs((s-Q(s))/s**2-mpf(1)/3) < 1e-12, 'the pressures add up to nothing, and a0 = 3')
    p, c, h = 1., 5., .02; M, q2 = (c+p)*(1-h*(c*c+p*p))/2, c*p*(1-h*(c*c+c*p+p*p)); f1 = lambda r: 2*M/r**2-2*q2/r**3-2*h*r
    check('X4 is false', q2 > 0 and M > math.sqrt(q2) and f1(p)+f1(c) < 0, 'inner edge 1, universe 5, h 0.02: M %.3f, q %.3f' % (M, math.sqrt(q2)))
    return bad

bad = run('')
print('MISSES:', bad if bad else 'none'); ok = not bad
for m in ('two pressures for three', "gravity's own pressure left out", 'any edge of the hole (X4)', 'a0 = H for 2 H'):
    b2 = run(m); print('wrong version "%s": %s' % (m, 'caught by '+', '.join(sorted({x.split()[0].rstrip(',') for x in b2})) if b2 else 'NOT CAUGHT')); ok &= bool(b2)
print('ALL AS IT SHOULD BE' if ok else 'NOT AS IT SHOULD BE'); sys.exit(0 if ok else 1)
