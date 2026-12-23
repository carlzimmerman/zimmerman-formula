"""CLS: which kinds of holder can keep the vacuum's push x in place. a0 = B x, rho = K x^2/2. Standard library only."""
import math, os, sys
MUT = os.environ.get('CLS_MUTATE') == '1'
bad = 0
def ok(name, c, note=''):
    global bad; bad += (not c); print(('  PASS  ' if c else '  FAIL  ') + name + (': ' + note if note else ''))
print('1. drift of a0 against w')
def drift(w, a1, a2, n=20000):                        # integrate d ln rho / d ln a = -3(1+w), a0 ~ sqrt(rho)
    lr, h = 0., math.log(a2/a1)/n
    for _ in range(n): lr += -3*(1 + w)*h
    return math.exp(lr/2)
for w in (-0.9, -0.95):
    r = drift(w, 0.5, 1.); ok(f'w = {w}: a0 today over a0 at z = 1 is {r:.4f}', abs(r - 2**(-1.5*(1 + w))) < 1e-9)
smax = math.log(1.2)/math.log(2)
print(f'  a push that thins as a^-s stays inside 20 per cent since z = 1 only for s < {smax:.3f}')
for s, what in ((1, 'winding, one direction'), (2, 'flux through a surface'), (1.5, 'amplitude of a free swing (energy as matter)'), (3, 'density of anything counted'), (0, 'flux of top rank, or a constant of motion')):
    print(f'    s = {s}: {what:46s} a0(z=1)/a0 = {2**s:.2f}  w = {2*s/3 - 1:+.2f}  {"holds" if s < smax else "fails H1"}')
print('2. a steady force from an energy is no holder')
K, F, C = 3., 2., 17.
E = lambda x: K*x*x/2 - F*x + C
x0 = min((i/1000 for i in range(-3000, 3001)), key=E); xs = F/K
ok('the resting point moves to F/K', abs(x0 - xs) < 1e-3)
left = (F*xs - K*xs*xs/2) if MUT else E(xs) + F*F/(2*K) - C   # what is left above the new lowest point
ok('nothing is left above the new lowest point', abs(left) < 1e-12, f'{left:.3g}; against the old point the energy is {-F*F/(2*K):+.3f}, negative')
print('3. sticking: it stops where the spring equals the hold f')
f = 0.8
for start in (0.1, 0.25, 1., 5.):
    x = start
    while K*x > f: x -= 1e-5
    print(f'    start {start}: ends at {x:.4f}; f/K = {f/K:.4f}')
print("4. form B's own pull on x, over the spring. W = g^2 - 2 a0 g + 2 a0^2 ln(1 + g/a0), spring V a0^2, both over 8 pi G")
W = lambda g, a: g*g - 2*a*g + 2*a*a*math.log(1 + g/a)
r = lambda y, V: (2*y - 4*math.log(1 + y) + 2*y/(1 + y))/(2*V)      # minus dW/da0 over dU/da0
for y in (.3, 3., 30.):
    d = -(W(y, 1 + 1e-5) - W(y, 1 - 1e-5))/2e-5/(2*121.); ok(f'derivative at {y} a0', abs(d/r(y, 121.) - 1) < 1e-4)
def root(h, lo, hi):
    for _ in range(200):
        m = (lo + hi)/2; lo, hi = (m, hi) if h(m) < 0 else (lo, m)
    return lo
for lab, V in (('kappa 1/2 canonical', 32*math.pi), ('kappa 1/2 alt', 32*math.pi*.685), ('measured, either', 121.)):
    y5 = root(lambda y: r(y, V) - .05, .01, 1e4); y1 = root(lambda y: r(y, V) - 1, .01, 1e5)
    print(f'  {lab:20s} V = {V:6.1f}: ' + ', '.join(f'{100*r(y, V):.2g}% at {y} a0' for y in (.01, .1, 1, 3, 10, 30)) + f'; 5% at {y5:.1f} a0; law and spring equal at {y1:.0f} a0')
ok('an x free at every point fails H3 before 30 a0', r(30, 121.) > .05 and r(30, 32*math.pi*.685) > .05, 'the law lifts x; so the holder must resist from place to place too')
print("  Sign: a strong pull lifts x (a larger a0 lowers the energy). It never helps x to fall.")
print("5. kappa in general: kappa^2 = 2 B^2/(K c^2 G). The push itself drops out.")
for n, q in (('B^2 = K c^2 G', 1), ('B^2 = 4 pi K c^2 G', 4*math.pi), ('B^2 = 8 pi K c^2 G', 8*math.pi)):
    print(f'    {n:20s}: kappa = {math.sqrt(2*q):.3f} with rho the vacuum energy (canonical); alt, over the critical density, {math.sqrt(2*q*.685):.3f}')
print('    1/2 needs B^2 = K c^2 G/8 canonical, K c^2 G/5.48 alt')
print(f"\n{'ALL PASS' if not bad else str(bad) + ' FAILED'}"); sys.exit(1 if bad else 0)
