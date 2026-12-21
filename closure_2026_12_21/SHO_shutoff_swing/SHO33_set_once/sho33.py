#!/usr/bin/env python3
"""SHO33: can the law's scale be tied to the dark energy once, by cosmic history?
Units c = 1, 8 pi G = 1.  r = (dark energy)/a^2 = 8 pi/kappa^2.  'python3 sho33.py MUTATE' runs the control that must fail."""
import sys, math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
MUT = len(sys.argv) > 1 and sys.argv[1] == 'MUTATE'
pi = math.pi; OL = 0.685; OM = 0.315; LO, HI = 0.47, 0.71
UP, DN = 0.206, -0.657                  # 95 % range of d log10 a0/dz (record, see PRIOR.md)
ok, trials, repeats = [], [], []
def chk(n, c): ok.append(bool(c)); print(('PASS ' if c else 'FAIL ') + n, flush=True)
def kap(r): return math.sqrt(8*pi/r)
def trial(i, r, note='', rep=False):
    (repeats if rep else trials).append(i)
    tag = 'repeat' if rep else 'trial'
    if isinstance(r, (int, float)):
        k = kap(r); al = k*math.sqrt(OL)
        w = [f for f, v in (('canonical', k), ('alt', al)) if LO <= v <= HI]
        print(f'  {tag} {i}: r {r:.4g}, kappa canonical {k:.4g}, alt {al:.4g}{"  IN WINDOW "+str(w) if w else "  MISS"}. {note}', flush=True)
    else: print(f'  {tag} {i}: {r}. {note}', flush=True)
G2 = lambda u: 2*(u - np.log1p(u))
LN2 = math.log(2)
# ---------- background: phi with potential U(phi, rho_m); units with H today = 1, so the total density today is 3
RM0 = 3*OM
def rho_m(N): return RM0*np.exp(-3*N)
def run(U, dU, phi0, v0=0., N0=-7., N1=6., cpl=lambda p: 0.):
    """y = (phi, dphi/dN), 3 H^2 = rho_m + U + H^2 phi'^2/2.  A matter coupling is counted in U and given by cpl."""
    def f(N, y):
        p, q = y; rm = rho_m(N); H2 = (rm + U(p, rm))/(3 - q*q/2)
        e = -rm*(1 + cpl(p))/(2*H2) - q*q/2            # dlnH/dN
        return [q, -(3 + e)*q - dU(p, rm)/H2]
    return solve_ivp(f, (N0, N1), [phi0, v0], method='LSODA', rtol=1e-9, atol=1e-11, dense_output=True).sol
def drift(a): return (math.log10(a(-LN2)) - math.log10(a(0.)))      # mean d log10 a0/dz between z = 0 and 1

print('== Theorem T2: the law term on the expanding background ==')
def W(a, x): return a*a*G2(x/a)
bad = max(W(a, x)/x**2 for a in (1e-3, 1., 1e3) for x in (1e-2, .1, 10.))
print(f'   largest W/x^2 over a = 1e-3 to 1e3: {bad:.4f} (bound 1)')
chk('T2 law term never exceeds x^2, whatever the scale a', bad <= 1 + 1e-6)
print('   W(a,x)/x^2 at x = 0.001 for a = 0.1, 1, 10:', [round(W(a, 1e-3)/1e-6, 5) for a in (.1, 1., 10.)], '(second order is also blind to a)')

print('\n== Round 1 ==')
print('D1 relaxing scalar, U = U0 + M^2 (phi-1)^2/2, a = m phi')
rows = {}
for M in (.3, 1., 3., 10.):
    s = [run(lambda p, rm: 3*OL + M*M*(p-1)**2/2, lambda p, rm: M*M*(p-1), p0) for p0 in (.9, .97, 1.03, 1.1)]
    now = [q(0.)[0] for q in s]; end = [q(6.)[0] for q in s]
    dr = [abs(drift(lambda N, q=q: q(N)[0])) for q in s]; rows[M] = (max(end)-min(end), max(now)-min(now), max(dr))
    print(f'   M/H0 = {M:g}: spread of a over starts 0.9 to 1.1: today {rows[M][1]:.1e}, end {rows[M][0]:.1e}; |d log10 a0/dz| up to {rows[M][2]:.1e}')
chk('D1 starting value is forgotten at the end for M >= H0 (3 % of its first spread)', all(rows[M][0] < 6e-3 for M in (1., 3., 10.)))
chk('D1 today too for M = 10 H0, drift far inside the limit', rows[10.][1] < .02 and rows[10.][2] < .02)
trial('D1', 'kappa free', 'r = U0/(m p0)^2; start forgotten, coupling ratio kept')

print('D2 one exponential, a^2 = s^2 U')
for L in (.1, .5, 1.):
    U = lambda A: (lambda p, rm: math.exp(A - L*p)); dU = lambda A: (lambda p, rm: -L*math.exp(A - L*p))
    def Hnow(A):
        p, q = run(U(A), dU(A), 0., N1=.1)(0.); return (RM0 + math.exp(A - L*p))/(3 - q*q/2) - 1
    A = brentq(Hnow, .3, 2.); sol = run(U(A), dU(A), 0., N1=.1); p, q = sol(0.); V = math.exp(A - L*p)
    print(f'   L = {L}: w today {(q*q/2 - V)/(q*q/2 + V):.3f}, d log10 a0/dz {drift(lambda N: math.exp(-L*sol(N)[0]/2)):+.4f}')
trial('D2', 'kappa free', 'r = 1/s^2 at every time and for every start; L sets the drift, s stays')

E = lambda z: math.sqrt(OM*(1+z)**3 + OL)
print(f'D3 a = alpha theta: mean d log10 a0/dz between z 0 and 1 = {math.log10(E(1)):+.3f}; allowed {DN} to {UP}')
chk('D3 a0 following H is outside the allowed drift', math.log10(E(1)) > UP)
trial('D3 general', 'kappa free', 'r = 1/(3 alpha^2)')
trial('D3 alpha = 1/3, a = cH', 3., 'menu value put in by hand; K649 family, SHO29 H1', rep=True)
trial('D3 alpha = 1, a = 3cH', 1/3., 'menu value put in by hand')

print('D4 stop at switch-on, Z = 1 + (a/theta)^8, U = V0 + lam phi^4/4, a = m phi')
def d4(phi0, lam, m, N0=-7., N1=4.):
    def Hof(p, P, N):
        c = rho_m(N) + 3*OL + lam*p**4/4
        def F(lh):
            h = math.exp(lh); X = min((m*abs(p)/(3*h))**8, 1e30); Z = 1 + X
            return 3*h*h - c - P*P/(2*Z)*(1 - 8*X/Z)
        return math.exp(brentq(F, .5*math.log(c/3) - 6, .5*math.log((c + P*P)/3) + 3, xtol=1e-12))
    def f(N, y):
        p, P = y; h = Hof(p, P, N); X = min((m*abs(p)/(3*h))**8, 1e30); Z = 1 + X; v = P/Z
        return [v/h, -3*P + ((8*X/p if p else 0.)*v*v/2 - lam*p**3)/h]
    s = solve_ivp(f, (N0, N1), [phi0, 0.], method='LSODA', rtol=1e-7, atol=1e-10); return s.y[0]
r4 = {}
for lam, m in ((100., 1.), (100., 5.), (100., 30.)):
    r4[m] = [3*OL/(m*d4(p0, lam, m)[-1])**2 for p0 in (.2, .3, .5, .8, 1.2)]
    print(f'   lam {lam:g}, m {m:g}: r at the end for starts 0.2, 0.3, 0.5, 0.8, 1.2: ', ['%.3g' % v for v in r4[m]])
chk('D4 the end value depends on the start (more than 20 % spread) in every case', all(max(v)/min(v) > 1.2 for v in r4.values()))
trial('D4', 'none', 'the end value keeps the starting value')

print('D5 trapped by matter, then released')
mu2, lam5, M2 = 200., 200., .05        # release when rho_m = mu2*M2
s5 = []
for p0 in (.01, .03, .1):
    s5.append(run(lambda p, rm: 3*OL + mu2**2/(4*lam5) - mu2*p*p/2 + lam5*p**4/4 + rm*p*p/(2*M2),
                  lambda p, rm: -mu2*p + lam5*p**3 + rm*p/M2, p0, N0=-2., N1=5., cpl=lambda p: p*p/(2*M2))(5.)[0])
print('   release at 1+z =', round((mu2*M2/RM0)**(1/3), 2), '; phi at the end for starts 0.01, 0.03, 0.1:', [round(float(v), 5) for v in s5], ' minimum', math.sqrt(mu2/lam5))
chk('D5 phi ends at the minimum of the potential, whatever the start', max(abs(v-1) for v in s5) < 1e-2)
trial('D5', 'kappa free', 'the epoch of release drops out; r = U_min lam/(m^2 mu^2)')
trial('D5 equality', 1., 'a^2 = dark energy at the end, equality with unit weight: K738', rep=True)

print('D6 charge thins out: P = -V0 + K (Q-1)^2, a^3 P_Q = n')
K6 = 1e4
for n in (.1, 1., 10.):
    Q = lambda N: 1 + n*math.exp(-3*N)/(2*K6)
    print(f'   charge {n:g}: d log10 a0/dz {drift(Q):+.1e}, a_end/a1 - 1 = {Q(6.)-1:.1e} (nu = 1)')
trial('D6', 'kappa free', 'charge forgotten, r = V0/a1^2; V0 and a1 are two couplings')
print(f'D7 a^2 = b^2 rho_cold: d log10 a0/dz between z 0 and 1 = {1.5*math.log10(2):+.3f}')
chk('D7 excluded by its drift', 1.5*math.log10(2) > UP)
trial('D7', 'none', 'a0 falls with the cold charge; no constant end value')

print('D8 scanner that stops when theta falls to the law scale (a = 1)')
def d8(U0, b, p, g=.03, f=1/30., off=0., free=False, B=None):
    """b = B0/(g f); bumps of height B(theta).  Returns r = 3 H^2 at the end and the end speed."""
    B0 = b*g*f
    if B is None: B = lambda y: (B0/(1 + y**p), -B0*p*y**p/(1 + y**p)**2)      # B and y dB/dy
    def H(ph, v):
        c = 1 - math.cos(ph/f + off); e0 = v*v/2 + U0 - g*ph
        h = math.sqrt(max(e0/3, 1e-9))
        if free: return h
        for _ in range(30):
            b1, b2 = B(3*h); hn = math.sqrt(max((e0 + c*(b1 - b2))/3, 1e-9))
            if abs(hn-h) < 1e-13: break
            h = hn
        return h
    def F(t, y):
        ph, v = y; h = H(ph, v)
        return [v, -3*h*v + g - (0. if free else B(3*h)[0]*math.sin(ph/f + off)/f)]
    ev = lambda t, y: U0 - g*y[0] - .002
    ev.terminal = True
    s = solve_ivp(F, (0, 1e6), [0., 0.], method='LSODA', rtol=1e-7, atol=1e-9, events=ev)
    return 3*H(*s.y[:, -1])**2, abs(s.y[1, -1])
r8 = {}
for b, p in ((2., 4), (17., 4), (2., 12)):
    out = [d8(U0, b, p, off=o, free=MUT) for U0, o in ((1.5, 0.), (3., 1.), (5., 2.))]
    r8[(b, p)] = [o[0] for o in out]
    print(f'   B0/(g f) = {b:g}, p = {p}: r for starts U0 = 1.5, 3, 5:', ['%.4f' % o[0] for o in out], f' formula {(b-1)**(2/p)/3:.4f}; end speed {max(o[1] for o in out):.0e}')
chk('D8 the scanner stops and forgets its start (r within 5 % of (B0/(g f) - 1)^(2/p)/3)', all(abs(v/((b-1)**(2/p)/3) - 1) < .05 for (b, p), vs in r8.items() for v in vs))
trial('D8 general', 'kappa free', f'kappa = 1/2 needs theta_stop = {math.sqrt(3*32*pi):.2f} a')
trial('D8 stop at theta = a', 1/3., 'steep switch, menu; same number as D3 alpha = 1')
trial('D8 stop at H = a', 3., 'steep switch, menu; same number as the K649 family', rep=True)

print("D9 the law's own energy in real structure: r = average of h(u) = G2(u) - u^2/(1+u)")
h9 = lambda u: float(G2(u) - u*u/(1+u))
for u in (.01, .1, 1., 10., 100.): print(f'   u = {u:g}: h = {h9(u):.3g}')
u50 = brentq(lambda u: h9(u) - 8*pi/HI**2, 1, 1e4)
print(f'   the window needs a typical u of at least {u50:.0f} filling space; the mean cosmic field is of order 0.01 to 0.1')
chk('D9 the needed field is more than 100 times the cosmic one', u50 > 10)
trial('D9', h9(.1), 'at u = 0.1; depends on the amount of structure and on epoch')
print('\n== Round 2 ==')
print('E1 potential from a logarithm, U = B phi^4 [ln(phi^2/p0^2) - 1/2]')
U1 = lambda p: p**4*(math.log(p*p) - .5)
pm = np.linspace(.5, 1.5, 100001); im = int(np.argmin([U1(q) for q in pm]))
print(f'   minimum at phi/p0 = {pm[im]:.4f}, U_min = {U1(pm[im]):.4f} B p0^4, U(0) = 0')
chk('E1 the minimum lies below zero: wrong sign', U1(pm[im]) < 0)
trial('E1', 'none', 'WRONG-SIGN: r = -B p0^2/(2 m^2) < 0; a constant added by hand returns D1')
trial('E3', 1., 'a^2 = K_ij K^ij = 3H^2; menu (other norms give other values); drift as D3, +0.253')
print('E4 attractor first, then the constant: U = 3 OL + U1 e^(-L phi), a^2 = s^2 U1 e^(-L phi), L = 8')
L = 8.; e4 = []
for p0 in (-1.5, -1.2, -.9):
    e4.append(run(lambda p, rm: 3*OL + math.exp(-L*p), lambda p, rm: -L*math.exp(-L*p), p0, N0=-9., N1=30.))
for N in (0., 3., 10., 30.):
    print(f'   e-folds after today {N:g}: s^2 r =', ['%.4g' % (3*OL*math.exp(L*q(N)[0])) for q in e4], f' estimate L^2 N = {L*L*N:g}')
print('   d log10 a0/dz:', [round(float(drift(lambda N, q=q: math.exp(-L*q(N)[0]/2))), 3) for q in e4])
v30 = [q(30.)[0] for q in e4]
chk('E4 start forgotten, but a0 never settles (r grows by more than 5 from 3 to 30 e-folds)', max(v30)-min(v30) < .01 and math.exp(L*(e4[0](30.)[0]-e4[0](3.)[0])) > 5)
trial('E4', 'none', 'a0 keeps falling, a0^2 like 1/(L^2 N); s free as well')
print('E6 one-scale charge: P = -tau a^2 sqrt(1-Q^2), so density^2 = tau^2 a^4 + n^2 (1+z)^6; end value r = tau for every charge')
trial('E6 general', 'kappa free', 'r = tau')
trial('E6 tau = 1', 1., 'menu; this is a Chaplygin gas, K647, SHO27 A4')
print("E8 bumps from the law's own function, B = a^2/(1 + theta/a)")
out = [d8(U0, 4., 1, off=o, free=MUT)[0] for U0, o in ((4.5, 0.), (6., 1.), (8., 2.))]
print('   a^2/(g f) = 4: r for three starts', ['%.3f' % v for v in out], ' formula (4-1)^2/3 = 3')
chk('E8 stops at r = (a^2/(g f) - 1)^2/3 within 5 %', all(abs(v/3 - 1) < .05 for v in out))
trial('E8', 'kappa free', f'kappa = 1/2 needs a^2/(g f) = {1 + math.sqrt(96*pi):.2f}')
print('E9 zero energy while the law was off, then the law comes on')
Uw = lambda p: -2.*(3*p*p - 2*p**3); dUw = lambda p: -12.*(p - p*p)      # law off p = 0 (energy 0), law on p = 1
s9 = solve_ivp(lambda t, y: [y[1], -3*y[1] - dUw(y[0])], (0, 40), [.01, 0.], rtol=1e-9, atol=1e-11)
En = s9.y[1]**2/2 + Uw(s9.y[0])
print(f'   example: phi from 0.01 to {s9.y[0,-1]:.3f}, energy from {En[0]:.4f} to {En[-1]:.4f}')
chk('E9 energy never rises under friction', bool(np.all(np.diff(En) < 1e-7)))
trial('E9', 'none', 'WRONG-SIGN: the dark energy left behind is zero or negative')
print('\n== Round 3 ==')
print('F1 the common factor from the size b of n extra dimensions')
for n in (1, 2, 6):
    # Einstein frame: every (inverse length)^2 of the parent is multiplied by the same b^(-n)
    rs = [(5.*b**(-n))/(1.*b**(-n)) for b in (1., 3., 10.)]; print(f'   n = {n}: Lambda_D/a_D^2 = 5 gives r =', [round(x, 6) for x in rs], 'for sizes 1, 3, 10')
trial('F1', 'kappa free', 'r = Lambda_D/a_D^2 is carried over from the parent')
print('F3 frozen average: dJ/da = 0 with potential v a^2 gives average h(g/a) = v')
v = 1e-3; f3 = []
for s8 in (.8, 1.6):
    a3 = brentq(lambda a: h9(.05*s8/.8/a) - v, 1e-4, 10); f3.append(a3); print(f'   structure x {s8/.8:g}: a = {a3:.4f} (field 0.05 x {s8/.8:g}, v = {v})')
chk('F3 a follows the amount of structure one to one', abs(f3[1]/f3[0] - 2) < 1e-6)
trial('F3', 'none', 'not independent of initial data; v free as well')
print('F6 a follows theta with a delay (small field, background with a constant): x = a/(c theta_L)')
Hz = lambda N: math.sqrt(OM*math.exp(-3*N) + OL); eN = lambda N: -1.5*OM*math.exp(-3*N)/Hz(N)**2
good = []
for M in (.3, 1., 2., 3., 5., 10.):
    q = [solve_ivp(lambda N, y: [y[1], -(3 + eN(N))*y[1] - (M/Hz(N))**2*(y[0] - Hz(N)/math.sqrt(OL))], (-7, 12), [x0, 0.], method='LSODA', rtol=1e-9, atol=1e-11, dense_output=True).sol for x0 in (.5, 1., 2., 4.)]
    t0 = [float(k(0.)[0]) for k in q]; dr = [float(drift(lambda N, k=k: abs(k(N)[0]))) for k in q]; en = [float(k(12.)[0]) for k in q]
    sp = max(t0)/min(t0) if min(t0) > 0 else float('inf')
    inside = all(DN <= d <= UP for d in dr); good.append((M, sp < 1.1 and inside))
    print(f'   M/H0 = {M:g}: a today {["%.3f" % x for x in t0]}, d log10 a0/dz {["%+.3f" % x for x in dr]}, end {["%.3f" % x for x in en]}')
print('   start forgotten today within 10 % AND drift allowed, at M/H0 =', [M for M, g in good if g] or 'none of these')
trial('F6', 'kappa free', 'end value x = 1 for every start: r = 1/(3 (m c)^2), coupling m c free')
trial('F8', 4/3., 'theta/2 = a, critical damping; menu value on record (K731)', rep=True)
print('\n== Round 4 ==')
print('G1 the scanner after reheating (a = 1, B0/(g f) = 2, p = 4)')
def g1(g, fb, hot=100.):
    B0 = 2*g*fb; B = lambda y: (B0/(1 + y**4), -B0*4*y**4/(1 + y**4)**2)
    rr, rm = 3*hot**2, 3*hot**2*.03                       # radiation and dust at the start of the hot phase
    # start: at rest in the lowest bump that holds, V close to 1/3
    V = 1/3.; ph0 = fb*pi/2
    def H(N, ph, v):
        e0 = v*v/2 + V - g*(ph-ph0) + rr*math.exp(-4*N) + rm*math.exp(-3*N); c = 1 - math.cos(ph/fb); h = math.sqrt(max(e0/3, 1e-9))
        for _ in range(30):
            b1, b2 = B(3*h); hn = math.sqrt(max((e0 + c*(b1-b2))/3, 1e-9))
            if abs(hn-h) < 1e-13: break
            h = hn
        return h
    def F(N, y):
        ph, v = y; h = H(N, ph, v); return [v/h, -3*v + (g - B(3*h)[0]*math.sin(ph/fb)/fb)/h]
    ev = lambda N, y: V - g*(y[0]-ph0) - .02             # the scan ran past the stop
    ev.terminal = True
    s = solve_ivp(F, (0, 14), [ph0, 0.], method='LSODA', rtol=1e-8, atol=1e-11, events=ev)
    return float('nan') if s.t_events[0].size else 3*H(14, *s.y[:, -1])**2
rg = {}
for g, fb in ((.03, 1/30.), (.1, .1), (.1, .01)):
    rg[(g, fb)] = g1(g, fb); print(f'   slope g = {g}, width f = {fb:.3g}: r before 0.333, after the hot phase {rg[(g, fb)]:.4f} (nan: not stopped again); motion/bump = {(g/1.)**2/2/(2*g*fb):.2f}')
chk('G1 the stop survives a hot phase for a small slope (r within 5 %)', abs(rg[(.03, 1/30.)]*3 - 1) < .05)
trial('G1', 'kappa free', 'healthy as history, r still (B0/(g f) - 1)^(2/p)/3')
print('G2 the scale itself is scanned: x = a/(y theta_L) falls at the rate sig (H0/H)^2 per e-fold while x > H/H_L')
HL = math.sqrt(OL); g2ok = []
for sig in (.1, .5, 2., 10.):
    row = []
    for x0 in (1.1, 1.5, 3., 6.):
        N = np.linspace(-7, 8, 150001); dN = N[1]-N[0]; x = x0; xs = {}
        for n in N:
            hh = math.sqrt(OM*math.exp(-3*n) + OL)
            if x > hh/HL: x = max(x - sig*dN/hh**2, hh/HL)
            if 'a' not in xs and n >= -LN2: xs['a'] = x
            if 'b' not in xs and n >= 0: xs['b'] = x
        row.append((xs['b'], math.log10(xs['a']/xs['b']), x))
    t = [q[0] for q in row]; g2ok.append(max(t)/min(t) < 1.1 and all(q[1] <= UP for q in row))
    print(f'   sig = {sig:g}: x today', ['%.3f' % q[0] for q in row], 'd log10 a0/dz', ['%+.3f' % q[1] for q in row], 'end', ['%.3f' % q[2] for q in row])
chk('G2 no rate gives both a forgotten start today and an allowed drift', not any(g2ok))
trial('G2', 'kappa free', 'r = 1/(3 y^2), y put in by hand')
trial('G3', 'kappa free', 'depth of the second well; same as SHO27 C1 and SHO28 C1', rep=True)

print('\n== One constant for all galaxies? health ==')
R = 30*3.086e19; aSI = 1e-10; eps = (aSI*R/8.98755e16)**2
print(f'   a = m phi, light field: change of phi inside a galaxy, relative, is about (a R/c^2)^2 h(u)/phi^2 = {eps:.1e} h(u)/phi^2 at 30 kpc (phi in Planck units)')
chk('fields with phi above 0.001 give the same a0 in every galaxy to 1e-4', eps*h9(10.)/1e-6 < 1e-4)
for p in (4, 12):
    th = 1.; f = lambda y: 1/(1 + y**p); e = 1e-4; f2 = (f(th+e) - 2*f(th) + f(th-e))/e**2
    print(f'   scanner bumps, p = {p}: curvature in theta at the stop {f2:+.2f} B0; adds {2*.03/30*f2*1.5:+.4f} to the 1 of the clock-rate term of gravity (positive = same sign as gravity)')
Zf = lambda X: 1 - 8*X/(1 + X); print(f'   D4: kinetic share of the energy is {Zf(.01):+.2f}, {Zf(1.):+.2f}, {Zf(100.):+.2f} times the normal one at (a/theta)^8 = 0.01, 1, 100: negative once stopped')
print(f'\nTRIALS: {len(trials)} new, {len(repeats)} repeats')
print(f'{sum(ok)} of {len(ok)} checks pass'); sys.exit(0 if all(ok) else 1)
