"""Pack P18: the small computations behind rows T429, T431, T432, T433, T435, T439, T440, T446. One thread, prints the same each time."""
import os
os.environ['OMP_NUM_THREADS'] = '1'
import numpy as np
from math import pi, sqrt, log
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

print('T429 duality-invariant equations, H constant, fixed dilaton (pbar\' = -3H):')
H = 1.0; pd = -3*H
V = 12*H*H                       # 2pb''-pb'^2-3H^2+V-V' = 0 with V'=0
rho = pd**2 - 3*H*H - V          # first equation
p = 2*(0 - H*pd)                 # second equation
print('  V/H^2 =', V, ' source energy/H^2 =', rho, ' source pressure/H^2 =', p, ' sum V+source (=6 needed) =', V+rho)

print('T431 loop with integrator, waste 1/a^3: leftover e = V + m - I, I\' = k e')
for k in (6.0, 12.0):
    m0 = 0.3; s = solve_ivp(lambda t, y: [k*(1.0 + m0*np.exp(-3*t) - y[0])], (0, 4), [0.0], rtol=1e-11, atol=1e-14, dense_output=True)
    for t in (1, 2, 3):
        e = 1.0 + m0*np.exp(-3*t) - s.sol(t)[0]
        print('  k/H=%g t=%g  leftover/matter = %.4f   formula -3/(k-3) = %.4f' % (k, t, e/(m0*np.exp(-3*t)), -3/(k-3)))

Wf = lambda E: log(1+E) - E/(1+E)
print('T432 W in a0^2/(4 pi G): at E=1 %.5f ; mean over E=|sin| %.5f' % (Wf(1.0), quad(lambda t: Wf(np.sin(t)), 0, pi/2)[0]*2/pi))

print('T433 long waves: eta\'\' + 3H eta\' + 2(a0/c)^2 eta = 0, roots at a0/(cH) = 3/(2 sqrt2) = %.5f:' % (3/(2*sqrt(2))), np.roots([1, 3, 2*(9/8)]))
print('     short waves, amplitude losses 2H and 2H, mixing g: splitting of the two roots (0 only at g=0):')
for g in (0.0, 0.01, 0.5):
    w = np.linalg.eigvals(np.array([[-2, g], [-g, -2]], dtype=complex)); print('     g=%g  |split| = %.4f' % (g, abs(w[0]-w[1])))

print('T435 pair-meeting game with total density n: largest |imaginary part| of the eigenvalues at the interior rest point, random payoffs')
rng = np.random.default_rng(18); worst = 0; cnt = 0; sad = 0
while cnt < 2000:
    a, b, c, d = rng.normal(size=4); den = a-b-c+d; x = (d-b)/den
    if not 0 < x < 1: continue
    f = a*x + b*(1-x)
    if f <= 0: continue
    K = 1.0; n = (3*K/f)**2          # n' = n (n f - 3 K sqrt(n)) at rest: sqrt(n) f = 3K
    F = lambda x, n: np.array([x*(1-x)*n*((a*x+b*(1-x))-(c*x+d*(1-x))), n*(n*(x*(a*x+b*(1-x))+(1-x)*(c*x+d*(1-x))) - 3*K*np.sqrt(n))])
    J01 = 0.0                          # d x'/dn = x(1-x)(f1-f2)/n = 0 at the rest point
    J00 = x*(1-x)*n*den
    h = 1e-5*n; J11 = (F(x, n+h)[1]-F(x, n-h)[1])/(2*h); h = 1e-6; J10 = (F(x+h, n)[1]-F(x-h, n)[1])/(2*h)
    num01 = (F(x, n*1.01)[0]-F(x, n*.99)[0])/(0.02*n)
    worst = max(worst, abs(num01), abs(np.linalg.eigvals(np.array([[J00, J01], [J10, J11]])).imag).max()); cnt += 1
print('  2000 games: %.1e' % worst)

print('T439 lumps, one-frequency approximation, plateau height V0 = 1, field scale 1')
th = (np.arange(64)+.5)*pi/64; co = np.cos(th)
def lump(name, V, dV):
    A = np.linspace(0, 12, 1201); F1 = np.array([2*np.mean(dV(a*co)*co) for a in A]); Va = np.array([np.mean(V(a*co)) for a in A])
    def prof(w):
        U = lambda a: .25*w*w*a*a - np.interp(a, A, Va)    # rolls in this hill
        rhs = lambda r, y: [y[1], -2*y[1]/r + np.interp(abs(y[0]), A, F1)*np.sign(y[0]) - w*w*y[0]]
        ev0 = lambda r, y: y[0]; ev0.terminal = True
        ev1 = lambda r, y: y[1] - 1e-12 ; ev1.terminal = True; ev1.direction = 1
        def shoot(a0):
            s = solve_ivp(rhs, (1e-3, 80), [a0, 0.0], events=[ev0, ev1], rtol=1e-7, atol=1e-9, max_step=.5)
            return (1 if len(s.t_events[0]) else -1), s
        g = [a for a in A[1:] if U(a) > 0]
        if not g: return None
        lo = g[0]; hi = None
        for a in np.arange(lo+.02, 11.5, .25):
            if shoot(a)[0] > 0: hi = a; break
            lo = a
        if hi is None: return None
        for _ in range(28):
            mid = .5*(lo+hi)
            if shoot(mid)[0] > 0: hi = mid
            else: lo = mid
        s = shoot(hi)[1]; r, a, da = s.t, s.y[0], s.y[1]
        e = .25*da**2 + .25*w*w*a**2 + np.interp(a, A, Va)
        return np.trapezoid(4*pi*r*r*e, r) if hasattr(np, 'trapezoid') else np.trapz(4*pi*r*r*e, r), .5*(da**2).max(), hi
    best = None
    for w in np.arange(1.2, 1.41, .02):
        q = prof(w)
        if q and (best is None or q[0] < best[1][0]): best = (w, q)
    print('  %-14s least energy at w=%.2f (mass 1.414): E=%.1f, middle height %.2f, largest gradient energy/V0 = %.3f' % (name, best[0], *([best[1][0], best[1][2], best[1][1]])))
lump('tanh^2', lambda f: np.tanh(f)**2, lambda f: 2*np.tanh(f)/np.cosh(f)**2)
lump('1-exp(-f^2)', lambda f: 1-np.exp(-f*f), lambda f: 2*f*np.exp(-f*f))
lump('f^2/(1+f^2)', lambda f: f*f/(1+f*f), lambda f: 2*f/(1+f*f)**2)

print('T440 rest density (1-D)^b exp(bD), b = 1/noise. Flow to the cap goes like 1/integral of 1/density near the cap:')
for b in (.5, 1., 2.):
    print('  b=%g' % b, ['%.3g' % quad(lambda y: np.exp((1-b)*y - b*(1-np.exp(y))), log(e), log(.5))[0] for e in (1e-3, 1e-5, 1e-7)], 'finite: leaks' if b < 1 else 'grows without end: no leak')

print('T446 back-pressure P dW/dP - W against E - ln(1+E):', ['%.6f %.6f' % (E*E/(1+E)-Wf(E), E-log(1+E)) for E in (.08, 1., 5.)])
