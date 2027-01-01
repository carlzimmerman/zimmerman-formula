"""ECS3 known answers K1 to K6 (section 4 of the frozen page)."""
import numpy as np
from ecs3_lib import *
from ecs3_cold import Cold
from ecs3_radial import Radial, ray_x
from scipy.special import gamma

ok_all = True
def line(name, got, want, tol, rel=True):
    global ok_all
    d = abs(got-want)/(abs(want) if rel else 1.0)
    ok = d <= tol; ok_all &= ok
    print('   %-58s got %.12g   known %.12g   off %.1e   %s' % (name, got, want, d, 'ok' if ok else 'MISSED'))

print('K1 flat space, a slice hung on a point with C = 1 (own run, out from r = 1e-4; T - r is the part inside)')
def flat(l, Y):                     # t, r, n by arc length: dt/dl = n, dr/dl = sqrt(1+n^2), r^2 n fixed
    t, r = Y; n = 1/r**2
    return [n, np.sqrt(1+n*n)]
r0 = 1e-4
sol = ode(flat, 0, 400.0, [r0*(1-r0**4/10), r0])
t, r = sol.y[:, -1]
line('T/sqrt(C), slice followed', t+vac_T(r, 1/r**2, 0.0), gamma(0.25)**2/(4*np.sqrt(np.pi)), 1e-6)
line('T/sqrt(C), integral only', r0+vac_T(r0, 1/r0**2, 0.0), 1.8540746773, 1e-6)

print('K2 a hole born from a thin shell of light of mass 1: slices with a smooth centre, late')
S = Radial([(0.0, 1.0, 0.0)])
Ts, Cs, Ns = [], [], []
for d in (1e-5, 1e-6, 1e-7, 1e-8):
    h = 1e-30
    T, C = S.far(0.0, CMAX*(1+d)+1j*h, 0.5)
    Ts.append(T.real); Cs.append(C.real); Ns.append(-h/T.imag)
line('C of the last slice', Cs[-1], CMAX, 1e-3)
line('time for the centre to slow by e', (Ts[-1]-Ts[-2])/np.log(Ns[-2]/Ns[-1]), 3*np.sqrt(6)/4, 1e-3)
out, v, Y = S.run(0.0, CMAX*(1+1e-9), 0.5, vend=60.0, dense=True)
rr = out[0][0].sol(np.linspace(0, 60, 6001))[0]
i = np.argmin(np.abs(np.gradient(rr)))
line('radius where the late slice lingers', rr[i], 1.5, 1e-3)

print('K3 cold clouds: far time at which p is met')
for n, want in ((3, 328.138928773), (2, 290.992618193)):
    line('n = %d, b = 100' % n, Cold(n, 100).T(1e-12), want, 1e-6)

print('K4 cold clouds n = 3: the centre\'s rate falls as (own time left)^s')
for b, want in ((100, 0.06640), (1000, 0.00517)):
    c = Cold(3, b)
    N1, N2 = c.rate(1e-8), c.rate(1e-10)
    meas = np.log(N1/N2)/np.log(100.0)
    R, n, tau, sol = c.slice_(1e-14)
    r = np.exp(sol.t); k = np.argmin(abs(r/b-3e-3))
    mu = 2*c.m(r[k])/sol.y[0, k]; nn = sol.y[1, k]/sol.y[0, k]**2
    line('b = %d, slices' % b, meas, want, 1e-2)
    line('b = %d, formula s(s+1) = r^2 q/(1-mu+k^2), q with S' % b, s_cold(mu, nn), want, 1e-2)
    line('b = %d, slices against formula' % b, meas, s_cold(mu, nn), 1e-2)
    print('      depth %.9f  tilt %.9f' % (mu, nn))
    print('      the closed form written on the frozen page (S left out) gives %.6f: off by %.1f per cent, see DEPARTURES' %
          (s_no_pressure(mu, nn*nn), 100*abs(s_no_pressure(mu, nn*nn)/meas-1)))

print('K5 no gas')
r = region1(1e-300)
line('p\'s past cone at y', r['c'], -2.0, 1e-8)
line('shift there', r['kap'], 1.0, 1e-8)
from ecs3_tables import region2A
t2 = region2A(1.0)
line('first light cone at y', t2['yinf'], 0.0, 1e-8, rel=False)

print('K6 straight rays of m = lambda v: a bundle of rays followed out of a small place')
for lam in (1/32., 1/20., 1/17.):
    f = lambda lv, Y: [1-Y[0]*(0.5-lam*Y[0])]          # d ln(v/r)/d ln v with Y = v/r ... as x' = x(1 - x f/2)
    g = lambda lv, Y: [Y[0]*(1-Y[0]*(0.5-lam*Y[0]))]
    # v/r falls to the first root going back in time and rises to the second going forward
    b1 = ode(g, 0.0, -3000.0, [4.0], rtol=1e-13).y[0, -1]
    b2 = ode(g, 0.0, 3000.0, [4.0], rtol=1e-13).y[0, -1]
    lo, hi = ray_x(lam)
    line('lambda = %.5f, one end' % lam, b1, min((lo, hi), key=lambda q: abs(q-b1)), 1e-6)
    line('lambda = %.5f, other end' % lam, b2, min((lo, hi), key=lambda q: abs(q-b2)), 1e-6)
# the largest lambda with a ray: x f/2 = 1 must have a root
def has(lam):
    x = np.linspace(0.5, 60, 2000001)
    return np.max(x*(0.5-lam*x)) > 1
a, b = 0.05, 0.07
for _ in range(40):
    m = 0.5*(a+b)
    if has(m): a = m
    else: b = m
line('largest lambda that lets light out', a, 1/16., 1e-6)
print('ALL KNOWN ANSWERS %s' % ('MET' if ok_all else 'NOT MET'))
