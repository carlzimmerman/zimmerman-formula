"""Q1: even ball b=10, regular-centre slices; arc-length way and volume way"""
import numpy as np
from scipy.optimize import brentq
from arc import *
import volmax as vm
cl = Cloud(0, 10.0)
print('ts(0)=%.9f  C_max=3sqrt3/4=%.12f  e-fold expected for the bare hole 3sqrt6/4=%.9f'%(cl.ts0, CMAX, 3*np.sqrt(6)/4))
print('--- arc-length way: family by the centre time'); rows = []
for f in (1.0, 0.8, 0.6, 0.5, 0.4, 0.35, 0.3, 0.27, 0.25, 0.24, 0.23, 0.22, 0.21, 0.2):
    q = regular(cl, f*cl.ts0, rtol=1e-12)
    print('t_c/ts %.4f  T %.6f C %.9f Rb %.6f E_b %.5f Nc %.6e code %s %s'%(1-f, q['T'], q['C'] if 'C' in q else np.nan, q.get('Rb', np.nan), q.get('E', np.nan), q.get('Nc', np.nan), q['code'], 'throat' if q.get('throat') else ''))
print('--- limit: centre time at which C falls to C_max')
def dC(f, rt=1e-13, eps=1e-5):
    y, r = centre_start(cl, f*cl.ts0, eps)
    code, y, r, out, se, ns = integ(cl, y, r, 1, rtol=rt)
    R = np.exp(y[1]); return -R*R*(np.sinh(y[2])-np.sqrt(2/R)*np.cosh(y[2]))-CMAX, R, y
for rt, eps in ((1e-10, 1e-5), (1e-11, 1e-5), (1e-12, 1e-5), (1e-13, 1e-5), (1e-13, 1e-4)):
    f0 = brentq(lambda f: dC(f, rt, eps)[0], 0.05, 0.2, xtol=1e-15, rtol=1e-15)
    c0, R0, y0 = dC(f0, rt, eps)
    print('rtol %.0e eps %.0e : limiting t_c/ts = %.11f (1-: %.11f), t_c=%.9f, surface radius R_b=%.9f, T there %s'%(rt, eps, 1-f0, f0, (1-f0)*cl.ts0, R0, 'inf'))
fl = f0
print('--- approach to the limit: 1-t_c/ts = f0(1+2^-k)')
last = None
for k in range(2, 32, 3):
    f = fl*(1+2.0**-k)
    q = regular(cl, f*cl.ts0, rtol=1e-13)
    s = ''
    if last is not None:
        dT = q['T']-last['T']
        s = ' efold(Nc) %.7f efold(C-Cm) %.7f'%(-dT/np.log(q['Nc']/last['Nc']), -dT/np.log((q['C']-CMAX)/(last['C']-CMAX)))
    print('k %2d T %.6f C-Cmax %.6e Nc %.6e Rb %.8f dt_c*ts %.3e%s'%(k, q['T'], q['C']-CMAX, q['Nc'], q['Rb'], (f-fl)*cl.ts0, s)); last = q
# smallest radius on the vacuum part, and where the slice lingers
q = regular(cl, fl*(1+2.0**-40)*cl.ts0, rtol=1e-13)
print('length of vacuum part within 1%% of R=3/2 grows like T: at T=%.3f'%q['T'])
print('=== volume way: T given, Newton on the discretised volume')
from scipy.interpolate import interp1d
for Tv in (0.0, 5.0, 10.0, 20.0, 30.0):
    res = []
    for N in (200, 400, 800, 1600):
        r = vm.mesh(cl.b, 50.0, N)
        # continuation in the centre time from an early slice
        if not res:
            f = 1.0; d = np.full(N+1, -cl.ts0); C = 2.0
            d, C, inf = vm.solve(cl, r, d, C, 'd0', -cl.ts0)
            Tn = inf['T']
            while Tn < Tv-1e-12:
                Tn = min(Tn+1.0, Tv)
                d, C, inf = vm.solve(cl, r, d, C, 'T', Tn)
            d, C, inf = vm.solve(cl, r, d, C, 'T', Tv)
        else:
            d = interp1d(res[-1][0], res[-1][1], kind='cubic')(r)
            d, C, inf = vm.solve(cl, r, d, res[-1][2], 'T', Tv)
        # centre's lapse from the same linear system: small change of T
        h = 1e-4
        dp, _, _ = vm.solve(cl, r, d, C, 'T', Tv+h); dm, _, _ = vm.solve(cl, r, d, C, 'T', Tv-h)
        res.append((r, d, C, d[0]/cl.ts0, (dp[0]-dm[0])/(2*h), inf['Rb'], inf['conv']))
    a = [x[3] for x in res]; c = [x[2] for x in res]; l = [x[4] for x in res]; Rb = [x[5] for x in res]
    ex = lambda u: u[-1]+(u[-1]-u[-2])/3
    # arc way at the same T
    g = brentq(lambda f: regular(cl, f*cl.ts0, rtol=1e-13)['T']-Tv, fl*(1+1e-13), 1.0, xtol=1e-16, rtol=1e-15)
    q = regular(cl, g*cl.ts0, rtol=1e-13)
    print('T=%5.1f  1-t_c/ts: %s -> %.10f [arc %.10f] ratio %.2f | C %.10f [arc %.10f] | Nc %.6e [arc %.6e] | Rb %.7f [%.7f]'%(Tv, ' '.join('%.8f'%(-x) for x in a[-2:]), -ex(a), g, (a[-2]-a[-3])/(a[-1]-a[-2]), ex(c), q['C'], ex(l), q['Nc'], ex(Rb), q['Rb']))
