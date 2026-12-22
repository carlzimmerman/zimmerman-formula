"""Part 2: known answers and test galaxy. usage: w_ptest.py m h"""
from w_peak import *
import time
m = float(sys.argv[1]); m = int(m); h = float(sys.argv[2]); t0 = time.time(); E = EU(m); print('m', m, 'h', h, 'weak constants', E.weak, 'join of series and transform at ln u = -10', E.join, 'transform tail', E.tail)
print('e(u) at 1e-4 .01 1 100', E.f(np.array([1e-4, .01, 1, 100]))[0])
if m == 0: u = np.array([1e-3, .1, 1, 10.]); H = Hsoft('gauss'); print('against the gauss window of HFL2', (E.f(u)[0]+E.f(u)[1]/2)/H.f(u/C0)[0])
p = np.linspace(.5, .97, 9); print('T(p), real p', np.round(E.T(p).real, 4))
a = .003; B = Body(SX, [0], [np.interp(np.log(SX), np.log(SX*a), sersic3(4))], rmax=9., rmin=3e-8); S = Peak(B, h, np.log(a)-3, np.log(90)+4); ix = pick(S, .37, 90, round(.5/h)); x = S.x[ix]; e = 1e-5
r = S.full(E, 1., ix, (0,))[0]; print('compact round: x', np.round(x, 2), 'density / point-mass law', np.round(4*np.pi*x**2*r/((nuk((x*(1+e))**-2.)-nuk((x*(1-e))**-2.))/(2*e*x)), 4), flush=True)
R = np.array([3., 6., 12., 25.]); g = SX > 1e-3
for lm in (8, 12):
    B = oblate(4, .4, .6, lmax=lm); own = [np.interp(np.log(SX), B.lx, q)[g]/SX[g]**3 for q in B.g[:3]]; o = project(SX[g], (0, 2, 4), own, R); S = Peak(B, h, np.log(.4)-4.5, np.log(3000)+4); ix = pick(S, .01, 3000, round(.16/h)); r = S.full(E, 1., ix)
    e = project(S.x[ix], (0, 2, 4), r, R); print('TEST GALAXY m', m, 'multipoles to', lm, 'A/DS', np.round((o[3]+e[3])/(o[2]+e[2]), 4), 'extra DS', e[2], 'extra A', e[3], round(time.time()-t0), flush=True)
r = S.full(Newt(), 1., ix); R = .4*np.array([1, 3, 10, 30.]); e = project(S.x[ix], (0, 2, 4), r, R); o = project(SX[g], (0, 2, 4), own, R); print('e = 1, m = 0 (Newton): A/own A at 1,3,10,30 half-light radii', np.round(e[3]/o[3], 4), 'DS', np.round(e[2]/o[2], 4), round(time.time()-t0))
