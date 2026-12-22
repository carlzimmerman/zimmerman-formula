"""known answers + test galaxy. usage: w_test.py P|gauss|poisson fine"""
import sys, time, numpy as np
from w_law import *
kind = sys.argv[1]; fine = int(sys.argv[2]) if len(sys.argv) > 2 else 1; ok = lambda b: 'PASS' if b else 'FAIL'
H = Hball() if kind == 'P' else Hsoft(kind)
for u in (1e-4, .01, 1, 100): print('H', u, 1+H.f(np.array([u]))[0][0], 'weak const', (1+H.f(np.array([u]))[0][0])*u**.5)
u = np.array([.03, 2., 70.]); e = 1e-4; k = lambda u: u*H.f(u)[0]
print('derivatives', H.f(u)[1]/((k(u*(1+e))-k(u*(1-e)))/(2*e*u)), H.f(u)[2]/((H.f(u*(1+e))[1]-H.f(u*(1-e))[1])/(2*e)))
def run(B, eta, X, size, HH=H, lout=(0, 2, 4), f=fine):
    if kind == 'P': return X, Ball(B, X, eps=.05*size, fine=f).full(HH, eta, lout)
    S = Soft(B, kind, h=.07/f, lo=np.log(size)-(4.5 if len(lout) > 1 else 3.), hi=np.log(X[-1])+4.); ix = np.where((S.x > X[0]*.99) & (S.x < X[-1]*1.01))[0]; return S.x[ix], S.full(HH, eta, ix, lout)
t = time.time()
a = .003; B = Body(SX, [0], [np.interp(np.log(SX), np.log(SX*a), sersic3(4))], rmax=9., rmin=3e-8)
X = np.exp(np.arange(-1., 4.6, .5)); 
def point(HH, lab):
    x, r = run(B, 1., X, a, HH, (0,)); y = x**-2.; e = 1e-5; dm = (nuk((x*(1+e))**-2.)-nuk((x*(1-e))**-2.))/(2*e*x); q = 4*np.pi*x**2*r[0]/dm
    print(lab, 'x', np.round(x[::max(1, len(x)//10)], 2), 'density/point-mass law', np.round(q[::max(1, len(x)//10)], 4)); return np.abs(q[(x > .5)]-1).max()
v = point(H, 'compact round'); print('point mass', ok(v < .02), 'worst %.4f' % v)
if kind == 'P': v = point(Hball(weak=.5), 'wrong H'); print('wrong H must fail:', ok(v > .1), 'worst %.4f' % v)
print('time', time.time()-t, flush=True)
R = np.array([3., 6., 12., 25.]); B = oblate(4, .4, .6); own = [np.interp(np.log(SX), B.lx, g)/SX**3 for g in B.g]
g = SX > 1e-3; o = project(SX[g], B.ls[:3], [q[g] for q in own[:3]], R)
X = np.exp(np.arange(np.log(.01), np.log(3000.), .2/1.2)); x, r = run(B, 1., X, .4)
e = project(x, (0, 2, 4), r, R)
print('own   DS', o[2], 'A', o[3]); print('extra DS', e[2], 'A', e[3]); print('TEST GALAXY', kind, 'fine', fine, 'A/DS', np.round((o[3]+e[3])/(o[2]+e[2]), 5), 'without l=4', np.round((project(SX[g], (0, 2), [q[g] for q in own[:2]], R)[3]+project(x, (0, 2), r[:2], R)[3])/(o[2]+e[2]), 5))
print('time', time.time()-t, flush=True)
class N1:                                                          # H = 1 everywhere, in this window
    C = H.C; ball = H.ball
    def f(s, u): return 1+0*u, 1+0*u, 0*u
R = .4*np.array([1, 3, 10, 30., 60.]); x, r = run(B, 1., X, .4, N1()); e = project(x, (0, 2, 4), r, R); o = project(SX[g], B.ls[:3], [q[g] for q in own[:3]], R)
print('H=1 A/own A at 1,3,10,30,60 half-light radii', np.round(e[3]/o[3], 4), 'DS', np.round(e[2]/o[2], 4), ok(np.abs(e[3]/o[3]-1)[:4].max() < .02)); print('time', time.time()-t)
