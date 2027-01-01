"""The slowly widening cylinder from p (quasi-static expansion, iterated): x=R/m and chi as functions of the shell r; its rest mass; its flux."""
import numpy as np
from scipy.interpolate import CubicSpline
from ltb import *
def manifold(cl, r, nit=5):
    """r: increasing grid. unknown v^2=2m/R and th; equations  1 - v th = dlnR/dsig = e1,  (F_R+3v^2)/(2v)-2 th = dchi/dsig = e2"""
    lr = np.log(r); F = cl.F(r); dF = cl.dF(r); lag = cl.lag(r); dts = cl.dts(r)
    v2 = np.full(len(r), 4.0/3.0); th = np.full(len(r), np.sqrt(0.75)); hist = []
    for it in range(nit):
        v = np.sqrt(v2); R = F/v2; tau = R**1.5/(1.5*np.sqrt(F)); g = dF/(3*F)+(2.0/3.0)*dts/tau     # R'/R
        FR = dF/(R*g)
        drds = 1.0/g                                       # dr/dsig = R/R'
        lnR = CubicSpline(lr, np.log(R)); chi = CubicSpline(lr, np.arctanh(th))
        e1 = lnR(lr, 1)/r*drds; e2 = chi(lr, 1)/r*drds
        v2n = (4*(1-e1)+2*v*e2-FR)/3.0; vn = np.sqrt(v2n); thn = (1-e1)/vn
        hist.append(np.max(np.abs(v2n-v2))); v2, th = v2n, thn
    R = F/v2; ch = 1/np.sqrt(1-th**2); sh = th*ch
    return dict(r=r, x=2/v2, chi=np.arctanh(th), th=th, ch=ch, R=R, v=np.sqrt(v2), P=R*R*(sh-np.sqrt(v2)*ch), hist=hist, d=lag-R**1.5/(1.5*np.sqrt(F)), e1=e1, FR=FR)
def rest_inner(cl, man, rmax):
    """(1/..) int dm/cosh chi from p to rmax"""
    r = man['r']; f = 0.5*cl.dF(r)/man['ch']
    s = CubicSpline(r, f); return float(s.integrate(r[0], rmax))+0.5*cl.F(r[0])*0.5/1.0*1.0
if __name__ == '__main__':
    from famB import *
    for n, b in ((2, 100.), (3, 100.)):
        cl = Cloud(n, b)
        for NN, nit in ((401, 4), (401, 5), (801, 5), (801, 6), (1601, 5)):
            r = np.geomspace(1e-4*b, b*(1-1e-12), NN); M = manifold(cl, r, nit)
            sx = CubicSpline(np.log(r), M['x']); sc = CubicSpline(np.log(r), M['chi'])
            print('n=%d b=%g grid %d its %d: last change %.1e ; x(r/b=1e-3,.01,.1,.25,.5,.75,.9,1)='%(n, b, NN, nit, M['hist'][-1]), ' '.join('%.7f'%sx(np.log(q*b)) for q in (1e-3, .01, .1, .25, .5, .75, .9, 1-1e-12)), ' rest mass (r<b) %.7f'%rest_inner(cl, M, r[-1]))
        # check against followed slices
        for r0, r1 in ((20., 22.), (40., 43.), (60., 64.)) if n == 2 else ((20., 25.), (40., 45.), (60., 64.)):
            xs = xstar(cl, r0, 1e-12); y = cyl_state(cl, r0, xs)
            o = integ(cl, y, r0, 1, rstop=r1, rtol=1e-12, maxout=200000); q = o[3]
            k = -1; xx = q[k, 2]/cl.m(q[k, 4])
            print('     followed from r0=%g to r=%.4f: R/m=%.7f chi=%.7f ; expansion %.7f %.7f'%(r0, q[k, 4], xx, q[k, 3], sx(np.log(q[k, 4])), sc(np.log(q[k, 4]))))
