"""Where does family B cross the first light ray from p, and is A (and the continuum) on one side of it all the way?"""
import numpy as np, sys
from scipy.interpolate import interp1d
from q4_main import setup, solveA, solveB
from families import *
from famB import *
import planeTC as pt
for n in (2, 3):
    cl, Tp, Cp, _ = setup(n, 100.)
    R0, d0, r00 = ray_point(cl, 1e-6*cl.b); ro = ray(cl, d0, R0, r00, rtol=1e-12, maxout=200000)
    o = ro[3]; fr = None
    # which column of the ray output is the shell label?
    for j in range(o.shape[1]):
        if abs(o[-1, j]-cl.b) < 1e-3*cl.b and o[0, j] < 1e-3*cl.b: fr = j
    lr = np.log(o[:, fr]); dr = o[:, 0]; ok = np.append(np.diff(lr) > 1e-13, True); lr, dr = lr[ok], dr[ok]; lr[-1] = np.log(cl.b)
    assert abs(dr[-1]-ro[1][0]) < 1e-9
    dray = interp1d(lr, dr, kind='cubic')
    print('n=%d b=100: first ray leaves the cloud at R=%.6f, t-ts(0)=%.6f'%(n, np.exp(ro[1][1]), ro[1][0]))
    for dT in (1., 10., 100.):
        P, A = solveA(cl, Tp+dT); A = famA(cl, P, maxout=400000, hmax=0.05); a = A['out']; g = (a[:, 4] > 2e-6*cl.b)
        diff = a[g, 1]-dray(np.log(a[g, 4])); i = np.argmax(diff)
        r0, B = solveB(cl, Tp+dT); B = famB(cl, r0, maxout=400000, hmax=0.02); c = B['out']; db = c[:, 1]-dray(np.log(np.minimum(c[:, 4], cl.b)))
        k = np.nonzero((db[:-1] > 0) & (db[1:] <= 0))[0]; 
        if len(k):
            j = k[0]; f = db[j]/(db[j]-db[j+1]); txt = 'inside the cloud, at shell r=%.4f, R=%.4f'%(c[j, 4]+f*(c[j+1, 4]-c[j, 4]), c[j, 2]+f*(c[j+1, 2]-c[j, 2]))
        else:
            # outside: the ray dt = dR/(1-sqrt(2/R)), the slice t = T - Phi(R,C)
            te, Re = ro[1][0], np.exp(ro[1][1]); F = lambda R: R+2*np.sqrt(2*R)+4*np.log(np.sqrt(R/2)-1)
            h = lambda R: (Tp+dT-vac_Phi(R, B['C'])[0])-(te+F(R)-F(Re))
            Rc = brentq(h, Re*(1+1e-9), 1e6, xtol=1e-9); txt = 'outside the cloud, at R=%.4f'%Rc
        print('   T-T_p=%-4g A minus ray at the same shell: never above %.0e (interpolation noise), at the surface %.4g ;  B is later than the ray near p and crosses it once, %s (surface at R_b=%.4f)'%(dT, max(diff[i], 1e-12), diff[-1], txt, B['Rb']))
