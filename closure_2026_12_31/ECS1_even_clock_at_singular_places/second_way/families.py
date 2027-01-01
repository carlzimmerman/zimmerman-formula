"""families.py : slices whose inner end is p itself (arc-length way).
 A(P0): starts on the FIRST light ray from p at a tiny shell r0 with R^2 n(R) = P0 there (P0>0: rising side; P0<0 = along the past light cone, handled by Am)
 B(r0): starts on the slowly widening cylinder R = 1.5 m(r), leaves it outwards just after shell r0
 L(r0,x,P0): starts close to the later rays from p (hugging R=2m(r)) """
import numpy as np
from scipy.optimize import brentq
from arc import *
from local_n3 import roots
from q3b_rays import start_r
def Pof(R, chi, v): return R*R*(np.sinh(chi)-v*np.cosh(chi))
def chi_from_P(p, v):
    """sinh - v cosh = p  (v<1 or v>=1), the root with dR/ds>0 : cosh - v sinh = +sqrt(1-v^2+p^2)"""
    E = np.sqrt(1-v*v+p*p)
    if p >= 0: sh = (p+v*E)/(1-v*v)
    else: sh = (v*v-p*p)/(v*E-p)
    return np.arcsinh(sh)
def ray_point(cl, r0):
    if cl.n < 3:
        # leading form R=del=c^(2/3) r^(1+2n/3)
        R0 = cl.c**(2/3)*r0**(1+2*cl.n/3.0); d0 = R0
    else:
        beta = cl.c**(1/3)/np.sqrt(cl.F0); w = roots(beta)['N1']; z = cl.c**(1/3)*w
        R0 = z*z*r0**3; d0 = cl.ts0*(cl.c-z**3)*r0**3
    return R0, d0, start_r(cl, R0, d0)
def famA(cl, P0, r0=None, rtol=1e-12, **kw):
    """P0 > 0. returns finish() dict"""
    if r0 is None: r0 = 1e-6*cl.b
    R0, d0, r = ray_point(cl, r0)
    v = np.sqrt(cl.F(r)/R0); chi = chi_from_P(P0/R0**2, v)
    y = [d0, np.log(R0), chi, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0]
    code, y, r, out, se, ns = integ(cl, y, r, 1, rtol=rtol, **kw)
    if code != 1: return dict(code=code, T=np.nan, y=y, r=r, out=out)
    res = finish(cl, y, want_N=False); res['code'] = res.get('code', 1); res['out'] = out; res['y'] = y; return res
def famAm(cl, P0, r0=None, rtol=1e-12, **kw):
    """P0 < 0 at p: slice leaves p along the past light cone (ingoing ray reaching p)."""
    if r0 is None: r0 = 1e-6*cl.b
    # ingoing ray into p, leading form R = -del (n<3)
    if cl.n < 3:
        R0 = cl.c**(2/3)*r0**(1+2*cl.n/3.0); d0 = -R0
    else:
        beta = cl.c**(1/3)/np.sqrt(cl.F0)
        # q = -1/(1+v): (2/3) beta (1-w^3)/w^2 (1+1/(beta w)) + 1 = 0, w>1
        w = brentq(lambda w: (2/3)*beta*(1-w**3)/w**2*(1+1/(beta*w))+1, 1+1e-12, 50.0); z = cl.c**(1/3)*w
        R0 = z*z*r0**3; d0 = cl.ts0*(cl.c-z**3)*r0**3
    r = start_r(cl, R0, d0); v = np.sqrt(cl.F(r)/R0); chi = chi_from_P(P0/R0**2, v)
    y = [d0, np.log(R0), chi, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0]
    code, y, r, out, se, ns = integ(cl, y, r, 1, rtol=rtol, **kw)
    if code != 1: return dict(code=code, T=np.nan, y=y, r=r, out=out)
    res = finish(cl, y, want_N=False); res['code'] = res.get('code', 1); res['out'] = out; res['y'] = y; return res
# ---- family B
def cyl_state(cl, r0, x, chi=np.arctanh(np.sqrt(0.75))):
    """point at shell r0 with R = x m(r0), boost chi"""
    m = cl.m(r0); R = x*m; tau = R**1.5/(1.5*np.sqrt(2*m)); d = cl.lag(r0)-tau
    return [d, np.log(R), chi, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0]
def launch(cl, r0, x, rtol=1e-12, **kw):
    """+1 if the slice leaves outwards (reaches the surface with R > 2.2 m... or the vacuum and T finite), -1 if it falls to R->0"""
    y = cyl_state(cl, r0, x)
    return integ(cl, y, r0, 1, rtol=rtol, **kw)
def slow_x(cl, r0, rtol=1e-11):
    """R/m on the slow cylinder at shell r0 (boundary between leaving outwards and falling in), chi fixed to the leading value.
    Judged by R/(2m) passing 1.3 (out) or R/m under 1 (in) or by the surface separatrix"""
    def side(x):
        y = cyl_state(cl, r0, x); r = r0
        # integrate in pieces, test R/m
        for k in range(100000):
            code, y, r, out, se, ns = integ(cl, y, r, 1, sigmax=1.0, rtol=rtol)
            R = np.exp(y[1])
            if code == 1:
                sh, ch, v = np.sinh(y[2]), np.cosh(y[2]), np.sqrt(2/R); E = ch-v*sh
                S = (1.5-R)*np.sqrt(R*R+R+0.75)/R**2
                return E-S
            q = R/cl.m(r)
            if q > 3.0: return 1.0
            if q < 1.0 or code in (3, 5): return -1.0
        return 0.0
    return side
