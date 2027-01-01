"""arc.py : python side of arc.c (slices followed by arc length in the (t,R) plane)"""
import ctypes, numpy as np, os
from ltb import *
_l = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libarc.dylib'))
_dp = ctypes.POINTER(ctypes.c_double); _lp = ctypes.POINTER(ctypes.c_long)
_l.integ.argtypes = [ctypes.c_int, ctypes.c_double, ctypes.c_int, _dp, _dp, ctypes.c_int] + [ctypes.c_double]*4 + [ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_long, _dp, ctypes.c_long, ctypes.c_long, _lp, _dp, _lp]
_l.ray.argtypes = [ctypes.c_int, ctypes.c_double, ctypes.c_int, _dp, _dp, ctypes.c_int, ctypes.c_int] + [ctypes.c_double]*4 + [ctypes.c_long, _dp, ctypes.c_long, ctypes.c_long, _lp, _lp]
_l.shell_of.argtypes = [ctypes.c_int]+[ctypes.c_double]*4; _l.shell_of.restype = ctypes.c_double
COL = dict(sig=0, d=1, R=2, chi=3, r=4, v=5, FR=6, Mn=7, Mr=8, N=9, J=10, s=11, V=12)

def integ(cl, y, r, dir=1, vac=0, sigmax=1e9, rstop=None, Rstop=0.0, chimax=300.0, throat=0, rtol=1e-12, hmax=0.25, maxsteps=5000000, maxout=0, stride=1):
    y = np.array(y, float); rg = ctypes.c_double(r)
    if rstop is None: rstop = cl.b if dir > 0 else 0.0
    out = np.zeros((max(maxout, 1), 13)); no = ctypes.c_long(0); se = ctypes.c_double(0); ns = ctypes.c_long(0)
    code = _l.integ(cl.n, cl.b, vac, y.ctypes.data_as(_dp), ctypes.byref(rg), dir, sigmax, rstop, Rstop, chimax, throat, rtol, hmax, maxsteps,
                    out.ctypes.data_as(_dp) if maxout else None, maxout, stride, ctypes.byref(no), ctypes.byref(se), ctypes.byref(ns))
    return code, y, rg.value, out[:no.value] if maxout else None, se.value, ns.value

def ray(cl, d, R, r, e=1, dirt=1, vac=0, lmax=1e9, rstop=None, Rstop=0.0, rtol=1e-12, maxsteps=200000, maxout=0, stride=1):
    y = np.array([d, np.log(R), 0.0]); rg = ctypes.c_double(r)
    if rstop is None: rstop = cl.b if dirt > 0 else 0.0
    out = np.zeros((max(maxout, 1), 6)); no = ctypes.c_long(0); ns = ctypes.c_long(0)
    code = _l.ray(cl.n, cl.b, vac, y.ctypes.data_as(_dp), ctypes.byref(rg), e, dirt, lmax, rstop, Rstop, rtol, maxsteps,
                  out.ctypes.data_as(_dp) if maxout else None, maxout, stride, ctypes.byref(no), ctypes.byref(ns))
    return code, y, rg.value, out[:no.value] if maxout else None, ns.value

def centre_start(cl, tauc, eps=1e-5):
    """regular centre whose own time is tauc before ts(0)"""
    H = (2.0/3.0)/tauc; R0 = eps/H
    a = (tauc/cl.ts0)**(2.0/3.0)
    y = [-tauc+0.5*H*R0*R0, np.log(R0), H*R0, 0.5*H*H*R0**3, 0.5*H*H*R0**3, 1+0.25*(H*R0)**2, 0.5*(H*R0)**2, R0, R0**3/3]
    return y, R0/a

def finish(cl, y, want_N=True):
    """surface -> infinity. y at the surface (outgoing E>0 assumed unless throat)"""
    R = np.exp(y[1]); v = np.sqrt(2.0/R); sh, ch = np.sinh(y[2]), np.cosh(y[2])
    nR = sh-v*ch; E = ch-v*sh; C = -R*R*nR
    res = dict(Rb=R, C=C, E=E, chib=y[2], tb=y[0], Mn=y[3], Mr=y[4], s=y[7], V=y[8])
    if E <= 0:
        # follow the vacuum part through the throat by arc length
        code, y2, _, _, _, _ = integ(cl, y, 1.0, 1, vac=1, rstop=max(6.0, 3*R), sigmax=400.0)
        R2 = np.exp(y2[1]); res['throat'] = True
        if code != 1: res['T'] = np.nan; res['code'] = code; return res
        Phi, PhiC = vac_Phi(R2, C); res['T'] = y2[0]+Phi
        y = y2; R = R2; v = np.sqrt(2.0/R); sh, ch = np.sinh(y[2]), np.cosh(y[2]); E = ch-v*sh
    else:
        if C < CMAX and R < 2.5 and C > 0:
            rts = np.roots([1, -2, 0, 0, C*C]); rts = rts[np.abs(rts.imag) < 1e-10].real
            if len(rts) and R < rts.max(): res['T'] = np.nan; res['code'] = 'band'; return res
        Phi, PhiC = vac_Phi(R, C); res['T'] = y[0]+Phi
    if want_N:
        I = -PhiC     # int dR/(R^2 E^3)
        N = y[5]; Ns = y[6]*ch/R
        Es = 1/R**2-2*C*C/R**5
        # N = A E (1+g I);  Ns = A (Es (1+g I) - g/(R^2 E))   (d/ds of I = -E/(R^2E^3))
        # unknown A, Ag
        M = np.array([[E, E*I], [Es, Es*I-1/(R*R*E)]])
        A, Ag = np.linalg.solve(M, [N, Ns])
        res['Nc'] = 1.0/A; res['dCdT'] = Ag/A
    return res

def regular(cl, tauc, eps=1e-5, rtol=1e-12, **kw):
    y, r = centre_start(cl, tauc, eps)
    code, y, r, out, se, ns = integ(cl, y, r, 1, rtol=rtol, **kw)
    if code != 1: return dict(code=code, T=np.nan, y=y, r=r, out=out, ns=ns)
    res = finish(cl, y); res['code'] = res.get('code', 1); res['out'] = out; res['ns'] = ns; res['y'] = y
    return res
