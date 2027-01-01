"""All zero-K slices from infinity at a given T: choose C, come in from infinity through the vacuum, cross the surface, follow the slice
inwards through the matter and see where it ends.  Arc-length way (throats allowed)."""
import numpy as np, sys
from scipy.optimize import brentq
from families import *
from famB import famB, xstar
def Rsurf(cl, d): 
    t = cl.lagb-d
    return (1.5*np.sqrt(2.0)*t)**(2/3) if t > 0 else 0.0
def start_far(T, C, R1):
    """point of the vacuum slice (T,C) at R=R1 (E>0)"""
    Phi, _ = vac_Phi(R1, C, R1=R1*1.0000001)
    sh, E = ext_boost(R1, C); return [T-Phi, np.log(R1), np.arcsinh(sh), 0, 0, 0, 0, 0, 0]
def to_surface(cl, T, C, rtol=1e-12):
    """first meeting of the slice (T,C), coming from far outside, with the cloud's surface. None if it never meets it (ends on R=0 in vacuum or runs for ever)"""
    R1 = max(3*cl.b, 3*abs(T)+50, 10*np.sqrt(abs(C)))
    y = start_far(T, C, R1)
    g = lambda y: np.exp(y[1])-Rsurf(cl, y[0])
    if g(y) < 0: return None
    for k in range(400000):
        ds = 0.02
        code, y2, _, _, _, _ = integ(cl, y, 1.0, -1, vac=1, sigmax=ds, rstop=1e99, Rstop=1e-12, rtol=rtol)
        if code == 2: return None
        if g(y2) <= 0:
            f = lambda s: g(integ(cl, y, 1.0, -1, vac=1, sigmax=s, rstop=1e99, rtol=rtol)[1]) if s > 0 else g(y)
            s0 = brentq(f, 0.0, ds, xtol=1e-15)
            return integ(cl, y, 1.0, -1, vac=1, sigmax=max(s0, 1e-16), rstop=1e99, rtol=rtol)[1]
        y = y2
    return None
RLOW = 1e-3
def inward_y(cl, y, rtol=1e-12, rlow=None, chimax=1e7, **kw):
    if rlow is None: rlow = RLOW
    y = list(y); y[3:] = [0.0]*6
    return integ(cl, y, cl.b, -1, rtol=rtol, rstop=rlow*cl.b, Rstop=1e-13, chimax=chimax, **kw)
def logP10(R, chi, v):
    if abs(chi) < 30:
        p = R*R*(np.sinh(chi)-v*np.cosh(chi)); return np.log10(abs(p)+1e-300), np.sign(p)
    s = np.sign(chi)
    return (2*np.log(R)+abs(chi)-np.log(2.0)+np.log(abs(s-v)))/np.log(10), np.sign(s-v)
def describe(cl, o):
    code, y, r, out, se, ns = o
    R = np.exp(y[1]); m = cl.m(r); v = np.sqrt(2*m/R); lp, sg = logP10(R, y[2], v); lag = cl.lag(r)
    if y[0] < 0 and r < 2*RLOW*cl.b: kind = 'centre line before p (cone point)'
    elif y[0] < 0 and R < 1e-12: kind = 'centre line before p (cone point)'
    elif r <= 1.001*RLOW*cl.b and 0.5 < R/(2*m) < 3: kind = 'to p, hugging later rays'
    elif R <= 1.001e-13 and r > 2*RLOW*cl.b: kind = 'singular line R=0, shell r>0'
    else: kind = '? code %d'%code
    return dict(kind=kind, r=r, d=y[0], lag=lag, R=R, R2m=R/(2*m), chi=y[2], lP=lp, sP=sg, Mn=-y[3], Mr=-y[4], ns=ns, s=-y[7])
def line(cl, T, C, rtol=1e-12):
    y = to_surface(cl, T, C, rtol)
    if y is None: return None
    Rb = np.exp(y[1]); E = np.cosh(y[2])-np.sqrt(2/Rb)*np.sinh(y[2])
    o = inward_y(cl, y, rtol); s = describe(cl, o); s['Rb'] = Rb; s['Eb'] = E; return s
def show(cl, T, lab, C):
    s = line(cl, T, C)
    if s is None: print('   C=%-10s %16.8f  ends on R=0 in the vacuum part (never meets the cloud)'%(lab, C)); return
    print('   C=%-10s %16.8f R_b=%9.5f %s-> %-34s r/b=%.2e del=%+.4e R/2m=%.4g R^2n(R)=%s10^%.2f  Mn=%.6f Mr=%.4f'%(lab, C, s['Rb'], 'E<0 ' if s['Eb'] < 0 else '', s['kind'], s['r']/cl.b, s['d'], s['R2m'], '+' if s['sP'] > 0 else '-', s['lP'], s['Mn'], s['Mr']))
if __name__ == '__main__':
    from q4_main import setup, solveA, solveB
    n = int(sys.argv[1]); b = float(sys.argv[2])
    cl, Tp, Cp, _ = setup(n, b)
    print('n=%d b=%g T_p-ts0=%.6f C_p=%.6f'%(n, b, Tp, Cp))
    for dT in [float(x) for x in sys.argv[3:]]:
        T = Tp+dT; PA, A = solveA(cl, T); CA = A['C']
        Bq = solveB(cl, T); CB = Bq[1]['C'] if Bq else CMAX
        print(' T-T_p=%g: C_A=%.8f  C_B=%.8f%s'%(dT, CA, CB, '' if Bq else ' (taken = C_max; true difference is exponentially small)')); w = CB-CA
        for lab, C in [('A-30%', CA-0.3*w), ('A-1%', CA-0.01*w), ('A+1%', CA+0.01*w), ('A+20%', CA+0.2*w), ('mid', CA+0.5*w), ('B-20%', CB-0.2*w), ('B-1%', CB-0.01*w), ('B-1e-4', CB-1e-4*w if Bq else CB-1e-6), ('B+1e-4', CB+1e-4*w if Bq else CB+1e-6), ('B+1%', CB+0.01*w), ('B+30%', CB+0.3*w)]:
            show(cl, T, lab, C)
        sys.stdout.flush()
