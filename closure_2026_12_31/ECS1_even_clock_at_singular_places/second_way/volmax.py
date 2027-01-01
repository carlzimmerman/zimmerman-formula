"""
volmax.py : zero-mean-curvature slices found by making the volume of a discretised slice stationary.

Unknowns: del_i = t_i - ts(0) at fixed shells r_i (i=0..N), and C (the vacuum flux constant).
Cell volume (divided by 4 pi):  L = (Ra^2+Ra Rb+Rb^2)/3 * sqrt((Rb-Ra)^2 - dt^2),  Ra,Rb taken at the cell's mean time.
Vacuum part enters by its exact first variation (Killing flux) and its exact relation T = t_b + Phi(R_b,C).
Newton on the discrete functional, second order in the mesh, Richardson extrapolated by halving the mesh.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from ltb import *

def cells(cl, r, d, F, lag):
    """returns L and first/second derivatives with respect to mean time and to dt"""
    dm = 0.5*(d[1:]+d[:-1]); dt = d[1:]-d[:-1]
    def RR(Fk, lk):
        tau = lk-dm
        if np.any(tau <= 0): return None
        return (1.5*np.sqrt(Fk)*tau)**(2.0/3.0)
    Ra = RR(F[:-1], lag[:-1]); Rb = RR(F[1:], lag[1:])
    if Ra is None or Rb is None: return None
    with np.errstate(divide='ignore', invalid='ignore'):
        qa = np.where(Ra > 0, F[:-1]/np.where(Ra > 0, Ra, 1.0), 0.0)
        Ra2t = np.where(Ra > 0, -0.5*F[:-1]/np.where(Ra > 0, Ra, 1.0)**2, 0.0)
    qb = F[1:]/Rb
    Rat = -np.sqrt(qa); Rbt = -np.sqrt(qb); Rb2t = -0.5*F[1:]/Rb**2
    D = Rb-Ra; Dm = Rbt-Rat; Dmm = Rb2t-Ra2t
    A = (Ra*Ra+Ra*Rb+Rb*Rb)/3.0
    Am = (2*Ra*Rat+Rat*Rb+Ra*Rbt+2*Rb*Rbt)/3.0
    Amm = (2*Rat*Rat+2*Ra*Ra2t+Ra2t*Rb+2*Rat*Rbt+Ra*Rb2t+2*Rbt*Rbt+2*Rb*Rb2t)/3.0
    S2 = (D-dt)*(D+dt)
    if np.any(S2 <= 0): return None
    S = np.sqrt(S2)
    L = A*S
    LD = -A*dt/S
    Lm = Am*S + A*D*Dm/S
    LDD = -A*D*D/S**3
    LmD = -Am*dt/S + A*dt*D*Dm/S**3
    Lmm = Amm*S + 2*Am*D*Dm/S + A*(Dm*Dm+D*Dmm)/S - A*D*D*Dm*Dm/S**3
    return dict(L=L, LD=LD, Lm=Lm, LDD=LDD, LmD=LmD, Lmm=Lmm, Ra=Ra, Rb=Rb, D=D, dt=dt, S=S, dm=dm)

def solve(cl, r, d, C, mode, val, maxit=60, tol=1e-12, verbose=False, signE=1.0, inner='free'):
    """
    mode 'T'     : time at infinity T-ts0 = val is given   (true maximisation problem)
    mode 'd0'    : del_0 = val is given                     (centre's time given; C and T come out)
    inner 'free' : natural condition at node 0 (regular centre when r_0=0, free end otherwise)
    inner 'fixed': del_0 is held at its starting value (only with mode 'T')
    returns d, C, info
    """
    N = len(r)-1
    F = cl.F(r); lag = cl.lag(r); d = d.copy()
    Fb = 2.0
    if mode == 'd0': d[0] = val
    hist = []
    def resid(d, C):
        q = cells(cl, r, d, F, lag)
        if q is None: return None
        G = np.zeros(N+1)
        G[:-1] += 0.5*q['Lm']-q['LD']
        G[1:] += 0.5*q['Lm']+q['LD']
        Rb = (1.5*np.sqrt(2.0)*(lag[-1]-d[-1]))**(2.0/3.0)
        try:
            sh, E = ext_boost(Rb, C, signE)
            Phi, PhiC = vac_Phi(Rb, C)
        except Exception:
            return None
        if not np.isfinite(sh) or not np.isfinite(Phi): return None
        G[-1] += Rb*Rb*sh
        T = d[-1]+Phi
        return q, G, Rb, sh, E, T, PhiC
    cur = resid(d, C)
    if cur is None: raise ValueError('bad start')
    def scaled(cur):
        q, G, Rb, sh, E, T, PhiC = cur
        # scale each equation by local cell size
        w = np.zeros(N+1); a = q['L']*0+np.abs(q['LD'])+np.abs(0.5*q['Lm'])+(q['Ra']**2+q['Rb']**2)*1e-3
        w[:-1] += a; w[1:] += a
        return np.max(np.abs(G/w))
    for it in range(maxit):
        q, G, Rb, sh, E, T, PhiC = cur
        H0 = np.zeros(N+1); H1 = np.zeros(N)
        H0[:-1] += 0.25*q['Lmm']-q['LmD']+q['LDD']
        H0[1:] += 0.25*q['Lmm']+q['LmD']+q['LDD']
        H1 += 0.25*q['Lmm']-q['LDD']
        # boundary derivatives of Rb^2 sinh at fixed C, and with C
        hR = 1e-6*Rb
        f = lambda RR, CC: RR*RR*ext_boost(RR, CC, signE)[0]
        dfR = (f(Rb+hR, C)-f(Rb-hR, C))/(2*hR)
        hC = 1e-6*max(1.0, abs(C))
        try:
            dfC = (f(Rb, C+hC)-f(Rb, C-hC))/(2*hC)
        except Exception:
            dfC = (f(Rb, C+hC)-f(Rb, C))/hC
        vb = np.sqrt(2.0/Rb)
        H0[-1] += dfR*(-vb)
        ch = np.sqrt(1+sh*sh)
        dTdd = ch/E; dTdC = PhiC
        # assemble (N+2)x(N+2): rows 0..N stationarity, row N+1 constraint; unknown d_0..d_N, C
        # row scaling
        rs = 1.0/np.abs(H0)
        rows = [np.arange(N+1), np.arange(N), np.arange(1, N+1), [N], [N+1, N+1]]
        cols = [np.arange(N+1), np.arange(1, N+1), np.arange(N), [N+1], [N, N+1]]
        if mode == 'T':
            vals = [H0*rs, H1*rs[:-1], H1*rs[1:], [dfC*rs[-1]], [dTdd, dTdC]]
            last = T-val
        else:
            rows[4] = [N+1]; cols[4] = [0]
            vals = [H0*rs, H1*rs[:-1], H1*rs[1:], [dfC*rs[-1]], [1.0]]
            last = d[0]-val
        rhs = np.concatenate((-G*rs, [-last]))
        if inner == 'fixed':
            # row 0 replaced by d_0 = fixed
            vals[0] = vals[0].copy(); vals[1] = vals[1].copy()
            vals[0][0] = 1.0; vals[1][0] = 0.0; rhs[0] = 0.0
        M = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N+2, N+2))
        dz = spl.splu(M, permc_spec='NATURAL' if False else 'COLAMD').solve(rhs)
        step = 1.0
        r0 = scaled(cur)
        ok = False
        for k in range(40):
            dn = d+step*dz[:-1]; Cn = C+step*dz[-1]
            nxt = resid(dn, Cn)
            if nxt is not None and (scaled(nxt) < 2.0*r0+1e-9 or step < 1e-3):
                ok = True; break
            step *= 0.5
        if not ok: raise RuntimeError('line search failed')
        d, C, cur = dn, Cn, nxt
        # size of the step compared with the slice's own local thickness
        sz = np.max(np.abs(step*dz[:-1])/(lag-d+1e-300))
        hist.append((step, sz, scaled(cur)))
        if verbose: print(it, step, sz, scaled(cur), C, cur[5])
        if step == 1.0 and sz < tol: break
    q, G, Rb, sh, E, T, PhiC = cur
    info = dict(T=T, Rb=Rb, E=E, sh=sh, it=it+1, hist=hist, q=q, conv=(hist[-1][1] < 1e-8 and hist[-1][0] == 1.0))
    return d, C, info

def flux(cl, r, d, q=None):
    """P=R^2 n(R) at cell middles"""
    if q is None: q = cells(cl, r, d, cl.F(r), cl.lag(r))
    Rm = np.sqrt((q['Ra']**2+q['Ra']*q['Rb']+q['Rb']**2)/3.0)
    th = q['dt']/q['D']; ch = 1/np.sqrt(1-th**2); sh = th*ch
    # speed at the cell middle: from the two sides' mean
    v = 0.5*(np.sqrt(np.where(q['Ra'] > 0, cl.F(r[:-1])/np.where(q['Ra'] > 0, q['Ra'], 1), 0))+np.sqrt(cl.F(r[1:])/q['Rb']))
    return Rm, Rm**2*(sh-v*ch), sh, v

def mesh(b, rs, N):
    xi = np.linspace(0.0, np.arcsinh(b/rs), N+1)
    r = rs*np.sinh(xi); r[-1] = b
    return r

def start(cl, r, d0):
    """first guess: a level slice t=const, with C from matching level slice to vacuum"""
    d = np.full(len(r), d0)
    return d
