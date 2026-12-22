"""a_zcrit.py : attack on H2b, second half. The reduced operator is lambda + 2 k^2/V(z), V = T_eta_eta/2 = 9 xi (H67/c)^2 E^n; the lane checks it
with today's V only, the smallest V there is. For every field: V_crit = the smallest V at which the operator has a zero mode
( 1/V_crit = top eigenvalue of -(2k^2)^(-1/2) Hop (2k^2)^(-1/2) ), then the expansion rate E and redshift where the theory reaches it."""
import sys, numpy as np
from a_layer import *
from a_compare import pack, mix, KAU
from scipy.sparse.linalg import eigsh, LinearOperator
from scipy.optimize import brentq
H = 67400/2.99792458e8/1e6          # 1/pc
XI = {("canonical",8):1.29e4,("alt",8):1.17e4,("canonical",10):1.05e4,("alt",10):9.5e3}; LO={"canonical":6.978*KAU,"alt":7.234*KAU}
E_of = lambda z: np.sqrt(.315*(1+z)**3+9.2e-5*(1+z)**4+.685)
def zof(V, foot, n):
    E = (V/(9*XI[foot,n]*H*H))**(1/n); return E, (brentq(lambda z: E_of(z)-E, 0, 1e4) if E > 1 else -1.)
def dense(s, live=True):
    """the matrix of Hop over the real Fourier waves (zero mean), and k^2 of each"""
    N, x = s.N, (np.arange(s.N) + 0.5)*s.dx; m = np.arange(1, N//2); k = 2*np.pi*m/s.L
    F = np.concatenate([np.cos(np.outer(x, k)), np.sin(np.outer(x, k))], 1)*np.sqrt(2/N); k = np.concatenate([k, k])
    keep = k < 2*np.pi/12.; F, k = F[:, keep], k[keep]                 # waves longer than 12 pc; shorter ones have 2k^2/V larger still
    H = F.T@np.stack([s.Hop(F[:, j], live) for j in range(F.shape[1])], 1)
    return 0.5*(H + H.T), k, F
def vcrit(s, live=True):
    H, k, F = dense(s, live); w = 1/np.sqrt(2*k*k); A = -(w[:, None]*H*w[None])
    lam, Q = np.linalg.eigh(A); b = w*Q[:, -1]; kb = np.sqrt((b*b*k*k).sum()/(b*b).sum())
    return (1/lam[-1] if lam[-1] > 1e-3 else np.inf), 2*np.pi/kb, float(np.linalg.eigvalsh(H)[0])
if __name__ == "__main__":
    N = 1200
    jobs = [("pack 15pc 1a0 x20", X, sd, lambda X=X, sd=sd: pack(15,1.,20,sd,N,X)) for X in (0.12,0.2,0.3) for sd in (1,2,3)]
    jobs += [("pack 30pc 1a0 x20", X, sd, lambda X=X, sd=sd: pack(30,1.,20,sd,N,X)) for X in (0.12,0.2,0.3) for sd in (1,2,3)]
    jobs += [("pack 30pc 3a0 x40", X, sd, lambda X=X, sd=sd: pack(30,3.,40,sd,N,X)) for X in (0.12,0.2,0.3) for sd in (1,2)]
    jobs += [("mix x40 1a0", X, sd, lambda X=X, sd=sd: mix(40,1.,sd,N,X)) for X in (0.06,0.12,0.25) for sd in (1,2)]
    for nm, X, sd, fn in jobs:
        s = Layer(fn(), llo=LO["canonical"]); s.prepare(); V, lam, top = vcrit(s)
        if np.isfinite(V):
            print(f"{nm:18s} X {X:4.2f} draw {sd}: zero mode at V {V:.2e}/pc^2 (wave about {lam:6.0f} pc; lowest lambda {top:+.3f}); n 8: E {zof(V,'canonical',8)[0]:6.2f} z {zof(V,'canonical',8)[1]:5.1f} | alt {zof(V,'alt',8)[1]:5.1f} | n 10: z {zof(V,'canonical',10)[1]:5.1f} | alt {zof(V,'alt',10)[1]:5.1f}", flush=True)
        else: print(f"{nm:18s} X {X:4.2f} draw {sd}: no zero mode for V below 1e3/pc^2", flush=True)
