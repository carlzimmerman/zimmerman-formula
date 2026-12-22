"""T1(b): plane waves on a frozen uniform background (values of eta, K, densities free, as inside a well). Units c = 1, 16 pi G = 1.
Unknowns: zeta, beta (shift), alpha, e (eta), lam (multiplier of S) or dp (trace of momentum) if S is dropped, delta_b, delta_c, theta_b, theta_c.
Mode number = finite roots s of det(A - s B); two roots per mode. Tensors: p_T^2 - R3 gives (h'/2)^2 - (k h/2)^2 for each polarisation, by hand."""
import sys, numpy as np
from scipy.linalg import eig, det
def system(k2,K,n,xi,K0,eta,rb,rc,W,S=True,law=True):
    kp=K/K0; s=xi*kp**(n-2)*eta**2
    pK=-2-1.5*n*(n-1)*s; pe=-3*n*xi*K0*kp**(n-1)*eta; Kp=1/pK; Ke=-pe/pK     # K(p,eta)
    Ge=2*xi*K0**2*kp**n*eta; Gp=2*K/3; Gee=2*xi*K0**2*kp**n+n*Ge/K*Ke; Gep=2/3*Ke
    G=-(2/3)*K*K-(n-1)*xi*K0**2*kp**n*eta**2; r=rb+rc
    m2=-G/2-(-G-r)/4+r/4                                                     # H=0 gives 2 Lambda = -G - r
    names=['z','b','a','e','x','db','dc','tb','tc']; I={q:i for i,q in enumerate(names)}
    A=[];B=[]
    def eq(lhs,rate={}):       # sum lhs*u = s * sum rate*u
        a=np.zeros(9);b=np.zeros(9)
        for q,v in lhs.items(): a[I[q]]+=v
        for q,v in rate.items(): b[I[q]]+=v
        A.append(a);B.append(b)
    dp=0. if S else 1.; la=1. if S else 0.
    eq({'a':K,'e':Ke,'x':dp*Kp+1.5*la,'b':-k2},{'z':3})                      # h' relation
    eq({'b':2/3*k2,'x':dp/3,'tb':rb/2,'tc':rc/2})                            # momentum
    eq({'z':-4*k2,'e':Ge-4*k2-rc,'x':dp*Gp,'db':rb,'dc':rc})                 # H
    if law: eq({'a':-4*k2+Ge-rc,'e':Gee+4*k2*(1+1/W)+rc,'x':dp*Gep,'dc':-rc})# E_eta with phi eliminated
    else: eq({'e':1.})
    eq({'a':2*k2+2*m2,'e':-2*k2-Ge-rc/2,'x':-dp*Gp,'db':rb/2,'dc':rc/2},{'x':dp})  # chi, or p' if S is dropped
    eq({'tb':k2,'b':-k2},{'db':1,'z':3}); eq({'tc':k2,'b':-k2},{'dc':1,'z':3})
    eq({'a':-1.},{'tb':1}); eq({'a':-1.,'e':1.},{'tc':1})
    return np.array(A),np.array(B)
def roots(*a,**kw):
    A,B=system(*a,**kw); w=eig(A,B,right=False,homogeneous_eigvals=True); al,be=w
    f=np.abs(be)>1e-9*np.maximum(np.abs(al),1e-300)
    f&=np.abs(al)<1e7*np.abs(be); return (al/np.where(be==0,1,be))[f]
def rates(*a,**kw):
    """S kept: solve momentum, H, E_eta, chi for (zeta, beta, alpha, e), then a 4 x 4 rate matrix for the dusts (DEPARTURES D3)"""
    A,B=system(*a,**kw); u=[0,1,2,3]; y=[5,6,7,8]; al=A[1:5]
    Q=-np.linalg.solve(al[:,u],al[:,y])                      # u = Q y ; al has no multiplier column when S is kept
    assert np.all(al[:,4]==0)
    L=A[5:][:,y]+A[5:][:,u]@Q; R=B[5:][:,y]+B[5:][:,u]@Q
    return np.linalg.eigvals(np.linalg.solve(R,L))
if __name__=='__main__':
    MUT='MUTATE' in sys.argv; ok=True; FB=1/6.41
    r=roots(1e4,1e-6,8,0.,1.,0.,FB,1-FB,1.,law=False); g=max(r.real)**2/0.25
    print(f'KNOWN: S kept, law off: roots {np.round(r,5)}; growth^2/(4 pi G rho) = {g:.6f}'); ok&=abs(g-1)<1e-3 and len(r)==4
    n3=len(roots(100.,1.,8,20.,1.,.0075,.1,.3,3.,S=False)); print(f'KNOWN: S dropped, scalar roots {n3} (dusts alone 4)'); ok&=n3>4
    bad=0; dev=0.; tot=0; worst=0; rng=np.random.default_rng(1)
    for n in (6,8,10):
        lim=4/(3*n*(n+1))
        for _ in range(3000):
            K=1.; k2=10**rng.uniform(4,9); W=10**rng.uniform(-2,2.5); xi=10**rng.uniform(5,9); s=lim*10**rng.uniform(-6,-.05); eta=-np.sqrt(s/xi)*rng.choice([1,-1])
            rb,rc=10**rng.uniform(-1,2,2); rt=roots(k2,K,n,xi,1.,eta,rb,rc,W,S=not MUT); tot+=1
            m=0.5*xi*(1-6*n*n*s/(4+3*n*(n-1)*s)); Bk=k2/(k2/W+m)
            M=lambda b:max(np.linalg.eigvals(np.array([[rb*(1+b),rc],[rb,rc]])/4).real)
            rr=rates(k2,K,n,xi,1.,eta,rb,rc,W) if not MUT else rt; q=max(rr.real)**2/M(Bk); q2=max(rr.real)**2/M(W); dev=max(dev,abs(q-1)) if not MUT else 0; worst=max(worst,q2) ; bad+=(len(rt)!=4)
    print(f'S {"dropped" if MUT else "kept"}: {tot} random backgrounds below the limit, {bad} with a root count other than 4; largest growth^2 over full-law collapse {worst:.4f}; largest difference from the formula used in wells.py {dev:.3f}')
    for n in (6,8,10):
        lim=4/(3*n*(n+1)); o=[]
        for f in (.5,.99,1.01,2.,5.):
            m=0.5*1e4*(1-6*n*n*f*lim/(4+3*n*(n-1)*f*lim)); W=10.; k2=abs(m)*W*.5; rt=roots(k2,1.,n,1e4,1.,-np.sqrt(f*lim/1e4),1.,0.,W,S=not MUT); o.append((f,round(float(m),1),round(float(max(rt.real)**2/(.25*(1+W))),3)))
        print(f'n={n} (s/limit, eta mass^2, growth^2 over full law at k^2 = W|m|/2):',o)
    print('KNOWN ANSWERS','MET' if ok else 'NOT MET'); w='PASS' if bad==0 and worst<1.01 else 'FAIL'; print('T1(b)',w); sys.exit(1 if w=='FAIL' or not ok else 0)
