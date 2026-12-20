# PAULIR1: independent re-implementation of astra_63_push/day20/PAULI.md sections 2-4, written from the note text only (not from pauli.py).
import numpy as np
from scipy.special import k0, k1
from scipy.optimize import brentq, minimize_scalar
N=40
i,j=np.meshgrid(np.arange(-N,N+1),np.arange(-N,N+1))
q=2*(i*i+i*j+j*j)/np.sqrt(3); q=q[q>0]
def P(s):
    if s==0: return 0.5
    z=np.sqrt(s*q); return s*k0(z).sum()/(4*np.pi)
def I(s):
    if s==0: return 4.0
    z=np.sqrt(s*q); return s*(z*k1(z)).sum()/np.pi
def modes(c,nmax=60):
    out=[(0.0,9.0)]
    for n in range(1,nmax+1):
        L=n*(n+1); m=2*n+1
        out.append((L,9*m)); out.append((L+np.sqrt(2*L),2*m))
        if n>=2: out.append((L-np.sqrt(2*L),2*m))
        out.append(((n+c)**2,-12*n)); out.append(((n-c)**2,-12*n))
    return out
def RD(b,c):
    R=D=0.0
    for mu,w in modes(c):
        s=b*mu
        if s>4000: continue   # exp(-sqrt(s q)) negligible
        R+=w*P(s); D+=-w*I(s)/2
    return R,D
for c,blo,bhi in [(0.96,500,1000),(0.8,15,60),(0.75,10,40),(0.9,60,200),(1.1,60,200)]:
    f=lambda b:RD(b,c)[0]
    bs=np.geomspace(blo,bhi,25); v=[f(b) for b in bs]
    roots=[brentq(f,bs[k],bs[k+1],xtol=1e-10) for k in range(24) if v[k]<0<v[k+1]]
    for r in roots: print(f"c={c} b*={r:.5f} a2Waa={RD(r,c)[1]/4:.5f}")
# lowest b* over c: scan c for upward crossings of R with D>0
best=None
for c in np.linspace(0.55,0.75,81):
    bs=np.geomspace(0.5,100,120); v=[RD(b,c) for b in bs]
    for k in range(119):
        if v[k][0]<0<v[k+1][0]:
            r=brentq(lambda b:RD(b,c)[0],bs[k],bs[k+1])
            if RD(r,c)[1]>0 and (best is None or r<best[1]): best=(c,r)
print("smallest stable b* on scan:",best)
# Physical scale: sphere Ricci eigenvalue 1/r^2 with r = c/H0, in units 8 pi G hbar / c^3 = 1.
G=6.674e-11; c_=2.998e8; hb=1.0546e-34; H0=67.4e3/3.0857e22
h_phys=8*np.pi*hb*G/c_**3*(H0/c_)**2
print(f"h at the Hubble scale ~ {h_phys:.3e}; kappa_proxy = sqrt(h/b*)/2 <= {np.sqrt(h_phys/best[1])/2:.3e} for b* >= {best[1]:.3f}")
