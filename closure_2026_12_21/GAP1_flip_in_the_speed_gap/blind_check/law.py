"""The law's point-mass field and its projection, derived here.
g^2/(a0+g)=gN  ->  g/gN-1=(sqrt(1+4a0/gN)-1)/2.  With gN=G M/r^2 and r0^2=G M/(4 a0):
M_x(r)=(M/2)(sqrt(1+r^2/r0^2)-1), dM_x/dr=(M/2)(r/r0^2)/sqrt(1+r^2/r0^2), rho=M/(8 pi r0^2 r sqrt(1+r^2/r0^2)), zero beyond rc.
Sigma(R)=2 int_R^rc rho r dr/sqrt(r^2-R^2);  a shell r>R has the fraction 1-sqrt(1-R^2/r^2) of its mass inside the cylinder R.
DeltaSigma=M_2D/(pi R^2)-Sigma, plus M/(pi R^2) for the point mass. Units Msun, kpc; output Msun/pc^2."""
import numpy as np
from common import EDGES,NR
A0={'can':9.3603e-11,'alt':1.1312e-10}
KPC=3.0856776e19; GSI=6.6743e-11; MSUN=1.98841e30
gl_x,gl_w=np.polynomial.legendre.leggauss(80)
def r0(M,a0): return np.sqrt(GSI*M*MSUN/(4*a0))/KPC
def dsig(R,M,a0,rc=1000.,point=True):
    R=np.atleast_1d(np.asarray(R,float)); q=r0(M,a0); out=np.zeros(len(R))
    for i,x in enumerate(R):
        pm=M/(np.pi*x*x) if point else 0.
        if x>=rc: out[i]=(M/2*(np.sqrt(1+(rc/q)**2)-1))/(np.pi*x*x)+pm; continue
        # r = x cosh t : int_R^rc f dr/sqrt(r^2-x^2) = int f dt ; smooth
        T=np.arccosh(rc/x); t=(gl_x+1)/2*T; w=gl_w/2*T; r=x*np.cosh(t); s=np.sqrt(1+(r/q)**2)
        Sig=M/(4*np.pi*q*q)*np.sum(w/s)
        outside=np.sum(w*x*np.sinh(t)*(M/2*(r/q**2)/s)*np.tanh(t))   # sqrt(1-x^2/r^2)=tanh t, dr=x sinh t dt
        M2=M/2*(np.sqrt(1+(rc/q)**2)-1)-outside
        out[i]=M2/(np.pi*x*x)-Sig+pm
    return out/1e6
LM=np.linspace(8,15,141)
def ring_table(a0,rc=1000.):
    """area-averaged DeltaSigma in every ring on the log-mass grid: shape (len(LM),NR), log"""
    tab=np.zeros((len(LM),NR))
    for k in range(NR):
        x,w=np.polynomial.legendre.leggauss(6); u=np.log(EDGES[k])+(x+1)/2*np.log(EDGES[k+1]/EDGES[k]); R=np.exp(u); wt=w*R*R; wt/=wt.sum()
        for i,l in enumerate(LM): tab[i,k]=np.log(np.sum(wt*dsig(R,10**l,a0,rc)))
    return tab
if __name__=='__main__':
    for n,a0 in A0.items():
        # 1. closed deep-field form v^2/(4 G R), halo out to 100 Mpc, no point mass
        for l in(9.,11.,12.):
            M=10**l; R=np.array([80.,130.,205.]); v2=np.sqrt(GSI*M*MSUN*a0); d=v2/(4*GSI*R*KPC)/MSUN*(KPC/1e3)**2
            print(n,l,'ratio to deep form (no point mass)',dsig(R,M,a0,1e5,False)/d,'r0 kpc %.2f'%r0(M,a0),'speed km/s %.1f'%(v2**.5/1e3))
        # 2. brute-force check: project the density on a mesh, differentiate nothing
        M=10**11.2; q=r0(M,a0); rc=1000.
        def Sig(R):
            l=np.linspace(0,np.sqrt(rc*rc-R*R),200001); r=np.sqrt(R*R+l*l); rho=M/(8*np.pi*q*q*r*np.sqrt(1+(r/q)**2)); return 2*np.trapezoid(rho,l) if hasattr(np,'trapezoid') else 2*np.trapz(rho,l)
        R=120.; x=np.exp(np.linspace(np.log(1e-4),np.log(R),1500)); S=np.array([Sig(a) for a in x]); mean=(np.trapz(S*2*np.pi*x*x,np.log(x)))/(np.pi*R*R)
        print(n,'brute force at 120 kpc',(mean-Sig(R)+M/(np.pi*R*R))/1e6,'formula',dsig(R,M,a0)[0])
        print(n,'DeltaSigma at log M 11.2, R 80 130 205:',dsig([80,130,205],M,a0),' rc=3 Mpc',dsig([80,130,205],M,a0,3000.))
