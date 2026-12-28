# independent: g_ab by numeric inversion of the Lean cG, Christoffels by complex-step derivative of the inverse metric
import numpy as np
from scipy.integrate import solve_ivp
rng=np.random.default_rng(5); I4=np.eye(4)
def Gup(x,M,s):
    r=np.sqrt(x[1]**2+x[2]**2+x[3]**2); N=np.zeros(4,complex); N[1:]=s*np.sqrt(2*M/r)*x[1:]/r
    G=np.diag([-1,1,1,1]).astype(complex)-np.outer(N,N); G[0,1:]=N[1:]; G[1:,0]=N[1:]; return G
def geo(x,M,s):
    G=Gup(x.astype(complex),M,s).real; g=np.linalg.inv(G); d=np.zeros((4,4,4))
    for c in range(1,4):
        y=x.astype(complex); y[c]+=1e-30j
        d[c]=-g@(Gup(y,M,s).imag/1e-30)@g
    return G,g,d
def bend(x,k,M,s):
    G,g,d=geo(x,M,s)
    low=np.einsum('bdc,b,c->d',d,k,k)-.5*np.einsum('dbc,b,c->d',d,k,k)
    return -G@low
def rad(x): return np.sqrt((x[1:4]**2).sum())
def aim(M,s,r0,mu,scale):
    n=rng.normal(size=3); n/=np.linalg.norm(n); t=np.cross(n,rng.normal(size=3)); t/=np.linalg.norm(t)
    w=mu*n+np.sqrt(max(0,1-mu*mu))*t      # unit direction in the freely falling frame
    k=np.zeros(4); k[0]=1; k[1:]=w-s*np.sqrt(2*M/r0)*n
    x=np.zeros(4); x[0]=rng.normal(); x[1:]=r0*n; return x,k*scale
def q(x,k,M,s):
    g=geo(x,M,s)[1]; p=g@k; E=-p[0]; L=np.linalg.norm(np.cross(x[1:],p[1:]))
    return k@g@k,E,L,np.linalg.norm(np.cross(x[1:],k[1:]))/np.linalg.norm(k[1:])
def run(x,k,M,s,span,rmin,rmax):
    f=lambda t,y:np.r_[y[4:],bend(y[:4],y[4:],M,s)]
    e1=lambda t,y:rad(y)-rmin; e1.terminal=True
    e2=lambda t,y:rad(y)-rmax; e2.terminal=True
    return solve_ivp(f,(0,span),np.r_[x,k],method='DOP853',rtol=1e-8,atol=1e-10,events=[e1,e2])
def turns(R):
    d=np.sign(np.diff(R)); return int((np.diff(d)!=0).sum())
