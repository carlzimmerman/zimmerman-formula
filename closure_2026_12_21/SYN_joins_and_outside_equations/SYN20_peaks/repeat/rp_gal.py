"""Moments of a galaxy model on the grid of s: rings, exponential-height stars, round bulge."""
from rp_core import *
x12,w12=np.polynomial.legendre.leggauss(12)
def gl(e): e=np.asarray(e); h=np.diff(e)/2; return ((e[1:]+e[:-1])[:,None]/2+h[:,None]*x12).ravel(),(h[:,None]*w12).ravel()
def zmom(s,prof,h):
    z,w=gl(np.concatenate([[0],np.geomspace(1e-4,40,60)])*h); p=2*prof(z)*w; e=np.exp(-z*z/2/s[:,None]); return e@p,e@(p*z*z)
def flat(s,Sig,edges,zp):
    """surface density Sig(R) integrated between edges (R nodes refined below the first edge)"""
    R,w=gl(edges); m=TP*R*Sig(R)*w; e=np.exp(-R*R/2/s[:,None]); A,A2=e@m,e@(m*R*R); return np.array([A*zp[0],A2*zp[0],A*zp[1]])   # W, W<R2>, W<z2>
def rings(s,ed,sg,zp):
    a=ed[:-1]**2/2/s[:,None]; b=ed[1:]**2/2/s[:,None]; ea=np.exp(-a); d=-ea*np.expm1(a-b); A=TP*s*(d@sg); A2=TP*2*s*s*(((1+a)*d-(b-a)*np.exp(-b))@sg); return np.array([A*zp[0],A2*zp[0],A*zp[1]])
def ball(s,rr,rho):
    """shells of density rho[k] between rr[k] and rr[k+1]"""
    r=[];w=[];d=[]
    for k in range(len(rho)):
        if rho[k]<=0: continue
        e=np.concatenate([[0],np.geomspace(1e-3*rr[1],rr[1],20)]) if k==0 else np.linspace(rr[k],rr[k+1],2+int(4*np.log(rr[k+1]/rr[k])/.5)); q,v=gl(e); r.append(q);w.append(v);d.append(0*q+rho[k])
    if not r: return np.zeros((3,len(s)))
    r,w,d=map(np.concatenate,(r,w,d)); m=2*TP*r*r*d*w; e=np.exp(-r*r/2/s[:,None]); A,A2=e@m,e@(m*r*r); return np.array([A,A2*2/3,A2/3])
def ext(R,s,ls,M,k,G,a0): return pull(R,0,s,ls,coeff(s,M[0],M[1]/M[0],M[2]/M[0],k,G,a0))[0]
