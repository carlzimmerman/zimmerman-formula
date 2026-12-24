"""FLUID-010: critical Rayleigh number, even pull and pull falling to zero at the top; then the spreading time."""
import numpy as np
from scipy.linalg import eig, solve_banded
from scipy.optimize import minimize_scalar
np.seterr(all="ignore")
END="Adopts nothing. kappa = 1/2 FITTED; not theory closed."
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; D=np.outer(c,1/c)/(X-X.T+np.eye(N+1)); return D-np.diag(D.sum(1)),x
def Ra(a,g,bot,top,N=28):
    D,x=cheb(N); D=2*D; z=(x+1)/2; I=np.eye(N+1); D2=D@D; L=D2-a*a*I; n=N+1
    A=np.zeros((2*n,2*n)); B=np.zeros_like(A)
    A[:n,:n]=L@L; B[:n,n:]=a*a*np.diag(g(z)); A[n:,n:]=L; A[n:,:n]=I
    # rows: z=1 is index 0
    def row(i,v): A[i]=0; B[i]=0; A[i,:n]=v
    row(0,I[0]); row(n-1,I[-1]); row(1,D2[0] if top=='f' else D[0]); row(n-2,D2[-1] if bot=='f' else D[-1])
    for i in (n,2*n-1): A[i]=0;B[i]=0;A[i,i]=1
    w=eig(A,B,right=False); w=w[np.isfinite(w)]; w=w[(abs(w.imag)<1e-4*abs(w))&(w.real>1)&(w.real<1e7)].real; return w.min()
def crit(*p,N=28): r=minimize_scalar(lambda a:Ra(a,*p,N=N),bounds=(1.2,5),method='bounded',options={'xatol':1e-5}); return r.fun,r.x
def galerkin(a,g,M=14):  # free-free second way, sine series
    z=(np.arange(4000)+.5)/4000; S=np.sin(np.pi*np.outer(np.arange(1,M+1),z)); k=(np.pi*np.arange(1,M+1))**2+a*a
    G=2*(S*g(z))@S.T/4000   # k^2 W = Ra a^2 G Th ; k Th = W
    return 1/np.max(np.linalg.eigvals(np.diag(1/k**2)@(a*a*G)@np.diag(1/k)).real)
one=lambda z:np.ones_like(z); fall=lambda z:1-z
res={}
for gn,g in (("even pull",one),("pull a0(1-z/L)",fall)):
    for b,t,n in (('f','f','free/free'),('r','f','rigid/free'),('r','r','rigid/rigid')):
        v,a=crit(g,b,t); v2=crit(g,b,t,N=22)[0]; res[gn,n]=v; print(f"{gn:16s} {n:12s} Ra_c {v:8.1f} (N=22: {v2:.1f}) at a={a:.3f}")
    r=minimize_scalar(lambda a:galerkin(a,g),bounds=(1.2,5),method='bounded'); print(f"{'':16s} sine series, free/free: {r.fun:.1f}")
print("spreading rates = c L (upper bound), L = a0/H_L^2: Ra = (a0/(c H_L))^2, kappa = 2.894 sqrt(Ra_c)")
K=np.sqrt(8*np.pi/3)
for n,R in res.items():
    q=np.sqrt(R); print(f" {n[0]:16s} {n[1]:12s} q {q:6.1f}  kappa {K*q:6.1f}/{K*q/1.21:6.1f}; with rates c L/3: {K*q/3:5.1f}/{K*q/3/1.21:5.1f}")
R=res["pull a0(1-z/L)","rigid/free"]; q0=.5/K
print(f"free path l instead of L: Ra = (q L/l)^2; kappa=1/2 asks l/L = {q0/np.sqrt(R):.5f}, Ra with l=L is {q0**2:.4f}")
print("spreading time x H_L = L^2 H_L/(c l) = q L/l = sqrt(Ra_c) for every l:")
for l in (1,.1,.01,q0/np.sqrt(R)): q=np.sqrt(R)*l; print(f"  l/L {l:.5f}: q {q:8.4f} kappa {K*q:8.3f}/{K*q/1.21:.3f}  time x H_L {q/l:.1f}")
print(f"smallest over all cases: {min(np.sqrt(list(res.values()))):.1f} expansion times")
print(END)
