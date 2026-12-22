from core import *
from t1b import fam
import warnings,sys;warnings.filterwarnings('ignore')
from scipy.linalg import eigh,eig
def mats(h,l,n1,n2,rout=12.,R=None,bgsol=None):
    """linear FEM, radial, unknown field xi in units a0*kpc; grid log inside R and outside"""
    k,mu,x0=h['k'],h['mu'],h['x0'];R=h['R'] if R is None else R
    g=np.concatenate([np.geomspace(R/300,R,n1),np.geomspace(R,rout/mu,n2)[1:]]);n=len(g)
    A=np.zeros((n,n));P=np.zeros((n,n));L=np.zeros((n1,n1))
    gp=[(-1/sqrt(3)),(1/sqrt(3))]
    for i in range(n-1):
        d=g[i+1]-g[i]
        for q in gp:
            r=(g[i]+g[i+1])/2+q*d/2;w=d/2*r*r;N=np.array([(g[i+1]-r)/d,(r-g[i])/d]);D=np.array([-1/d,1/d]);cc=l*(l+1)/r**2
            if r<R:
                u=ulaw(x0/r**2);a=1/(1+u)**2;b=1/(1+u);c=e=0.
                x=x0/r**2;up=-(2*x/r)/Jpp(u);rho=up+2*u/r
                L[i:i+2,i:i+2]+=w*rho*(np.outer(D,D)+cc*np.outer(N,N))
            else:
                S,u=np.exp(h['sol'].sol(r));s,su,sS,eS,W=k.all(u,S);a=1/(1+u)**2-su;b=(u/(1+u)-s)/u;v=Jp(W)
                if u>=W:e=0;
                elif u<v:e=1.
                else:
                    wp=S/(k.th*Jpp(W)*(W-v));e=(1+W)*(1-u/W)+S*wp*((1-u/W)+(1+W)*u/W**2)
                c=sS*mu   # 2 e_uS*(-mu) xi xi' with e_uS=-s_S
            A[i:i+2,i:i+2]+=w*(a*np.outer(D,D)+c*(np.outer(N,D)+np.outer(D,N))+(e*mu*mu+b*cc)*np.outer(N,N))
            P[i:i+2,i:i+2]+=w*(np.outer(D,D)+cc*np.outer(N,N))
    P[-1,-1]+=(l+1)*g[-1]; # 1/r^(l+1) tail
    A[-1,-1]+=mu*g[-1]**2
    # inner boundary: regular, natural
    return g,A,P,L,n1
def stab(h,l,n1=260,n2=260):
    g,A,P,L,n1=mats(h,l,n1,n2)
    I=np.zeros((len(g),n1));I[:n1]=np.eye(n1)
    Gm=np.linalg.solve(P,I)[:n1]-np.linalg.solve(A,I)[:n1];Gm=(Gm+Gm.T)/2   # psi=Gm q
    minA=np.linalg.eigvalsh(A/np.sqrt(np.outer(np.diag(A),np.diag(A)))).min()
    # chi_tt = Gm L chi ; symmetric via L=CC^T
    w,V=np.linalg.eigh(L);w=np.clip(w,0,None);C=V*np.sqrt(w);B=C.T@Gm@C
    ev,U=np.linalg.eigh((B+B.T)/2);vec=V@(U[:,-1]/np.sqrt(np.maximum(w,1e-14*w.max())))
    fac=h['a0']/kpc
    top=ev[::-1][:3]
    return minA,[('grow, e-fold %.0f Myr'%(1/sqrt(t*fac)/3.156e13) if t>0 else 'osc, 1/omega %.0f Myr'%(1/sqrt(-t*fac)/3.156e13)) for t in top if abs(t)>1e-9],top
if __name__=='__main__':
    for th,mu,M,ft in((.8,.01,1e10,'can'),(.8,.01,1e9,'can'),(.8,.01,1e11,'can'),(.5,.0063,1e10,'alt')):
        h=halo(th,mu,M,ft)
        for l in(0,1,2,3,5):
            m,t,top=stab(h,l);print(th,mu,'%.0e'%M,'l',l,'min eig A %.2g'%m,t,flush=True)
        if M==1e10 and ft=='can':
            for n in(140,400):print('  grid',n,'l1',stab(h,1,n,n)[1:])
            # cross check pinned factor: source far away in xi only, constraint xi=phi for r<=R
            for n in(200,400,800):
                g,A,P,L,n1=mats(h,1,n,n);N=len(g)
                q=np.zeros(N);q[-1]=1.          # force at outer edge
                # free: constant stiffness mu
                # unknown z = shared inside(n1), xi out, phi out ; energy A - P  (held: difference)
                T=np.zeros((2*N,n1+2*(N-n1)));T[:n1,:n1]=np.eye(n1);T[N:N+n1,:n1]=np.eye(n1);T[n1:N,n1:N]=np.eye(N-n1);T[N+n1:,N:]=np.eye(N-n1)
                K=np.zeros((2*N,2*N));K[:N,:N]=A;K[N:,N:]=-P
                z=np.linalg.solve(T.T@K@T,T.T@np.concatenate([q,np.zeros(N)]))
                # free solution
                Af=np.zeros((N,N))
                for i in range(N-1):
                    d=g[i+1]-g[i]
                    for s in(-1,1):
                        r=(g[i]+g[i+1])/2+s*d/2/sqrt(3);w=d/2*r*r;Nn=np.array([(g[i+1]-r)/d,(r-g[i])/d]);D=np.array([-1/d,1/d]);Af[i:i+2,i:i+2]+=w*(np.outer(D,D)+(mu*mu+2/r**2)*np.outer(Nn,Nn))
                Af[-1,-1]+=mu*g[-1]**2;f=np.linalg.solve(Af,q)
                print('  FEM pinned factor centre',z[2]/f[2],'at R',z[n1-1]/f[n1-1])
