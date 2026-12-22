"""One-number family: Theta = phi_N + e psi, psi = Phi - phi_N, e = 1-L.
lap psi = div[k grad Theta], k = (1-m)/e = (1-mu)/(e+L mu): no division by e anywhere."""
from fem import *
def g_of(Y,e):
    s=np.sqrt((Y-e)**2+4*Y); return np.where(Y<e,2*Y/np.maximum((e-Y)+s,1e-300),((Y-e)+s)/2)
def kcoef(YR,Yz,L):
    e=1-L; Y=np.sqrt(YR**2+Yz**2)+1e-14; g=g_of(Y,e); mu=g/(1+g); F1=(g*g+2*g)/(1+g)**2
    kt=(1-mu)/(e+L*mu); kl=(1-F1)/(e+L*F1); nR,nz=YR/Y,Yz/Y; d=kl-kt
    return kt,kt+d*nR*nR,d*nR*nz,kt+d*nz*nz
def solve_psi(m,pN,psi0,L,tol=1e-11,maxit=60):
    e=1-L; u=psi0.copy(); fr=np.where(~m.outer)[0]; aR,az=m.grad(pN)
    def res(u):
        bR,bz=m.grad(u); c=kcoef(aR+e*bR,az+e*bz,L); k=c[0]
        return m.vec(bR-k*(aR+e*bR),bz-k*(az+e*bz))[fr],c
    r,c=res(u); n=np.linalg.norm(r)
    for it in range(maxit):
        d=np.zeros(m.N); d[fr]=-sla.splu(m.mat(1-e*c[1],-e*c[2],1-e*c[3])[fr][:,fr]).solve(r); t=1.
        small=np.abs(d).max()<1e-7*max(1,np.abs(u).max())   # round-off floor: take the full step
        while True:
            r1,c1=res(u+t*d); n1=np.linalg.norm(r1)
            if n1<n or t<1e-4 or small: break
            t/=2
        u+=t*d; r,c,n=r1,c1,n1; s=np.abs(d).max()
        if t==1 and s<1e2*tol*max(1,np.abs(u).max()): break
        if L==1 and it==1: break
    else: print('NOT CONVERGED',s,n)
    return u,it+1,n
class Fam:
    def __init__(s,q,h,L,nR=90,nz=80,box=1000.,rb=None):
        m=s.m=Mesh(edges_sinh(3.,box,nR),edges_sinh(1.2*h,box,nz)); s.q,s.h,s.L=q,h,L; e=s.e=1-L
        rho=s.rho=disc_rho(h)(m.R,m.z); r=np.hypot(m.RR,m.ZZ)
        a=phi_sph(q,r,Mdisc,True); b=phi_sph(q,r,Mdisc,False)
        s.pN,_=solve_bg(m,q,rho,a,True); s.psi,s.it,s.rn=solve_psi(m,s.pN,b-a,L)
        aR,az=m.grad(s.pN); bR,bz=m.grad(s.psi); _,A,B,C=kcoef(aR+e*bR,az+e*bz,L)
        fr=s.free=np.where(~(m.outer|m.mid))[0]; o=np.ones_like(A)
        s.AK=m.mat(A,B,C); s.HN=m.mat(o,0*o,o); s.luN=sla.splu(s.HN[fr][:,fr]); s.luM=sla.splu((s.HN-e*s.AK)[fr][:,fr])
        s.b1=m.vec(0*rho,rho); s.M=(m.w*rho).sum()
        # outside pull: Theta1=-c z+e chi, H_M chi = A_K(-z) for c=1 (weak form of lap chi = div K grad Theta1)
        x=np.zeros(m.N); x[fr]=s.luM.solve((s.AK@(-m.ZZ))[fr]); mean=(s.b1@x)/s.M
        s.c=1/(1-e*mean); s.chi=s.c*x; s.mean=s.c*mean   # mean(-dTheta1/dz)=c-e*mean(dchi/dz)=1
    def inv(s,lu,B): X=np.zeros_like(B); X[s.free]=lu.solve(B[s.free]); return X
    def resp(s,B): X=s.inv(s.luN,B); return X+s.inv(s.luM,s.AK@X)
    def dev(s,Rs): return np.array([-s.m.colz(s.chi,R,lambda z:sech2(z/s.h)) for R in Rs])+s.mean  # star push minus mean, per unit Y
    def bend(s,Rb=12.,nk=20):
        m=s.m;k=3; kn=np.linspace(0,Rb,nk+1); t=np.r_[[0]*k,kn,[Rb]*k]; nb=len(t)-k-1
        def basis(R):
            r=np.minimum(R.ravel(),Rb*(1-1e-12)); return BSpline.design_matrix(r,t,k).toarray().T.reshape((nb,)+R.shape)
        Bq=basis(m.Rq); ng=Bq.shape[2]; iR=np.repeat(np.arange(m.nR),m.nz)
        full=np.repeat(Bq[:,iR][:,:,:,None],ng,3).reshape(nb,len(iR),-1)
        b=np.array([m.vec(0*s.rho,s.rho*f) for f in full]).T; f=full.reshape(nb,-1)
        K=4*PI*s.q*b.T@s.resp(b); ku=-s.resp(s.b1[:,None])[:,0]*4*PI*s.q
        D=np.einsum('iq,jq,q->ij',f,f,(-m.w*s.rho*m.grad(ku)[1]).ravel(),optimize=True); S=D-K
        rhs=f@(m.w*s.rho*(s.mean-m.grad(s.chi)[1])).ravel()   # mass-weighted (push-mean)
        c=np.linalg.lstsq(S,rhs,rcond=1e-12)[0]; s.S=S
        s.sym=np.abs(K-K.T).max()/np.abs(K).max(); s.unif=np.abs(S.sum(1)).max()/np.abs(np.diag(S)).max()
        s.neg=(np.linalg.eigvalsh((S+S.T)/2)<-1e-9*np.abs(np.diag(S)).max()).sum()
        Z=lambda R:np.tensordot(c,basis(np.asarray(R,float)),(0,0)); Z0=Z(np.array([0.]))[0]; return lambda R:Z(R)-Z0
