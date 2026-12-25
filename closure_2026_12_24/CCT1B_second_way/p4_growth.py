"""Question 3: does anything grow at lam = 1e-3 with c_a = 1e-9, 0, a third of the least; how fast at the slowest.
Matter is inert on these time scales (checked: p6 exact round ripples with matter moving are solved below for l = 0)."""
from modes import *
import p6_exact_round as P6
LAM=1e-3; F=LAM/(1+1.5*LAM); TO=c/KPC*YR
def nu(m,ca):
    J=m.J(); d=1/np.sqrt(m.M2)
    A=J-(ca*m.M1() if ca else 0); return np.linalg.eigvalsh(d[:,None]*A*d[None,:])[::-1]
def fourth(h,n):
    """l=0, c_a=0 a second way: Gam^2 = lam/(2 a0^2 (1+1.5 lam)) min Int r^2 D'((s'/D)')^2 / Int r^2 s^2, s=s'=0 at r0. Unknown w=s'/D on nodes, w(r0)=0"""
    r=h.grid(n,rmin=1e-2); N=len(r)-1; lo,hi=r[:-1],r[1:]; d=hi-lo
    q=0.5*(hi+lo)[:,None]+0.5*d[:,None]*xg; wq=0.5*d[:,None]*wg; t=(q-lo[:,None])/d[:,None]
    A=np.zeros((N+1,N+1)); i=np.arange(N); a=(wq*q*q*h.Dp(q)).sum(1)/d**2
    for x,sx in ((0,-1),(1,1)):
        for y,sy in ((0,-1),(1,1)): np.add.at(A,(i+x,i+y),a*sx*sy)
    # s(q) = -Int_q^{r0} D w : build matrix
    D=h.D(q); cellint=np.zeros((N,N+1)); np.add.at(cellint,(i,i),(wq*D*(1-t)).sum(1)); np.add.at(cellint,(i,i+1),(wq*D*t).sum(1))
    tail=np.vstack([np.cumsum(cellint[::-1],0)[::-1],np.zeros((1,N+1))])   # Int from lo_i
    S=[]; 
    for g in range(len(xg)):
        # Int_q^{hi}: linear quadrature inside the cell with D at its value there
        qq=q[:,g]; f=np.zeros((N,N+1)); u=(hi-qq); tm=(0.5*(qq+hi)-lo)/d; Dm=h.D(0.5*(qq+hi))
        np.add.at(f,(i,i),u*Dm*(1-tm)); np.add.at(f,(i,i+1),u*Dm*tm); S.append(-(f+tail[1:]))
    M=sum((S[g]*(wq[:,g]*q[:,g]**2)[:,None]).T@S[g] for g in range(len(xg)))
    e=1/sl.eigh(M[:N,:N],A[:N,:N],eigvals_only=True)[::-1][:3]; return np.sqrt(LAM/(2*h.acc**2*(1+1.5*LAM))*e)*TO
class Count:
    """l=0 exact forms, everything moves. Number of ripples that grow faster than Gam = negative directions of V + Gam^2 T (Sylvester), signs only"""
    def __init__(s,h,ca,depth=1.,n=240,nout=80):
        X=P6.Exact(h,depth,n=n,nout=nout); LV,LT=X.forms(ca*depth**2,LAM); o=X.oV; t=X.oT; k=o[2]; kb=t[1]
        r=X.r; nc=len(r)-1; m=0.5*(r[1:]+r[:-1]); d=np.diff(r); Am=X.F['A'](m); ph=X.ac*h.r0
        nq=LT.shape[0]-kb; B=np.zeros((LV.shape[0]-k,nq)); i=np.arange(nc)
        for q,sg in ((0,-1),(1,1)):
            nd=i+q; ok=nd>0; B[i[ok],nd[ok]-1]=((sg/d+1/m)/Am)[ok]*r[nd[ok]]/ph
        B[nc:,nc:]=np.eye(LV.shape[0]-k-nc)
        N=k+kb+nq; V=np.zeros((N,N)); T=np.zeros((N,N)); a=slice(0,k); b=slice(k,k+kb); c_=slice(k+kb,N)
        V[a,a]=-LV[:k,:k]; V[a,c_]=-LV[:k,k:]@B; V[c_,a]=V[a,c_].T; V[c_,c_]=-B.T@LV[k:,k:]@B
        T[b,b]=LT[:kb,:kb]; T[b,c_]=LT[:kb,kb:]; T[c_,b]=T[b,c_].T; T[c_,c_]=LT[kb:,kb:]
        s.V,s.T=V,T; s.sub=P6.inertia(-LV[:k,:k])[1]+P6.inertia(LT[:kb,:kb])[1]; s.depth=depth
    def __call__(s,G): return P6.inertia(s.V+(G/TO)**2*s.T)[1]-s.sub       # G in 1/yr
    def slowest(s,lo,hi):
        n0=s(lo)
        if n0==0 or s(hi)==n0: return n0,None
        for _ in range(24):
            m=np.sqrt(lo*hi)
            if s(m)==n0: lo=m
            else: hi=m
        return n0,np.sqrt(lo*hi)
if __name__=='__main__':
    for foot,a0 in FOOT.items():
        h=Halo(a0); print(f"\n=== {foot} ===  growth rate in 1/yr (e-folding time in yr), lam = 1e-3")
        for l in (0,1,2):
            cm=least_ca_nodes(h,l,800)[0][0]
            if l==0: c0=cm
            for ca,tag in ((0.0,'c_a = 0        '),(c0/3,'least(l=0)/3   '),(0.99*c0,'0.99 least(l=0)'),(1e-9,'c_a = 1e-9     ')):
                t=[]
                for n,out in ((100,50),(200,100),(300,150)):
                    e=nu(Modes(h,l,n,out=out),ca); pos=e[e>1e-7*abs(e).max() if ca==0 else e>1e-9*abs(e).max()]; t.append((np.sqrt(F/pos[:3])*TO,len(pos)))
                txt="  ".join(f"{x[0][0]:.4e} ({1/x[0][0]:.4g})" if len(x[0]) else "none" for x in t)
                nx=t[-1][0][1:3]; print(f"   l={l} {tag} slowest: {txt}   next {[f'{x:.3g}' for x in nx]}   growing ripples: {'without end' if ca==0 else t[-1][1]}")
        print("   l=0, c_a=0, fourth-order equation instead:",[f"{fourth(h,n)[0]:.4e}" for n in (100,200,400)],"next",[f"{x:.3g}" for x in fourth(h,400)[1:]])
        for depth,n,nout in ((1.,120,40),(1.,240,80),(30.,240,80),(300.,240,80)):
            for ca,tag in ((1e-6*c0,'1e-6 least'),(c0/3,'least/3'),(1e-9,'1e-9')):
                C=Count(h,ca,depth,n,nout); lo=1e-3/depth; n0,g=C.slowest(lo,1e3/depth)
                more=[C(x) for x in (1e-6,1e-8,1e-9,1e-10)] if depth==1 else ''
                print(f"   l=0 exact, everything moves, depth x{depth:4.0f}, cells {n+nout}, c_a/depth^2 = {tag:10s}: number growing faster than {lo:.0e}/yr: {n0:3d}; slowest rate*depth: {'none' if g is None else f'{g*depth:.4e}/yr'}   numbers faster than 1e-6,1e-8,1e-9,1e-10 /yr: {more}")
