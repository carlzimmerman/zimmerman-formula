"""Blind second program: free mixture fitted by likelihood in the plane (radial, across), units of circular speed."""
import os
os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('VECLIB_MAXIMUM_THREADS','1')
import numpy as np, scipy.sparse as sp
HERE=os.path.dirname(os.path.abspath(__file__)); EXT=os.path.join(HERE,'..','..','_external_data','wpd2b')
Z=np.load(os.path.join(EXT,'lists.npz'))
s,d,M,eps,fin=(Z[k] for k in ('s','d','M','eps','fin')); u=Z['u']; n=len(s)
K4=4.74047e-3; G=4.30091e-3
vc=np.sqrt(G*M/(s*1e3/206264.806))
gN=6.6743e-11*M*1.98892e30/(s*1e3*1.495979e11)**2
LAW={'newt':(0.,1.,1.),'can':(.1614,1.4647,9.36e-11),'alt':(.1917,1.1513,1.13e-10)}
R_=np.stack([u,np.stack([-u[:,1],u[:,0]],1)],1)            # rows: radial, across
C0=np.stack([np.stack([Z['ca'],Z['cx']],1),np.stack([Z['cx'],Z['cd']],1)],1)
sc=K4*d/vc
C=np.einsum('nij,njk,nlk->nil',R_,C0,R_)*(sc**2)[:,None,None]  # stated, units of vc, in the (radial, across) frame
pers=np.einsum('nij,nj->ni',R_,Z['pers'])/vc[:,None]
finv=fin*sc
def accept(w,i=None):
    """w (...,n,2) seen motion in vc; the finder's limit and 3.5 times circular"""
    t=w+pers; q=np.hypot(t[...,0],t[...,1])+1e-12
    sg=np.sqrt((C[:,0,0]*t[...,0]**2+2*C[:,0,1]*t[...,0]*t[...,1]+C[:,1,1]*t[...,1]**2))/q
    return (q<finv+2*sg)&(np.hypot(w[...,0],w[...,1])<3.5)
def boost(law,g):
    b,y,a0=LAW[law]; x=y*a0/g; return (1+b*x/(1+x))**2
def orbits(law,s0,g0,N,rng,outer=1.99,amax=300.):
    """orbits seen at separation s0: velocities (radial, across) in sqrt(GM/s), e, weight for even shapes"""
    b,y,a0=LAW[law]; Y=y*a0/g0; B=1+b; q=np.sqrt(Y)
    def Phi(r):
        at=q*np.arctan(q*r)
        return -B*B/r+2*B*b*(1/r+at)-b*b*(1/r+1.5*at+Y*r/(2*(1+Y*r*r)))
    e=rng.uniform(1e-3,.99999,N); eta=rng.uniform(0,np.pi,N); mu=rng.uniform(0,1,N); psi=rng.uniform(0,2*np.pi,N)
    st=np.sqrt(1-mu*mu); rho=1-e*np.cos(eta); a=1/(rho*st); ak=a*s0
    k=ak<amax; e,eta,mu,psi,st,rho,a,ak=(x[k] for x in (e,eta,mu,psi,st,rho,a,ak))
    rm,rp=a*(1-e),a*(1+e); Pm,Pp=Phi(rm),Phi(rp); L2=2*(Pp-Pm)/(1/rm**2-1/rp**2); E2=2*Pp+L2/rp**2
    def vr_(r): return np.sqrt(np.maximum(E2-2*Phi(r)-L2/r**2,1e-14))
    r=a*rho; vr=vr_(r); W=a*e*np.sin(eta)/vr; T=0; m=48
    for j in range(m):
        h=(j+.5)*np.pi/m; T=T+a*e*np.sin(h)/vr_(a*(1-e*np.cos(h)))
    Na=np.where(ak<5,ak**-1.48,np.where(ak<15,5**(1.83-1.48)*ak**-1.83,5**(1.83-1.48)*15**(outer-1.83)*ak**-outer))
    w=Na*W/(T/m)*a
    vt=np.sqrt(L2)/r; sg=np.where(rng.random(len(r))<.5,1,-1)
    return np.stack([sg*vr*st+vt*np.cos(psi)*mu,vt*np.sin(psi)],1),e,w
# ---- grid and components
H=.04; NQ=126; NF=384
jx,jy=np.meshgrid(np.arange(NQ),np.arange(NQ),indexing='ij'); CELL=np.flatnonzero((np.hypot(jx,jy)*H<4.95).ravel()); INV=-np.ones(NQ*NQ,int); INV[CELL]=np.arange(len(CELL))
PULL=np.array([.4,.55,.7,.8,.88,.94]+list(np.round(np.arange(1,1.6001,.04),2))+[1.68,1.78,1.9,2.05,2.25,2.5,2.85,3.3,4.])
MULT=np.array([1,1.05,1.12,1.22,1.36,1.55,1.8,2.15,2.6,3.2])
SH=np.array([-9.,0.,1.,3.] if os.environ.get('ROUND') else [0.,1.,3.]); KN=np.array([0,.1,.2,.32,.46,.62,.8,1,1.22,1.46,1.72,2,2.3,2.65,3.05,3.5])
SB=np.array([30,35,41,49,60.01]); SBIN=np.clip(np.digitize(s,SB)-1,0,3)
def rings():
    f=np.fft.fftfreq(NF)*NF*H; rr=np.hypot(*np.meshgrid(f,f,indexing='ij')); out=[]
    for k,c in enumerate(KN):
        if k==0: r=(rr==0)*1.
        else:
            lo=KN[k-1]; hi=KN[k+1] if k+1<len(KN) else c+.45
            r=np.interp(rr,[lo,c,hi],[0,1,0])/np.maximum(rr,H/3)
        out.append(np.fft.rfft2(r/r.sum()).real)
    return out
def table(law,pulls,b,outer,seed,N=1500000):
    rng=np.random.default_rng(seed); q=SBIN==b
    v,e,w=orbits(law,np.exp(np.log(s[q]).mean()),np.exp(np.log(gN[q]).mean()),N,rng,outer)
    ms=np.exp(.025*rng.standard_normal(len(w))); av=np.abs(v)*ms[:,None]/H; F=rings()
    T=np.empty((len(CELL),len(pulls)*len(SH)*len(KN)),np.float32); c=0
    for p in pulls:
        x=av*np.sqrt(p); i=x.astype(int); f=x-i
        for x0 in SH:
            ww=w*(e**x0 if x0>=0 else (1-e)**6); ww=ww/ww.sum()/4; g=np.zeros(NF*NF)
            for a in (0,1):
                for bb in (0,1):
                    wt=ww*np.abs(1-a-f[:,0])*np.abs(1-bb-f[:,1])
                    X,Yy=i[:,0]+a,i[:,1]+bb
                    g+=np.bincount(X*NF+Yy,wt,NF*NF)
            g=g.reshape(NF,NF); r=(-np.arange(NF))%NF; g=g+g[r]; g=g+g[:,r]    # the four mirror images
            fg=np.fft.rfft2(g)
            for ft in F: T[:,c]=np.fft.irfft2(fg*ft,s=(NF,NF))[:NQ,:NQ].ravel()[CELL]; c+=1
    return T            # mass a node, full plane sums to 1
def noise_nodes():
    z=np.linspace(-2.6,2.6,9); g=np.exp(-z*z/2); g/=g.sum(); z=z/np.sqrt((g*z*z).sum())
    a,b=np.meshgrid(z,z); return np.stack([a.ravel(),b.ravel()],1),np.outer(g,g).ravel()
CT=1.17*C; LCH=np.linalg.cholesky(CT)
def acc_matrix():
    """chance that a pair with true motion at a node (and its mirrors) is kept"""
    z,g=noise_nodes(); A=np.zeros((n,len(CELL)),np.float32); x=jx.ravel()[CELL]*H; y=jy.ravel()[CELL]*H
    for sx in (1,-1):
        for sy in (1,-1):
            k=((sx>0)|(x>0))&((sy>0)|(y>0)); v=np.stack([sx*x,sy*y],1)[k]; acc=np.zeros((k.sum(),n),np.float32)
            for zz,gg in zip(z,g): acc+=gg*accept(v[:,None,:]+(LCH@zz)[None])
            A[:,k]+=acc.T
    return A
def data_matrix(w):
    """rows pairs, columns nodes: density of the seen motion given a true motion at the node"""
    I,J,V=[],[],[]
    for i in range(n):
        c=CT[i]+np.outer(w[i],w[i])*(1.5*eps[i])**2-np.eye(2)*H*H/6
        ev,U=np.linalg.eigh(c); ev=np.maximum(ev,(.62*H)**2); ci=(U/ev)@U.T; r=5*np.sqrt(ev[1])
        a=np.arange(np.ceil((w[i,0]-r)/H),(w[i,0]+r)/H).astype(int); b=np.arange(np.ceil((w[i,1]-r)/H),(w[i,1]+r)/H).astype(int)
        A,B=np.meshgrid(a,b,indexing='ij'); A=A.ravel();B=B.ravel(); k=(abs(A)<NQ)&(abs(B)<NQ); A=A[k];B=B[k]
        j=INV[abs(A)*NQ+abs(B)]; k=j>=0; A=A[k];B=B[k];j=j[k]
        x=A*H-w[i,0]; y=B*H-w[i,1]
        V.append(np.exp(-.5*(ci[0,0]*x*x+2*ci[0,1]*x*y+ci[1,1]*y*y))/(2*np.pi*np.sqrt(ev[0]*ev[1]))); J.append(j); I.append(np.full(len(j),i))
    return sp.csr_matrix((np.concatenate(V).astype(np.float32),(np.concatenate(I),np.concatenate(J))),shape=(n,len(CELL)))
def stranger():
    """evenly over the finder's circle: density, and share kept after the cut at 3.5"""
    rng=np.random.default_rng(5); R=finv+3*np.sqrt(np.maximum(C[:,0,0],C[:,1,1])); a=rng.random((20000,1))**.5*R; t=rng.random((20000,1))*2*np.pi
    w=np.stack([a*np.cos(t),a*np.sin(t)],-1)-pers; return 1/(np.pi*R*R),accept(w).mean(0)
# ---- fit
def nnqp(Q,b,x):
    """min x'Qx/2 - b'x, x>=0, active set from x"""
    act=x>0; tol=1e-9*np.abs(b).max()
    for _ in range(400):
        while act.any():
            k=np.flatnonzero(act); z=np.linalg.solve(Q[np.ix_(k,k)],b[k])
            if (z>0).all(): x=np.zeros_like(x); x[k]=z; break
            neg=z<=0; t=np.min(x[k][neg]/(x[k][neg]-z[neg])); xn=x[k]+t*(z-x[k]); xn[neg&(xn<=1e-13*xn.max())]=0
            if (xn>0).all(): xn[np.flatnonzero(neg)[np.argmin(xn[neg])]]=0
            x=np.zeros_like(x); x[k]=xn; act=x>0
        g=b-Q@x; g[act]=-np.inf; j=np.argmax(g)
        if g[j]<=tol: break
        act=act.copy(); act[j]=True
    return x
def lnL(F,P,w): return np.log(F@w).sum()-np.log(P@w).sum()
def fit(F,P,w=None,grp=48,gap=.04,itmax=150):
    """largest sum log(Fw/Pw), w>=0. Newton steps on a growing set of components. returns lnL, w, gap"""
    K=F.shape[1]
    if w is None: w=np.zeros(K); w[-1]=.05; w[::max(1,K//40)]+=.02
    f,p=F@w,P@w; L=np.log(f).sum()-np.log(p).sum()
    for it in range(itmax):
        g=F.T@(1/f)-P.T@(1/p); tot=w.sum(); mg=g.max()*tot
        if mg<gap: break
        k=np.flatnonzero(w>1e-9*tot); w2=np.zeros(K); w2[k]=w[k]; pad=-(-K//grp)*grp; gg=np.full(pad,-np.inf); gg[:K]=g
        c=gg.reshape(-1,grp).argmax(1)+np.arange(pad//grp)*grp; c=c[(c<K)]; c=c[g[c]>0]; k=np.union1d(k,c)
        S=F[:,k]/f[:,None]; Q=S.T@S; Q[np.diag_indices(len(k))]*=1+1e-7
        cc=P[:,k].T@(1/p); x=nnqp(Q,2*S.sum(0)-cc,w2[k]); dd=np.zeros(K); dd[k]=x; dd-=w2; t=1.
        fd,pd=F[:,k]@dd[k],P[:,k]@dd[k]; f=F[:,k]@w2[k]; p=P[:,k]@w2[k]; ok=False
        for _ in range(25):
            f1,p1=f+t*fd,p+t*pd
            if f1.min()>0 and p1.min()>0:
                L1=np.log(f1).sum()-np.log(p1).sum()
                if L1>L: ok=True; break
            t/=2
        if not ok: break
        w=np.maximum(w2+t*dd,0); q=w.sum(); w/=q; f=f1/q; p=p1/q; L=L1
    return L,w,mg
GRID=PULL[(PULL>=.94)&(PULL<=1.9)]
class Model:
    """tables on disk, tag by outer slope"""
    def __init__(self,tag='o199'):
        self.tag=tag; self.dir=os.path.join(EXT,'tab_'+tag); self.sf,self.sp=stranger()
    def fam(self,name): return [np.load(f'{self.dir}/{name}_{b}.npy',mmap_mode='r') for b in range(4)],np.load(f'{self.dir}/P_{name}.npy')
    def F(self,name,Ds):
        T,P=self.fam(name); out=[np.empty((n,P.shape[1]+1)) for _ in Ds]
        for b in range(4):
            q=np.flatnonzero(SBIN==b); Tb=np.asarray(T[b])
            X=sp.vstack([D[q] for D in Ds])@Tb
            for i in range(len(Ds)): out[i][q,:-1]=X[i*len(q):(i+1)*len(q)]
        P=np.column_stack([P,self.sp]).astype(float); m=P.mean(0)
        for o in out: o[:,-1]=self.sf; o/=m; np.maximum(o,1e-12,out=o)
        return out,P/m
    def run(self,ws,laws=('can','alt'),newton=True,extra=()):
        """extra: names of further law families (shifted masses)"""
        Ds=[data_matrix(w) for w in ws]; res=[{} for _ in ws]; nb=len(SH)*len(KN)
        Fs,P=self.F('newt',Ds)
        for r,F in zip(res,Fs):
            w=None; Dg=[]; gp=0
            for g in (list(GRID[::-1]) if newton else [])+[PULL[0]]:
                j=int(np.argmin(abs(PULL-g)))*nb; w0=None
                if w is not None: w0=np.zeros(F.shape[1]-j); w0[-len(w):]=w
                L,w,m=fit(F[:,j:],P[:,j:],w0); gp=max(gp,m); Dg.append(L)
            r['L0']=Dg[-1]; r['D']=2*(Dg[-1]-np.array(Dg[:-1][::-1])); r['gap']=gp
        del Fs
        for name in list(laws)+list(extra):
            Fs,P=self.F(name,Ds)
            for r,F in zip(res,Fs): L,w,m=fit(F,P); r[name]=2*(r['L0']-L); r['gap']=max(r['gap'],m)
            del Fs
        return res
def ceiling(D,line):
    """largest pull with misfit under the line, straight between grid pulls"""
    D=np.maximum.accumulate(D)
    if D[0]>line: return GRID[0]
    if D[-1]<=line: return GRID[-1]
    j=np.flatnonzero(D>line)[0]; return GRID[j-1]+(line-D[j-1])/(D[j]-D[j-1])*(GRID[j]-GRID[j-1])
# ---- made-up skies, from single orbits at each pair's own separation and pull
GB=np.unique(np.round(np.log(s)/.09).astype(int)*1000+np.round(np.log(gN)/.25).astype(int),return_inverse=True)[1]
class Sky:
    def __init__(self,law,seed,N=150000):
        rng=np.random.default_rng(seed); self.pool=[orbits(law,np.exp(np.log(s[GB==b]).mean()),np.exp(np.log(gN[GB==b]).mean()),N,rng) for b in range(GB.max()+1)]
    def make(self,rng,hid,x,strange=.02,g=1.):
        out=np.zeros((n,2)); todo=np.ones(n,bool)
        while todo.any():
            v=np.zeros((n,2))
            for b in np.unique(GB[todo]):
                q=np.flatnonzero((GB==b)&todo); V,e,w=self.pool[b]; c=np.cumsum(w*e**x); v[q]=V[np.searchsorted(c,rng.random(len(q))*c[-1])]
            h=rng.random((n,2))<hid/2.; m=1+(h*rng.uniform(.05,.7,(n,2))).sum(1)/1.5
            v*=np.sqrt(g*m*np.exp(.05*rng.standard_normal(n)))[:,None]
            for c in (0,1):
                k=np.exp(rng.uniform(np.log(.03),np.log(3),n))*h[:,c]; t=rng.standard_normal((n,3)); v+=k[:,None]*t[:,:2]/np.linalg.norm(t,axis=1)[:,None]
            st=rng.random(n)<strange; R=finv+1; a=np.sqrt(rng.random(n))*R; t=rng.random(n)*2*np.pi
            v=np.where(st[:,None],np.stack([a*np.cos(t),a*np.sin(t)],1)-pers,v)
            o=(v+np.einsum('nij,nj->ni',LCH,rng.standard_normal((n,2))))*(1+1.5*eps*rng.standard_normal(n))[:,None]
            k=todo&accept(o); out[k]=o[k]; todo&=~k
        return out
