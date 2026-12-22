"""Blind check: stacks, jackknife, fits of N and A."""
import os
from common import *
import law
_t=TMP+'tab_v1.npz'
if os.path.exists(_t): _d=np.load(_t); TAB={k:_d[k] for k in _d.files}
else:
    TAB={f+'_'+str(int(rc)):law.ring_table(a,rc) for f,a in law.A0.items() for rc in(1000.,3000.)}; np.savez(_t,**TAB)
_pz=np.load(TMP+'patches.npz')
def patch(ra,dec):
    s=dec<-15; p=np.zeros(len(ra),int)
    for reg,o,q in(('north',0,~s),('south',20,s)):
        st=np.searchsorted(_pz[reg+'_e'],ra[q]); p[q]=o+2*st+(dec[q]>_pz[reg+'_m'][st])
    return p
class Sample:
    """tag W or S; per-lens sums aligned with the lens table (NaN where not measured)"""
    def __init__(s,tag,suf='',rsuf=None,regs=('north','south')):
        rsuf=suf if rsuf is None else rsuf
        s.T=dict(np.load(TMP+tag+'.npz')); n=len(s.T['ra']); s.o=np.zeros((n,NR,5)); s.ro=[];s.own=[];rp=[]
        s.meas=np.zeros(n,bool)
        for r in regs:
            if not os.path.exists(TMP+f'sum_{tag}_{r}{suf}.npz'): continue
            q=np.load(TMP+f'sum_{tag}_{r}{suf}.npz'); s.o[q['k']]=q['o']; s.meas[q['k']]=True
            R=np.load(TMP+f'rand_{tag}_{r}.npz'); s.ro.append(np.load(TMP+f'rsum_{tag}_{r}{rsuf}.npy')); s.own.append(R['own']); rp.append(patch(R['ra'],R['dec']))
        s.ro=np.concatenate(s.ro).astype(float); s.own=np.concatenate(s.own); s.rp=np.concatenate(rp); s.p=patch(s.T['ra'],s.T['dec'])
        s.nr=np.bincount(s.own,minlength=n)
    def stack(s,mask,w=None,boost=True,m=None,rand=True,rmask=None):
        return Stack(s,mask&s.meas,w,boost,m,rand,rmask)
class Stack:
    def __init__(st,s,mask,w,boost,m,rand,rmask):
        i=np.flatnonzero(mask); w=np.ones(len(i)) if w is None else w[i]; p=s.p[i]; st.n=len(i); o=s.o[i]
        A=np.stack([np.stack([np.bincount(p,w*o[:,k,j],minlength=40) for j in range(5)],-1) for k in range(NR)],1)  # 40,NR,5
        a=np.bincount(p,w,minlength=40)
        full=np.zeros(len(s.p)); full[i]=w; rk=np.flatnonzero(full[s.own]>0) if rmask is None else np.flatnonzero((full[s.own]>0)&rmask)
        rw=full[s.own[rk]]/s.nr[s.own[rk]]; rp=s.rp[rk]; ro=s.ro[rk]
        B=np.stack([np.stack([np.bincount(rp,rw*ro[:,k,j],minlength=40) for j in range(5)],-1) for k in range(NR)],1); b=np.bincount(rp,rw,minlength=40)
        def est(A,a,B,b):
            W=A[:,0]; d=A[:,1]/W; x=A[:,2]/W; rd=B[:,1]/B[:,0]; rx=B[:,2]/B[:,0]; bo=(W/a)/(B[:,0]/b)
            f=bo if boost else 1.; r=1. if rand else 0.
            return np.stack([d*f-r*rd,x*f-r*rx,rd,bo,rx])
        st.used=(a>0); ks=np.flatnonzero(st.used|(b>0))
        full_=est(A.sum(0),a.sum(),B.sum(0),b.sum()); J=np.array([est(A.sum(0)-A[k],a.sum()-a[k],B.sum(0)-B[k],b.sum()-b[k]) for k in ks]); nj=len(ks)
        st.nj=nj; st.ds,st.dx,st.rd,st.boost,st.rx=full_; dJ=J-J.mean(0)
        st.cov=(nj-1)/nj*np.einsum('kr,ks->rs',dJ[:,0],dJ[:,0]); st.covx=(nj-1)/nj*np.einsum('kr,ks->rs',dJ[:,1],dJ[:,1])
        st.covr=(nj-1)/nj*np.einsum('kr,ks->rs',dJ[:,2],dJ[:,2]); st.eb=np.sqrt((nj-1)/nj*(dJ[:,3]**2).sum(0))
        st.J=J[:,0]; st.ks=ks
        st.shape=np.sqrt(A[...,4].sum(0))/A[...,0].sum(0)*(st.boost if boost else 1)
        st.err=np.sqrt(np.diag(st.cov)); st.wn=(w.sum()**2)/np.sum(w**2)
        # mass histograms per ring for the law's prediction
        if m is not None:
            mm=m[i]; st.mm=np.average(mm,weights=w); st.ok=np.all(np.isfinite(mm)); g=law.LM; st.H=[]
            f=(mm-g[0])/(g[1]-g[0]); l=f.astype(int); f=f-l
            st.H=np.stack([(np.bincount(l,w*o[:,k,0]*(1-f),minlength=len(g))+np.bincount(l+1,w*o[:,k,0]*f,minlength=len(g)))/np.sum(w*o[:,k,0]) for k in range(NR)])
            st.z=np.average(s.T['z'][i],weights=w)
    def model(st,logN,key):
        t=np.exp(np.array([np.interp(law.LM+logN,law.LM,TAB[key][:,k]) for k in range(NR)])); return (st.H*t).sum(1)
    def icov(st,r=RING,x=False):
        c=(st.covx if x else st.cov)[np.ix_(r,r)]; h=(st.nj-len(r)-2)/(st.nj-1); return np.linalg.inv(c)*h
    def prof(st,key,r=RING,scale=1.,grid=np.arange(-2.5,3.0001,0.01)):
        ic=st.icov(r); M=np.array([st.model(g,key)[r] for g in grid]); d=st.ds[r]*scale-M; return grid,np.einsum('gi,ij,gj->g',d,ic,d)
    def N(st,key,r=RING):
        g,c=st.prof(key,r); i=c.argmin(); lo,hi=rng(g,c)
        g1,c1=st.prof(key,r,1/1.1); g2,c2=st.prof(key,r,1.1)
        return dict(N=10**g[i],lo=10**lo,hi=10**hi,lo_w=10**rng(g1,c1)[0],hi_w=10**rng(g2,c2)[1],chi2=c[i],ndof=len(r)-1)
    def A(st,key,r=RING,logN=0.):
        m=st.model(logN,key)[r]; ic=st.icov(r); v=1/(m@ic@m); a=v*(m@ic@st.ds[r]); d=st.ds[r]-a*m; return a,np.sqrt(v),d@ic@d
    def Ajack(st,key,r=RING):
        """amplitude per jackknife sample, weights fixed"""
        m=st.model(0.,key)[r]; ic=st.icov(r); v=1/(m@ic@m); return v*(st.J[:,r]@ic@m)
    def chi_cross(st,r=RING):
        d=st.dx[r]; return d@st.icov(r,True)@d
    def chi_rand(st,r=RING):
        c=st.covr[np.ix_(r,r)]; h=(st.nj-len(r)-2)/(st.nj-1); return st.rd[r]@(np.linalg.inv(c)*h)@st.rd[r]
def rng(g,c,d=4.):
    i=c.argmin(); t=c-c[i]-d
    l=np.flatnonzero(t[:i]>0); h=np.flatnonzero(t[i:]>0)
    lo=g[0] if len(l)==0 else np.interp(0,[-t[l[-1]],-t[l[-1]+1]],[g[l[-1]],g[l[-1]+1]])
    hi=g[-1] if len(h)==0 else np.interp(0,[t[i+h[0]-1],t[i+h[0]]],[g[i+h[0]-1],g[i+h[0]]])
    return lo,hi
