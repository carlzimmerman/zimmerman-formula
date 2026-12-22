"""I1, second task (after the opening, exploration): may galaxies of weak and strong pull have different stars? Own code. python3 -I i1_halves.py dir
one = one set of common numbers; halves = every common number (a0 too) and the size free in each half; shared = star and gas numbers free in each half, but ONE a0 and ONE size."""
import sys,warnings; sys.path.insert(0,sys.argv[1]); warnings.filterwarnings('ignore'); import types,copy,time
from i1_compare import *
FR=[0,1,2,3,4,5,7]; SC=np.array([.15,.2,.1,.35,.2,.03,0,.4])
GA=['gs','gt','gg','ms','mt','mg','T','gk','rd','R','Rd','inc','W','idx','y','e','sd','x','m','n','u','f0','vr','vtop','sD','sH','w','sc']
def make(law='A',dist=0):
    s=Sam('locked',law); s.sc=np.array([np.sqrt(75/67.4) if dist and how[data()[0]['n'][i]].startswith('Cosmic') else 1. for i in s.idx])[:,None]; b=Sam.nodes
    s.nodes=types.MethodType(lambda self,p,**k:b(self,p,**k)*self.sc,s); s.b0=b; return s
def take(s,i):
    o=copy.copy(s)
    for k in GA: setattr(o,k,getattr(s,k)[i])
    o.dB=[q[i] for q in s.dB]; o.dH=[q[i] for q in s.dH]; o.ng=len(o.y); o.nodes=types.MethodType(lambda self,p,**k:self.b0(self,p,**k)*self.sc,o); return o
def prop(s): f=A0U; return dict(pull=(s.gg[:,9]+.5*s.gs[:,9])/f,stars=.5*s.ms[:,9]/s.R[:,9]**2/np.pi/1e6,length=s.rd,tilt=s.inc)
def shared(P,law,size=None):
    """P: list of samples; one a0 and one size, five numbers each"""
    for q in P: q.law=law
    n=len(P); hs=size is None
    def un(q):
        o=[]
        for j in range(n): p=P0.copy(); p[0]+=q[0]*SC[0]; p[1:6]+=q[1+5*j:6+5*j]*SC[1:6]; p[7]=q[-1]*SC[7] if hs else size; o.append(p)
        return o
    def fn(q): v=-sum(s.lnl(p,h0)+s.prior(p,SP) for s,p in zip(P,un(q))); return v if np.isfinite(v) else 1e10
    r=minimize(fn,np.zeros(1+5*n+hs),method='BFGS',options=dict(gtol=.03,eps=1e-3,maxiter=80)); return un(r.x),2*r.fun
def fit(s,law,size=None): s.law=law; p,l,e,_=s.fit(h0,fixed={} if size is None else {7:size}); return p,l,e[7]
def wm(a,b): w=np.array([1/a[2]**2,1/b[2]**2]); return float((w@[a[0][7],b[0][7]])/w.sum())
def boot(a):
    dist,seed,W=a; s=make('A',dist); y=prop(s)['pull']; r=np.random.default_rng(seed); i=r.integers(0,s.ng,s.ng); s=take(s,i); y=y[i]; P=[take(s,np.where(y<1.45)[0]),take(s,np.where(y>=1.45)[0])]; o=[]
    for law in 'AB':
        z=[fit(q,law)[0][7] for q in P]; o+=[z[0],z[1],W[law]*z[0]+(1-W[law])*z[1],shared(P,law)[0][0][7]]
    return dist,o
def main(dist):
    s=make('A',dist); y=prop(s)['pull']; P=[take(s,np.where(y<1.45)[0]),take(s,np.where(y>=1.45)[0])]; out=[f"--- distances {'to 67.4' if dist else 'as first run'}: galaxies {P[0].ng} weak, {P[1].ng} strong"]; K={}; W={}
    o=fit(s,'A',0.); h=[fit(q,'A',0.) for q in P]; sh=shared(P,'A',0.); K['round']=[x[0].tolist() for x in h]; f=lambda p:f"a0 {np.exp(p[0]):.2f} slope {p[1]:.2f} gas {10**p[2]:.2f} round {p[3]:.2f} heavy {1+p[4]:.2f} grad {p[5]:+.3f}"
    out+=[f"round relation, one set {f(o[0])}",f"   weak   {f(h[0][0])}",f"   strong {f(h[1][0])}",f"   gain with halves {o[1]-h[0][1]-h[1][1]:.1f} for 6 more numbers; stars in halves but one a0 ({np.exp(sh[0][0][0]):.2f}) {o[1]-sh[1]:.1f} for 5 more"]
    for law in 'AB':
        a=fit(s,law); z=[fit(q,law) for q in P]; c=shared(P,law); e=1/z[0][2]**2; W[law]=e/(e+1/z[1][2]**2); c1=shared(P,law,1.)[1]
        out.append(f"{law}: one set {a[0][7]:+.2f}; weak {z[0][0][7]:+.2f} +- {z[0][2]:.2f}, strong {z[1][0][7]:+.2f} +- {z[1][2]:.2f} (curvature), weighted {wm(*z):+.2f}; one a0 and one size {c[0][0][7]:+.2f} (a0 {np.exp(c[0][0][0]):.2f}; held at 0 costs {sh[1]-c[1]:.1f}, at 1 {c1-c[1]:.1f})")
    z=[fit(q,'A',1.) for q in P]; K['action']=[x[0].tolist() for x in z]; return dist,out,K,W
def split(a):
    nm,cut,seed=a; s=make(); g=prop(s); r=np.random.default_rng(seed)
    if nm=='random': m=r.permutation(s.ng)<368
    else: m=g[nm]<(np.median(g[nm]) if cut is None else cut)
    P=[take(s,np.where(m)[0]),take(s,np.where(~m)[0])]; l=sum(fit(q,'A',0.)[1] for q in P); o=[nm,cut,m.sum(),l]
    if nm!='random':
        for law in 'AB': z=[fit(q,law) for q in P]; o+=[z[0][0][7],z[1][0][7],wm(*z),shared(P,law)[0][0][7]]
    return o
def mock(a):
    truth,seed,K=a; s=make(); g=prop(s)['pull']; I=[np.where(g<1.45)[0],np.where(g>=1.45)[0]]; r=np.random.default_rng(seed); ng=s.ng; V=np.zeros((ng,61)); z=np.clip(r.normal(size=(40,3)),-2.5,2.5); q=r.integers(0,40,ng); s.law='A'
    for p,ii in zip(K,I):
        H=np.zeros(ng,bool); H[ii]=1
        for t in range(40):
            for sh in np.unique(s.sH):
                i=np.where((q==t)&H&(s.sH==sh))[0]
                if len(i): V[i]=take(s,i).nodes(np.array(p),dls=z[t,0]*.1*L10,dlg=z[t,1]*sh,dct=z[t,2]*.2)
    V*=np.exp(np.hypot(np.radians(4)/np.tan(np.radians(s.inc)),.5*s.sD)*r.normal(size=ng))[:,None]; m=np.einsum('gbn,gn->gb',s.W,V); vr=s.vr.copy(); base=vr/np.where(s.m,s.f0[:,None],1.); s.set_ref(m)
    L=np.linalg.cholesky(s.cov_noise(h0)); y=m+np.einsum('gab,gb->ga',L,r.normal(size=m.shape))*np.sqrt(6/r.chisquare(6,ng))[:,None]*s.vr+s.sd*(5*r.normal(size=ng))[:,None]; s.y=y*s.m
    f=np.array([np.median(s.y[i][s.m[i]]/base[i][s.m[i]]) for i in range(ng)]); s.f0=f; s.set_ref(base*f[:,None]); P=[take(s,i) for i in I]; a1=fit(s,'A'); z=[fit(x,'A') for x in P]; g0=fit(s,'A',0.)[1]-sum(fit(x,'A',0.)[1] for x in P)
    return truth,[a1[0][7],wm(*z),shared(P,'A')[0][0][7],g0]
if __name__=='__main__':
    t0=time.time(); O=open('I1_halves.out','w')
    def p(*a): print(*a,flush=True); print(*a,file=O,flush=True)
    p(__doc__.split('\n',1)[1]); R={}
    with Pool(6) as po:
        for d,o,K,W in po.imap(main,[0,1]): R[d]=(K,W); p('\n'.join(o))
        z=po.map(boot,[(d,i,R[d][1]) for d in (0,1) for i in range(60)],chunksize=1)
        for d in (0,1): a=np.array([x[1] for x in z if x[0]==d]); p(f"resampled errors (60), distances {d}: A weak, strong, weighted, one a0 and size",a[:,:4].std(0,ddof=1).round(2),'| B',a[:,4:].std(0,ddof=1).round(2),'| means',a.mean(0).round(2))
        s=make(); one=fit(s,'A',0.)[1]
        z=po.map(split,[('pull',c,0) for c in (.75,1.0,1.45,2.2,None)]+[('stars',None,0),('length',None,0),('tilt',None,0)]+[('random',None,i) for i in range(40)],chunksize=1)
        for x in z:
            if x[0]!='random': p(f"split by {x[0]} at {x[1] or 'median'} ({x[2]} below): round relation gains {one-x[3]:.1f} | A low, high, weighted, one a0 and size",np.round(x[4:8],2),'| B',np.round(x[8:],2))
        a=np.array([one-x[3] for x in z if x[0]=='random']); p(f"40 random splits: gain mean {a.mean():.1f}, 95 per cent {np.percentile(a,95):.1f}, largest {a.max():.1f}")
        z=po.map(mock,[(t,500+i,R[0][0][t]) for t in ('round','action') for i in range(12)],chunksize=1)
        for t in ('round','action'): a=np.array([x[1] for x in z if x[0]==t]); p(f"simulated, truth {t}, halves with their own numbers (12): A one set, halves weighted, one a0 and size; gain of the round relation: mean",a.mean(0).round(2),'spread',a.std(0,ddof=1).round(2))
    p(f"{time.time()-t0:.0f} s")
