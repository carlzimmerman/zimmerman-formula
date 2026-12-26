"""HBM4 second program: population likelihood with the chance to be found, and the sampler."""
import load as ld, lines as ln, numpy as np, ctypes, os
from scipy.special import ndtr, ndtri, i0e
from scipy.interpolate import CubicSpline
C10=np.log(10.); KERN=ln.KERN; LW0,LW1=np.log(5.),np.log(1400.)
def ptr(a): return a.ctypes.data_as(ctypes.c_void_p)
def hats(nodes,sub):
    """fine points between nodes and their hat weights; each node's weights sum to 1 over the fine points"""
    n=len(nodes); h=nodes[1]-nodes[0]; x=nodes[0]+h*np.arange((n-1)*sub+1)/sub; i=np.minimum(np.arange(len(x))//sub,n-2); t=(x-nodes[i])/h
    w=np.stack([1-t,t],1); w[[0,-1]]*=.5; s=np.zeros(n); np.add.at(s,i,w[:,0]); np.add.at(s,i+1,w[:,1]); hn=s/s.max()
    return x,i.astype('i4'),np.stack([w[:,0]/s[i],w[:,1]/s[i+1]],1).ravel(),hn
class Grid:
    def __init__(g,sp):
        c=ln.SPEC[sp]; g.sp=sp; g.U,g.S,g.R=ln.nodes(sp); a,b,d=c['sub']; g.ns,g.nr=len(g.S),len(g.R); g.N=g.ns*g.nr
        g.M=2*(int(np.ceil(np.log(150)/c['dlnV']))//2)+1; g.lv=np.linspace(np.log(4),np.log(600),g.M); g.nI=c['nI']
        lf,g.m0,g.mw,g.mh=hats(g.lv,a); g.Vf=np.exp(lf); g.sf,g.s0,g.sw,g.sh=hats(g.S,d); g.rf,g.r0,g.rw,g.rh=hats(g.R,d)
        e=np.linspace(0,np.pi/2,g.nI*b+1); mid=.5*(e[1:]+e[:-1]); g.sini=np.sin(mid); w=np.cos(e[:-1])-np.cos(e[1:]); g.ic=(np.arange(g.nI*b)//b).astype('i4')
        g.iflat=np.bincount(g.ic,w); g.iw=w/g.iflat[g.ic]; g.ci=np.bincount(g.ic,w*np.cos(mid))/g.iflat        # mean cos i of a cell
        g.Bs=CubicSpline(g.S,np.eye(g.ns))(g.sf); g.Br=CubicSpline(g.R,np.eye(g.nr))(g.rf); g.uf=np.arange(0,300.01,.25); g.Bu=CubicSpline(g.U,np.eye(len(g.U)))(g.uf)
        # coarse cells for the chance to be found: every second V node, pairs of tilt cells
        g.Ms=(g.M+1)//2; g.lvs=g.lv[::2]; g.Up=np.zeros((g.M,g.Ms)); i=np.arange(g.M); g.Up[i,i//2]+=.5; g.Up[i,(i+1)//2]+=.5
        g.nIs=g.nI//2+g.nI%2; es=np.minimum(np.arange(g.nIs+1)*2,g.nI)*np.pi/2/g.nI; g.cis=.5*(np.cos(es[:-1])+np.cos(es[1:])); g.icp=np.arange(g.nI)//2
        g.tm=ln.templates(sp)
    def build(g,lnL,xR,k):
        L=np.exp(np.minimum(np.einsum('sa,rb,uc,cab->sru',g.Bs,g.Br,g.Bu,lnL-lnL.max(),optimize=True),3.)).astype('f4'); L[L<1e-20]=0
        K=np.zeros((g.M,g.N,g.nI),'f4'); d=ctypes.c_double
        KERN.kgrid(ptr(np.ascontiguousarray(L)),len(g.sf),len(g.rf),len(g.uf),d(.25),ptr(g.sf),ptr(g.rf),ptr(g.s0),ptr(g.sw),ptr(g.r0),ptr(g.rw),g.ns,g.nr,
            ptr(g.Vf),ptr(g.m0),ptr(g.mw),len(g.Vf),g.M,ptr(g.sini),ptr(g.iw),ptr(g.ic),len(g.sini),g.nI,d(xR),d(k),ptr(K)); return K
    def widths(g,xR,k,which):
        """index of ln W for every galaxy on the coarse cells"""
        W=g.tm['W'+which]; X=np.zeros((len(xR),g.Ms,g.N,g.nIs),'u1'); s=np.repeat(g.S,g.nr); r=np.tile(g.R,g.ns); si=np.sqrt(1-g.cis**2); du=g.U[1]
        W=W.reshape(len(g.U),-1); n=np.arange(g.N)[None,:,None]
        for j,x in enumerate(xR): X[j]=windex(modelW(W,du,vrot(np.exp(g.lvs)[:,None],s,r,x,k)[...,None]*si,n))
        return X
def vrot(VR,sig,rt,xR,k): vf=VR/(1-np.exp(-xR/rt)); return np.sqrt(np.maximum(vf*vf-k*sig*sig,1.))
def modelW(W,du,u,n):
    t=np.minimum(u,299.9999)/du; i=t.astype(int); i=np.minimum(i,len(W)-2); f=t-i; w=W[i,n]*(1-f)+W[i+1,n]*f; return w*np.maximum(u/300,1)
def windex(W): return np.clip((np.log(W)-LW0)/(LW1-LW0)*256,0,255).astype('u1')
WC=np.exp(LW0+(np.arange(256)+.5)/256*(LW1-LW0))

SH=['D','s','f','sig0','rt0','ts','tr','q0']
class Model:
    """samples: dict s -> (g, K or None, X). opt: rows of the brief"""
    def __init__(m,grid,data,a0,f1=False,q0=None,nochance=False,sig0c=7.5,keep=None):
        m.g=grid; m.sm=sorted(data); m.f1,m.q0,m.nochance,m.sig0c=f1,q0,nochance,sig0c; m.d={}
        for s in m.sm:
            g,K,X=data[s]; m.d[s]=dict(g=g,K=K,X=X,lv=np.log(ld.vlaw(g,a0)),q=g['q'],J=len(g['q']))
        m.names=list(SH)
        for s in m.sm: m.names+=['gg'+s,'e'+s]
        if not nochance: m.names+=[n for s in m.sm for n in (['tA'] if s=='A' else ['dA','wA'])]
        if f1: m.names.remove('f')
        if q0: m.names.remove('q0')
        b=dict(D=(-1.6,.8),s=(.02,.8),f=(0,1),sig0=(4,12),rt0=(.02,1.4),ts=(.3,3),tr=(.06,.6),q0=(.15,.5),ggA=(-1,3),ggC=(-1,3),eA=(.02,.2),eC=(.02,.2),tA=(3,7),dA=(-.2,.8),wA=(.03,.3))
        m.lo=np.array([b[n][0] for n in m.names],float); m.hi=np.array([b[n][1] for n in m.names],float); m.fast=[i for i,n in enumerate(m.names) if n in ('D','s','f','q0','ggA','ggC','eA','eC')]
        m.cK={}; m.cS={}
    def prior(m,p):
        if (p<=m.lo).any() or (p>=m.hi).any(): return -np.inf
        d=dict(zip(m.names,p)); return -.5*((d['s']/.2)**2+((d['sig0']-m.sig0c)/1.5)**2+d['ts']**2+(d['tr']/.2)**2)
    def wnode(m,d):
        g=m.g; a=np.exp(-.5*((g.S-d['sig0'])/d['ts'])**2)*g.sh; b=np.exp(-.5*((g.R-d['rt0'])/d['tr'])**2)*g.rh; return np.outer(a/a.sum(),b/b.sum()).ravel().astype('f4')
    def chance_tab(m,s,d,W=None):
        g=m.d[s]['g']; 
        if W is None: W=WC[None]; S,r,dv=[g[k][:,None] for k in ('S','rms','dv')]
        else: S,r,dv=g['S'],g['rms'],g['dv']
        if s=='A': return ndtr((1000*S/W)*np.sqrt(W/20)/(r*np.sqrt(dv/10))-d['tA'])
        return ndtr((np.log10(S)-.5*np.log10(W)+1.207+d['dA'])/d['wA'])
    def slow(m,s,d):
        """parts that depend on the turbulence, rise and chance numbers"""
        x=m.d[s]; g=m.g; key=(d['sig0'],d['ts'],d['rt0'],d['tr']); c=m.cK.setdefault(s,{})
        if key not in c:
            if len(c)>1: c.pop(next(iter(c)))
            w=m.wnode(d); o=None
            if x['K'] is not None: o=np.zeros((x['J']*g.M,g.nI),'f4'); KERN.contract(ptr(x['K']),ptr(w),x['J']*g.M,g.N,g.nI,ptr(o)); o=o.reshape(x['J'],g.M,g.nI)
            c[key]=o
        if m.nochance: return c[key],None
        k2=key+tuple(d[n] for n in (('tA',) if s=='A' else ('dA','wA'))); e=m.cS.setdefault(s,{})
        if k2 not in e:
            if len(e)>1: e.pop(next(iter(e)))
            w=m.wnode(d); t=m.chance_tab(s,d).astype('f4'); o=np.zeros((x['J'],g.Ms,g.nIs),'f4'); KERN.selcontract(ptr(x['X']),ptr(w),ptr(t),x['J'],g.Ms,g.N,g.nIs,ptr(o)); e[k2]=o
        return c[key],e[k2]
    def full(m,p):
        d=dict(zip(m.names,p)); d.setdefault('f',1.); d.setdefault('q0',m.q0); return d
    def parts(m,s,d):
        x=m.d[s]; g=m.g; M,Z=m.slow(s,d); mu=x['lv']+d['D']*C10/2; sd=d['s']*C10/2; h=g.lv[1]-g.lv[0]
        pv=np.exp(-.5*((g.lv[None]-mu[:,None])/sd)**2)*h/(sd*2.5066282746)
        pv[:,0]+=ndtr((g.lv[0]-h/2-mu)/sd); pv[:,-1]+=ndtr((mu-g.lv[-1]-h/2)/sd); pv/=pv.sum(1,keepdims=True)
        qi=np.sqrt(g.ci**2*(1-d['q0']**2)+d['q0']**2); ps=qi**d['gg'+s]*g.iflat; ps/=ps.sum()
        e2=d['e'+s]**2; y=1-x['q'][:,None]; nu=1-qi[None]; ri=y/e2*np.exp(-(y-nu)**2/(2*e2))*i0e(y*nu/e2)
        return pv,ps,ri,M,Z
    def like(m,p,each=False):
        d=m.full(p); tot=0; out={}
        for s in m.sm:
            pv,ps,ri,M,Z=m.parts(s,d); w=ps*ri; Q=w.sum(1); g=m.g
            two=np.matmul(M,np.stack([w,np.broadcast_to(g.iflat,w.shape)],2).astype('f4')); tied=(pv*two[:,:,0]).sum(1); ran=(pv*two[:,:,1]).sum(1)
            l=np.log(np.maximum(d['f']*tied+(1-d['f'])*Q*ran,1e-300))
            if Z is not None:
                pi=d['f']*ps+(1-d['f'])*g.iflat; z=((pv@g.Up)*(Z@np.bincount(g.icp,pi).astype('f4'))).sum(1)
                l+=np.log(np.maximum(m.chance_tab(s,d,m.d[s]['g']['W50']),1e-300))-np.log(z); out[s+'Z']=z
            out[s]=l; tot+=l.sum()
        return out if each else tot
    def lnp(m,p):
        q=m.prior(p); return q+m.like(p) if np.isfinite(q) else q
    def start(m,rng):
        d=dict(D=rng.uniform(-.6,.2),s=rng.uniform(.1,.3),f=rng.uniform(.3,.9),sig0=np.clip(rng.normal(m.sig0c,1),5,11.5),rt0=rng.uniform(.2,1.2),ts=rng.uniform(.4,1.5),tr=rng.uniform(.1,.4),q0=rng.uniform(.2,.45),
          ggA=rng.uniform(0,2),ggC=rng.uniform(0,2),eA=rng.uniform(.05,.15),eC=rng.uniform(.05,.15),tA=rng.uniform(4,6.5),dA=rng.uniform(0,.5),wA=rng.uniform(.08,.25)); return np.array([d[n] for n in m.names])

class Chain:
    """adaptive Metropolis; proposals learn in the burn-in only"""
    def __init__(c,m,seed,burn,nfast=4):
        c.m,c.nf,c.pool=m,nfast,None; c.rng=np.random.default_rng(seed); c.p=max((m.start(c.rng) for _ in range(12)),key=m.lnp); c.l=m.lnp(c.p); n=len(c.p); c.F=np.array(m.fast); c.A=np.arange(n); c.sc=[.5,.7]; r=m.hi-m.lo
        C=np.diag((r*.06)**2); c.set(C); H=[]
        for t in range(burn):
            a,f=c.cycle(); g=3/np.sqrt(t+10); c.sc[0]*=np.exp(g*(a-.25)); c.sc[1]*=np.exp(g*(f-.28)); H.append(c.p.copy())
            if t%50==49 and t>=99: c.set(np.cov(np.array(H[len(H)//3:]).T)*.95+np.diag((r*.01)**2))
        c.x=np.zeros((0,n)); c.acc=[]; c.H=np.array(H)
    def set(c,C): c.L=[np.linalg.cholesky(C),np.linalg.cholesky(C[np.ix_(c.F,c.F)])]
    def step(c,b,k):
        q=c.p.copy()
        if c.pool is not None and c.rng.random()<.5:
            i,j=c.rng.integers(len(c.pool),size=2); q[b]+=(1. if c.rng.random()<.1 else 2.38/np.sqrt(2*len(b))*c.rng.uniform(.4,1.))*(c.pool[i]-c.pool[j])[b]+1e-5*c.rng.normal(size=len(b))
        else: q[b]+=c.sc[k]*2.38/np.sqrt(len(b))*(c.L[k]@c.rng.normal(size=len(b)))
        lq=c.m.lnp(q); a=np.exp(min(0.,lq-c.l)) if np.isfinite(lq) else 0.
        if c.rng.random()<a: c.p,c.l=q,lq
        return a
    def cycle(c): return c.step(c.A,0),np.mean([c.step(c.F,1) for _ in range(c.nf)])
    def run(c,n):
        o=np.zeros((n,len(c.p)))
        for i in range(n): c.acc.append(c.cycle()); o[i]=c.p
        c.x=np.concatenate([c.x,o])
def rhat(ch):
    x=np.concatenate([np.array_split(c[:len(c)//2*2],2) for c in ch]); n=x.shape[1]; W=x.var(1,ddof=1).mean(); B=n*x.mean(1).var(ddof=1); return np.sqrt(((n-1)/n*W+B/n)/W)
def ess(ch):
    n=0
    for x in ch:
        y=x-x.mean(); f=np.fft.rfft(y,2*len(y)); a=np.fft.irfft(abs(f)**2)[:len(y)]; a/=a[0]; t=1.
        for k in range(1,len(y)):
            if a[k]<.05: break
            t+=2*a[k]
        n+=len(y)/t
    return n
def fit(m,seed,burn=1500,keep=2500,nchain=2,maxkeep=20000,need=300):
    """chains, made longer until split R-hat of D is below 1.03 and there are `need` independent draws"""
    c=[Chain(m,1000*seed+i,burn) for i in range(nchain)]
    while True:
        for y in c: y.run(keep if len(y.x)==0 else len(y.x)//2)
        ch=[y.x[:,0] for y in c]; R,E=rhat(ch),ess(ch)
        if (R<1.03 and E>need) or len(ch[0])*1.5>maxkeep: break
    x=np.concatenate([y.x for y in c]); q=np.percentile(x[:,0],[2.5,16,50,84,97.5])
    return dict(q=q.tolist(),half=float((q[3]-q[1])/2),rhat=float(R),ess=float(E),keep=len(ch[0]),acc=[np.mean(y.acc,0).round(3).tolist() for y in c],
        pars={n:np.percentile(x[:,i],[16,50,84]).round(4).tolist() for i,n in enumerate(m.names)},ok=bool(R<1.03)),x

def fit_long(m,seed,burn=2500,keep=4000,nchain=4,maxkeep=16000,need=800,rmax=1.015,nfast=12):
    """second sampler for the joint fits: four chains, more cheap steps, and half of all proposals are differences of two
    points of a store pooled from the four burn-ins and fixed before the first kept draw (every tenth at full length, to
    cross between separate regions)"""
    c=[Chain(m,5000*seed+17*i+3,burn,nfast) for i in range(nchain)]
    pool=np.concatenate([y.H[len(y.H)//3:] for y in c])
    for y in c: y.pool=pool
    while True:
        for y in c: y.run(keep if len(y.x)==0 else len(y.x)//2)
        ch=[y.x[:,0] for y in c]; R,E=rhat(ch),ess(ch)
        if (R<rmax and E>need) or len(ch[0])*1.5>maxkeep: break
    x=np.concatenate([y.x for y in c]); q=np.percentile(x[:,0],[2.5,16,50,84,97.5])
    return dict(q=q.tolist(),half=float((q[3]-q[1])/2),rhat=float(R),ess=float(E),keep=len(ch[0]),acc=[np.mean(y.acc,0).round(3).tolist() for y in c],
        chain_q=[np.percentile(z,[2.5,50,97.5]).round(4).tolist() for z in ch],
        pars={n:np.percentile(x[:,i],[16,50,84]).round(4).tolist() for i,n in enumerate(m.names)},ok=bool(R<1.03)),x
