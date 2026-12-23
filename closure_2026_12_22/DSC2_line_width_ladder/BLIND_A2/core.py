import numpy as np, pandas as pd, json
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
G=4.30091e-6 # kpc km2/s2/Msun
KPC=3.0856775814913673e19; A0={'canonical':9.36e-11,'alt':1.13e-10}
def a0u(a): return a*KPC/1e6 # km2/s2/kpc
W=json.load(open('../given/dsc2_width.json')); P0,P1=W['p0'],W['p1']; PC=np.array(W['cov']); L150=np.log10(150.)
DEL=np.round(np.arange(-0.76,0.7601,0.02),2); ES=np.round(np.arange(0.04,0.2001,0.01),2)
EDGES=np.arange(8.5,11.76,0.25)
FC=5.41/6.41
def mad(x,axis=None):
    m=np.median(x,axis=axis,keepdims=True); return 1.4826*np.median(abs(x-m),axis=axis)
def Ez2(z,Om): return Om*(1+z)**3+1-Om

class Simba:
    def __init__(s,krot=None,ap=30.0,nn=25,ssfr=None,mscol='ms',mhcol='mhi',m0=8.8,mid='median',detrend=False):
        d=np.load('simba_cols.npz'); ph=d['ph']; h,Om,z=0.68,0.3,0.19202866820626086
        rhoc=277.54*h*h*Ez2(z,Om); M25=d['h_m2500c'][ph]
        ms=d[mscol]; mh=d[mhcol]
        k=d['central']&(ms>10**m0)&(mh>0)&(M25>0)&(d['dm30']>0)
        if krot: k&=d['krot']>krot
        if ssfr: k&=d['sfr']>10**ssfr*ms
        r25=(3*M25[k]/(4*np.pi*2500*rhoc))**(1/3); m25d=M25[k]*(d['h_hdm']/d['h_htot'])[ph][k]
        s.ld=np.log10(d['dm30'][k]); lr=np.log10(r25/ap)
        with np.errstate(all='ignore'): al=(np.log10(m25d)-s.ld)/lr
        al=np.where(np.isfinite(al),al,1.3); s.al=np.clip(al,0.6,2.2)
        s.ms=np.log10(ms[k]); s.mh=np.log10(mh[k]); s.T=cKDTree(np.c_[s.ms,s.mh]); s.ap=ap; s.nn=nn; s.n=int(k.sum())
        s.mid=np.median if mid=='median' else np.mean
        if detrend: # remove local slope in both masses from each galaxy's dark mass, using its 60 neighbours
            pass
    def idx(s,t,mh):
        q=np.c_[t.ravel(),np.broadcast_to(mh,t.shape).ravel()]
        return s.T.query(q,k=s.nn)[1].reshape(t.shape+(s.nn,)).astype(np.int32)
    def lvd2(s,ix,r,dm=0):
        return np.log10(G)+s.ld[ix]+s.al[ix]*np.log10(r/s.ap)-np.log10(r)+dm
    def med(s,ix,r,dm=0): return s.mid(s.lvd2(ix,r[:,None,None],dm),axis=-1)

class UM:
    def __init__(s,ssfr=-11.,win=0.03,smcol=2,nmax=1500,shift=0.0,mid='median'):
        rng=np.random.default_rng(5)
        a=np.load('um_cols.npy').astype(float); h,Om,z=0.678,0.307,0.1865
        sm=a[:,smcol]; k=(a[:,3]/a[:,2]>10**ssfr)&(sm>0)
        M=a[k,0]/h; v=a[k,1]; ls=np.log10(sm[k])+shift; o=np.argsort(ls); s.ls=ls[o]; M=M[o]; v=v[o]; s.n=int(k.sum())
        E2=Ez2(z,Om); x=Om*(1+z)**3/E2-1; Dc=18*np.pi**2+82*x-39*x*x; rhoc=277.54*h*h*E2
        s.R=(3*M/(4*np.pi*Dc*rhoc))**(1/3); vv2=G*M/s.R
        cg=np.logspace(np.log10(2.163),2.3,2000); mc=np.log(1+cg)-cg/(1+cg); rat=0.21621*cg/mc
        s.c=np.interp(v*v/vv2,rat,cg); s.M=M; s.lowc=float((v*v/vv2<rat[0]).mean())
        s.mid=np.median if mid=='median' else np.mean
        s.tg=np.round(np.arange(7.4,13.2,0.02),2); s.sets=[]
        for t in s.tg:
            w=win
            while True:
                i0,i1=np.searchsorted(s.ls,[t-w,t+w])
                if i1-i0>=50 or w>1.2: break
                w*=1.3
            if i1-i0<50: i0,i1=(max(0,len(s.ls)-50),len(s.ls)) if t>11 else (0,50)
            q=np.arange(i0,i1)
            if len(q)>nmax: q=rng.choice(q,nmax,replace=False)
            s.sets.append(q)
        s.cnt=np.array([len(q) for q in s.sets]); s.cache={}
        s.rg=np.linspace(np.log10(3),np.log10(130),45)
    def vd2(s,q,r,dm=0,dc=0):
        M=s.M[q]*10**dm; R=s.R[q]*10**(dm/3); c=s.c[q]*10**dc; x=r*c/R
        return np.log10(FC*G*M/r*(np.log1p(x)-x/(1+x))/(np.log1p(c)-c/(1+c)))
    def table(s,dm,dc):
        if (dm,dc) not in s.cache:
            s.cache[(dm,dc)]=np.array([s.mid(s.vd2(q[:,None],10**s.rg[None,:],dm,dc),axis=0) for q in s.sets])
        return s.cache[(dm,dc)]
    def med(s,t,r,dm=0,dc=0):
        T=s.table(dm,dc); a=(t-s.tg[0])/0.02; b=(np.log10(r)-s.rg[0])/(s.rg[1]-s.rg[0])
        return map_coordinates(T,[a.ravel(),np.broadcast_to(b[:,None],t.shape).ravel()],order=1,mode='nearest').reshape(t.shape)
    def draw(s,t,r,rng):
        j=np.clip(np.rint((t-s.tg[0])/0.02).astype(int),0,len(s.tg)-1); u=rng.random(t.shape)
        o=np.argsort(j,axis=None,kind='stable'); jf=j.ravel()[o]; uf=u.ravel()[o]; qf=np.empty(jf.size,int)
        ed=np.searchsorted(jf,np.arange(len(s.tg)+1))
        for jj in range(len(s.tg)):
            if ed[jj+1]>ed[jj]:
                S=s.sets[jj]; qf[ed[jj]:ed[jj+1]]=S[(uf[ed[jj]:ed[jj+1]]*len(S)).astype(int)]
        q=np.empty(jf.size,int); q[o]=qf
        return s.vd2(q.reshape(t.shape),r)

class Discs:
    def __init__(s,ring=1.0,sm='lms',bmin=9.5,tilt=2.0,zcorr=False,prior='hist',bmax=11.75,sel=None,sf=(1.12,1.28)):
        c=pd.read_pickle('sample.pkl')
        c=c[np.isfinite(c[sm])].copy(); c['m']=c[sm]; c['lb']=np.log10(10**c.m+10**c.lgas)
        if sel is not None: c=c[sel(c)]
        full=c.m.values.copy()
        c=c[(c.lb>=bmin)&(c.lb<bmax)].reset_index(drop=True)
        s.c=c; s.m=c.m.values; s.lg=c.lgas.values; s.mh=c.logMHI.values; s.n=len(c); s.sf=sf
        s.r=1.10*ring*0.5*10**(0.506*s.mh-3.293)
        x=np.log10(c.W50.values/(2*np.sin(np.radians(c.i_sdss.values))))
        if zcorr: x=x-np.log10(1+c.Vhel.values/299792.458)
        s.x=x-L150; s.lv=L150+P0+P1*s.x
        s.sw=P1*c.e_W50.values/c.W50.values/np.log(10); s.sd=np.log10(1+c.e_Dist.values/c.Dist.values); s.inc=c.i_sdss.values; s.tilt=tilt
        b=np.digitize(c.lb.values,EDGES)-1; cnt=np.bincount(b,minlength=len(EDGES)-1); s.bins=[k for k in range(len(EDGES)-1) if cnt[k]>=20]; s.ib=[np.where(b==k)[0] for k in s.bins]
        s.nb=np.array([len(i) for i in s.ib]); s.bc=np.array([EDGES[k] for k in s.bins])
        s.T=s.m[:,None]+DEL[None,:]
        be=np.arange(6.05,13,0.1); h=np.histogram(full,be)[0].astype(float); bc=0.5*(be[1:]+be[:-1]); s.pw={}
        for e in ES:
            n=h.copy()
            if prior=='deconv':
                K=np.exp(-0.5*((bc[:,None]-bc[None,:])/e)**2); K/=K.sum(0); n=np.convolve(h,[.25,.5,.25],'same'); d0=n.copy()
                for it in range(15): n=n*(K.T@(d0/np.maximum(K@n,1e-9)))
            if prior=='flat': n=np.ones_like(h)
            p=np.interp(s.T,bc,n)+1e-4
            w=np.exp(-0.5*(DEL/e)**2)[None,:]*p; s.pw[e]=w/w.sum(1,keepdims=True)

class Model:
    def __init__(s,D,kind,a0=None,sky=None,free=1.0):
        s.D=D; s.kind=kind; s.a0=a0u(a0) if a0 else None; s.sky=sky; s.free=free
        if kind=='simba': s.ix=sky.idx(D.T,D.mh[:,None])
        base=s.lvn(); s.base=base; h=0.10; T={}
        T['star']=(s.lvn(ds=h)-s.lvn(ds=-h))/2
        T['drift']=T['star']*0.3*(D.T-10)
        T['gas']=s.lvn(dg=.04)-base
        T['dist']=s.lvn(dD=.02)-base
        if kind in('simba','um') and free>0:
            T['mass']=(s.lvn(dm=.1*free)-s.lvn(dm=-.1*free))/2
            if kind=='um': T['conc']=(s.lvn(dc=.05*free)-s.lvn(dc=-.05*free))/2
        s.F={e:(D.pw[e]*base).sum(1) for e in ES}
        s.dF={e:{k:(D.pw[e]*v).sum(1) for k,v in T.items()} for e in ES}
        s.names=list(T)
    def total(s,b,r,ld2=None):
        if s.kind=='law': return 0.5*np.log10(0.5*(b+np.sqrt(b*b+4*s.a0*r*b)))
        if s.kind=='newton': return 0.5*np.log10(b)
        return 0.5*np.log10(b+10**ld2)
    def lvn(s,ds=0,dg=0,dD=0,dm=0,dc=0):
        D=s.D; r=D.r[:,None]*10**(1.012*dD); b=G*(D.sf[0]*10**(D.T+ds+2*dD)+D.sf[1]*10**(D.lg[:,None]+dg+2*dD))/r
        if s.kind in('law','newton'): return s.total(b,r)
        if s.kind=='simba':
            ix=s.sky.idx(D.T+ds+2*dD,(D.mh+2*dD)[:,None]) if (np.any(ds) or dD) else s.ix
            return s.total(b,r,s.sky.med(ix,r[:,0],dm))
        return s.total(b,r,s.sky.med(D.T+ds+2*dD,r[:,0],dm,dc))
    def draws(s,e,K,rng,noise=True):
        D=s.D; cw=np.cumsum(D.pw[e],1); u=rng.random((D.n,K))*cw[:,-1:]
        off=np.arange(D.n)[:,None]*2.0
        j=np.searchsorted((cw+off).ravel(),(u+off).ravel()).reshape(D.n,K)-np.arange(D.n)[:,None]*len(DEL)
        j=np.clip(j,0,len(DEL)-1); I=np.arange(D.n)[:,None]
        t=D.T[I,j]+(rng.random(j.shape)-0.5)*0.02
        r=D.r[:,None]; b=G*(D.sf[0]*10**t+D.sf[1]*10**D.lg[:,None])/r; ld2=None
        if s.kind=='simba': ld2=s.sky.lvd2(s.ix[I,j,rng.integers(0,s.sky.nn,j.shape)],r)
        elif s.kind=='um': ld2=s.sky.draw(t,np.broadcast_to(r,t.shape),rng)
        y=s.total(b,r,ld2)
        if not noise: return y
        y=y+s.dF[e]['dist'][:,None]/0.02*D.sd[:,None]*rng.standard_normal(j.shape)
        i2=D.inc[:,None]+D.tilt*rng.standard_normal(j.shape)
        return y+D.sw[:,None]*rng.standard_normal(j.shape)+P1*(np.log10(abs(np.sin(np.radians(i2))))-np.log10(np.sin(np.radians(D.inc)))[:,None])
    def smin(s,K,rng):
        s.sm={}; s.bias={}
        for e in ES:
            y=s.draws(e,K,rng)-s.F[e][:,None]
            s.sm[e]=np.array([mad(y[i].ravel()) for i in s.D.ib]); s.bias[e]=np.array([np.median(y[i]) for i in s.D.ib])
        return s

def evalC(D,M,lv,sperr=1.0,full=False,floor=0.008,nospread=False):
    lv=lv.reshape(D.n,-1); out=[]; det=[]
    for e in ES:
        y=lv-M.F[e][:,None]
        med=np.array([np.median(y[i],axis=0) for i in D.ib]); sp=np.array([mad(y[i],axis=0) for i in D.ib])
        n=D.nb[:,None]; se2=(1.2533*sp)**2/n+floor**2
        Tm=np.array([[np.median(M.dF[e][k][i]) for i in D.ib] for k in M.names])
        wx=np.array([[1.0]*len(D.ib),[np.median(D.x[i]) for i in D.ib]]); Lc=np.linalg.cholesky(PC); Tw=Lc.T@wx
        T=np.vstack([Tm,Tw]); S=T.T@T
        l=np.array([med[:,k]@np.linalg.solve(np.diag(se2[:,k])+S,med[:,k]) for k in range(lv.shape[1])])
        er2=((1.17*sp)**2/n+0.003**2)*sperr**2; ex=np.maximum(M.sm[e][:,None]-sp,0); pen=ex**2/er2
        out.append(l+(0 if nospread else pen.sum(0))); det.append((l,pen,med,sp,se2,T))
    out=np.array(out); b=out.argmin(0)
    if not full: return out.min(0),b
    i=b[0]; l,pen,med,sp,se2,T=det[i]
    A=np.diag(se2[:,0])+T.T@T; z=T@np.linalg.solve(A,med[:,0])
    return dict(C=float(out[i,0]),e=float(ES[i]),line=float(l[0]),pen=pen[:,0],med=med[:,0],s=sp[:,0],smin=M.sm[ES[i]],shifts=dict(zip(M.names+['w0','w1'],[float(q) for q in z])),left=med[:,0]-T.T@z,Ce=out[:,0],linee=np.array([d[0][0] for d in det]),pene=np.array([d[1][:,0].sum() for d in det]),bias=M.bias[ES[i]],se=np.sqrt(se2[:,0]),cost=float((z**2).sum()))

def mocks(D,M,res,K,rng,floor=0.008):
    e=res['e']; y=M.draws(e,K,rng); ext=np.sqrt(np.maximum(res['s']**2-res['smin']**2,0)); off=rng.standard_normal((len(D.ib),K))*floor
    for q,i in enumerate(D.ib): y[i]+=ext[q]*rng.standard_normal((len(i),K))+off[q]
    for k in M.names: y+=M.dF[e][k][:,None]*rng.standard_normal(K)[None,:]
    zw=np.linalg.cholesky(PC)@rng.standard_normal((2,K)); y+=zw[0][None,:]+D.x[:,None]*zw[1][None,:]
    return y
