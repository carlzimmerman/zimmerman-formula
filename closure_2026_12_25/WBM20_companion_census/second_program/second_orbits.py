"""WBM20, second program, part 1: orbits of bound pairs under Newton and under the law, seen from a random direction.
Orbit = (a, e): nearest and farthest distance a(1-e), a(1+e) in the given pull; time spent along it from its own radial speed; no closed form is needed.
Speeds are given in units of sqrt(GM/s), s = separation on the sky. Output: k(s), C(s), and unweighted draws (u_t, u_r) by separation and mass.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, time
for q in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ[q]='1'
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
DAT=os.path.normpath(os.path.join(HERE,'..','..','..','_external_data','wbm20','second'))
KAU=1.495978707e14; GMSUN=1.32712440018e20
FOOT={'can':dict(a0=9.36e-11,g=1.1614,yE=1.465),'alt':dict(a0=1.13e-10,g=1.1917,yE=1.151)}
def rM(M,a0): return np.sqrt(GMSUN*M/a0)/KAU           # thousand au
def vcirc(M,s): return np.sqrt(GMSUN*M/(s*KAU))/1e3     # km/s
# separations: bins of 0.1 in log10 s, from 0.25 to 31.6 thousand au
EDG=np.linspace(np.log10(0.25),np.log10(0.25)+2.1,22); SBIN=0.5*(EDG[1:]+EDG[:-1])
MGRID=np.geomspace(0.25,6.0,15)
X0=np.array([1.48,1.83,1.99]); DX=np.array([0.05,0.07,0.15]); AMAX=200.
def ln_count(a,x):                                       # dN/da ~ a^-x, joined at 5 and 15 thousand au
    l=np.log(a); b1,b2=np.log(5.),np.log(15.)
    return -x[0]*np.minimum(l,b1)-x[1]*np.clip(l-b1,0,b2-b1)-x[2]*np.maximum(l-b2,0)
def alpha(a,shape):
    if shape=='main': return np.interp(np.log(a),np.log([0.6,2.5,8.,20.]),[1.502,1.601,1.014,0.836])
    if shape=='published': return np.where(a<3.2,1.29,np.where(a<10,1.31,1.17))
    if shape=='round': return np.zeros_like(a)
    if shape=='long': return np.full_like(a,2.)
EMAX=0.99
def depth(xi,h,yE):                                      # -potential, units GM/rM; xi=r/rM
    t=np.sqrt(yE)*xi; at=np.arctan(t); q=np.sqrt(yE)
    return 1/xi+2*h*q*(np.pi/2-at)+h*h*q*(np.pi/4-at/2+t/(2*(1+t*t)))
def shape_of(a,e,eta,foot,M):
    """r, v_r, v_t in units a and sqrt(GM/a); w = dt/d(eta)"""
    ce=np.cos(eta); r=1-e*ce
    if foot is None:
        lz2=1-e*e; vr2=np.maximum(2/r-1-lz2/r**2,0); vt=np.sqrt(lz2)/r
        return r,np.sqrt(vr2),vt,r
    f=FOOT[foot]; R=rM(M,f['a0']); lam=a/R; h=f['g']-1; P=lambda x: depth(x*lam,h,f['yE'])*lam
    rp,ra=1-e,1+e; pp,pa=P(rp),P(ra)
    lz2=2*(pp-pa)/(1/rp**2-1/ra**2); en=lz2/(2*rp**2)-pp
    vr2=2*(en+P(r))-lz2/r**2; s2=np.sin(eta)
    vr=np.sqrt(np.maximum(vr2,1e-14)); w=e*s2/vr
    return r,vr,np.sqrt(lz2)/r,w
def period_table(foot,M):
    la=np.linspace(np.log(0.05),np.log(AMAX),50); ee=np.concatenate([np.linspace(0.01,0.9,30),np.linspace(0.92,0.99,8)])
    n=400; eta=(np.arange(n)+0.5)/n*np.pi
    A,E,H=np.meshgrid(np.exp(la),ee,eta,indexing='ij'); w=shape_of(A,E,H,foot,M)[3]
    return la,ee,w.mean(2)
def bil(x,y,T,a,b):
    i=np.clip(np.searchsorted(x,a)-1,0,len(x)-2); j=np.clip(np.searchsorted(y,b)-1,0,len(y)-2)
    p=(a-x[i])/(x[i+1]-x[i]); q=(b-y[j])/(y[j+1]-y[j]); p=np.clip(p,0,1); q=np.clip(q,0,1)
    return (1-p)*(1-q)*T[i,j]+p*(1-q)*T[i+1,j]+(1-p)*q*T[i,j+1]+p*q*T[i+1,j+1]
def draw(rng,n,foot,M):
    """n orbits seen once: log-flat in a, flat in e and eta; everything else goes into the weight"""
    a=np.exp(rng.uniform(np.log(0.1),np.log(AMAX),n)); e=rng.uniform(0.01,EMAX,n); eta=rng.uniform(0,np.pi,n)
    r,vr,vt,w=shape_of(a,e,eta,foot,M)
    if foot is not None:
        if (foot,M) not in _T: _T[(foot,M)]=period_table(foot,M)
        w=w/bil(*_T[(foot,M)],np.log(a),e)
    vr=vr*np.where(rng.random(n)<0.5,-1,1)
    mu=rng.uniform(-1,1,n); st=np.sqrt(1-mu*mu); ps=rng.uniform(0,2*np.pi,n)   # angle of r to the line of sight; angle of v_t
    s=r*st; ur=vr*st+vt*mu*np.cos(ps); ut=vt*np.sin(ps)
    q=np.sqrt(s); return a,e,a*s,ut*q,ur*q,w                                  # speeds now in sqrt(GM/s)
_T={}
def weight(a,e,w,x,shape):
    al=alpha(a,shape); return w*np.exp(ln_count(a,x))*a*(1+al)*e**al
def sums(rng,ntot,foot,M,variants,chunk=1000000):
    """second moments by separation bin for several (counts, shape)"""
    out={v:np.zeros((len(SBIN),4)) for v in variants}
    for _ in range(int(ntot//chunk)):
        a,e,s,ut,ur,w=draw(rng,chunk,foot,M); j=np.floor((np.log10(s)-EDG[0])/0.1).astype(int); ok=(j>=0)&(j<len(SBIN)); a,e,ut,ur,w,j=(z[ok] for z in (a,e,ut,ur,w,j))
        for v in variants:
            W=weight(a,e,w,*v[1:]); 
            for c,z in enumerate((W,W*ut**2,W*ur**2,W*W)): out[v][:,c]+=np.bincount(j,z,len(SBIN))
    return out
def library(rng,foot,M,x,shape,nkeep=12000,ntot=3000000,chunk=1000000):
    P=[[] for _ in SBIN]
    for _ in range(int(ntot//chunk)):
        a,e,s,ut,ur,w=draw(rng,chunk,foot,M); W=weight(a,e,w,x,shape)
        j=np.floor((np.log10(s)-EDG[0])/0.1).astype(int); o=np.argsort(j,kind='stable'); ed=np.searchsorted(j[o],np.arange(len(SBIN)+1))
        for b in range(len(SBIN)):
            q=o[ed[b]:ed[b+1]]; P[b].append(np.c_[ut[q],ur[q],W[q]].astype(np.float32))
    L=np.zeros((len(SBIN),nkeep,2),np.float32); neff=[]
    for b in range(len(SBIN)):
        z=np.concatenate(P[b]); c=np.cumsum(z[:,2].astype(float)); neff.append(c[-1]**2/np.sum(z[:,2].astype(float)**2))
        k=np.searchsorted(c,(np.arange(nkeep)+rng.random(nkeep))/nkeep*c[-1]); L[b]=z[np.minimum(k,len(z)-1),:2][rng.permutation(nkeep)]
    return L,np.array(neff)
COUNTS={'main':X0,'steeper':X0+DX,'flatter':X0-DX}
def kc_table(counts,ntot=20e6,seed=1):
    """k and C such that round and long orbits both give a mean of exactly 1 under Newton"""
    rng=np.random.default_rng(seed); x=tuple(COUNTS[counts]); vs=[(sh,x,sh) for sh in ('main','published','round','long')]
    o=sums(rng,ntot,None,1.,vs); T={v[0]:o[v][:,1]/o[v][:,0] for v in vs}; R={v[0]:o[v][:,2]/o[v][:,0] for v in vs}
    k=(T['long']-T['round'])/(R['round']-R['long']); C=T['round']+k*R['round']
    # smooth over separation (cubic in log s)
    k=np.polyval(np.polyfit(SBIN,k,4),SBIN); C=0.5*(T['round']+k*R['round']+T['long']+k*R['long']); C=np.polyval(np.polyfit(SBIN,C,5),SBIN)
    return k,C,{h:(T[h]+k*R[h])/C for h in T}
if __name__=='__main__':
    t0=time.time(); what=sys.argv[1]
    if what=='kc':
        res={}
        for c in COUNTS:
            k,C,m=kc_table(c); res['k_'+c]=k; res['C_'+c]=C
            print('counts',c,'t=%.0fs'%(time.time()-t0)); print(' s   ',' '.join('%6.2f'%z for z in 10**SBIN[::2])); print(' k   ',' '.join('%6.3f'%z for z in k[::2])); print(' C   ',' '.join('%6.3f'%z for z in C[::2]))
            for h in m: print(' mean y, orbits %-9s'%h,' '.join('%6.3f'%z for z in m[h][::2]))
        from math import gamma
        for x in X0:
            q=x+3; I=lambda p: np.sqrt(np.pi)*gamma((p-1)/2)/gamma(p/2)
            print(' one power law x=%.2f: k = x+1 = %.2f, C = %.3f (by hand)'%(x,x+1,I(q)/I(q-1)*(q-1)/q))
        np.savez(os.path.join(DAT,'second_kc.npz'),**res)
    if what=='lib':
        cnt,shape=sys.argv[2],sys.argv[3]; fn=os.path.join(DAT,'second_lib_%s_%s.npz'%(cnt,shape))
        if os.path.exists(fn): print(fn,'there'); sys.exit()
        rng=np.random.default_rng(abs(hash((len(cnt),len(shape),ord(cnt[0]),ord(shape[0]))))%2**31); x=COUNTS[cnt]
        N,ne=library(rng,None,1.,x,shape,nkeep=24000,ntot=5000000); out={'newton':N}; print('newton neff',ne.min().round(),'t=%.0fs'%(time.time()-t0),flush=True)
        for f in FOOT:
            Z=[library(rng,f,M,x,shape,nkeep=12000,ntot=2000000) for M in MGRID]; out[f]=np.array([z[0] for z in Z]); print(f,'neff',min(z[1].min() for z in Z).round(),'t=%.0fs'%(time.time()-t0),flush=True)
        np.savez(fn,**out)
    if what=='newton':                                                   # many more draws for Newton: its mean fixes the zero of the boost
        for v in sys.argv[2:]:
            cnt,shape=v.split('_'); fn=os.path.join(DAT,'second_newton_%s_%s.npy'%(cnt,shape))
            if os.path.exists(fn): continue
            rng=np.random.default_rng([31,len(cnt),ord(cnt[0]),len(shape),ord(shape[0])]); Z=[]; ne=0
            for part in range(5): z,q=library(rng,None,1.,COUNTS[cnt],shape,nkeep=20000,ntot=8000000); Z.append(z); ne+=q.min()
            np.save(fn,np.concatenate(Z,1)); print(cnt,shape,'neff %.0f, t=%.0fs'%(ne,time.time()-t0),flush=True)
