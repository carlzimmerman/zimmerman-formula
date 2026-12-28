"""WBM33, second program: likelihood without bins for the widest pairs (speed and direction together), made-up skies, a sum as a check.
Base: WBM20's second program (companions; law of the pull), WBM21's second program (odds of a hidden star). The real motions are not used here.
Commands: nodes | orbits | cache | skies FOOT TRUTH first last | (reading: second33_read.py).
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, time
for q in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ[q]='1'
import numpy as np
np.seterr(all='ignore')
from scipy.special import expit, i0e, ndtr
from scipy.interpolate import PchipInterpolator, CubicSpline
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.normpath(os.path.join(HERE,'..','..','..'))
sys.path.insert(0,os.path.join(ROOT,'closure_2026_12_25','WBM20_companion_census','second_program'))
import second_orbits as O, second_hidden as H
TAB=os.path.join(ROOT,'_external_data','wbm33'); MY=os.path.join(ROOT,'_external_data','wbm33_second'); A1=os.path.join(ROOT,'_external_data','wbm32_second','a1.npz')
FT=('can','alt'); NAME={'can':'canonical','alt':'alt'}; LINE=__doc__.strip().split('\n')[-1]
LAW=dict(can=dict(a0=9.3603e-11,h=.1614,yE=1.465),alt=dict(a0=1.1303e-10,h=.1917,yE=1.151))      # the base's form of the law: 1.349 and 1.420 times Newton's pull at the weakest
# ---- pairs
def pairs():
    z=np.load(os.path.join(TAB,'table.npz')); P={k:z[k].astype(float) for k in ('s','d','th','u','ca','cd','cx','eps','pers','MG','G','ru')}; m=H.m_of(P['MG']); P['M1'],P['M2']=m[:,0],m[:,1]; P['M']=m.sum(1); P['Mtab']=z['M'].astype(float)
    P['vc']=O.vcirc(P['M'],P['s']); km=H.KM*1e-3*P['d']; f=(km/P['vc'])**2; u=P['u']; t=np.c_[-u[:,1],u[:,0]]; C=np.empty((len(u),2,2)); C[:,0,0]=P['ca']; C[:,1,1]=P['cd']; C[:,0,1]=C[:,1,0]=P['cx']; q=lambda a,b: np.einsum('ni,nij,nj->n',a,C,b)*f
    P['ctt'],P['crr'],P['ctr'],P['tv']=q(t,t),q(u,u),q(t,u),t; P['sig']=np.sqrt((P['ctt']+P['crr'])/2)
    P['R']=.44428*z['p1']**1.5*P['th']**-.5*km/P['vc']; P['p']=np.c_[np.sum(P['pers']*t,1),np.sum(P['pers']*u,1)]/P['vc'][:,None]                   # limit of the finder and the perspective, over the circular speed
    P['ruwe']=P['ru'].max(1); P['sign']=np.searchsorted([1.02,1.05],P['ruwe'],side='right'); P['ld']=np.log(P['d']/250); P['br']=P['G'].max(1)/2-7.5; return P
def sub(P,k): return {q:v[k] for q,v in P.items()}
def R0(M,f): return np.sqrt(O.GMSUN*M/LAW[f]['a0'])/O.KAU
def boost(s,M,f): h,y=LAW[f]['h'],LAW[f]['yE']*(s/R0(M,f))**2; return (1+h*y/(1+y))**2          # pull over Newton's at the separation seen
# ---- orbits: nearest and farthest a(1-e), a(1+e); eta as in the base; lam = a / (radius where the pull is a0); be = share of the boost
def extra(x,f): h,q=LAW[f]['h'],np.sqrt(LAW[f]['yE']); t=q*x; at=np.arctan(t); return 2*h*q*(np.pi/2-at)+h*h*q*(np.pi/4-at/2+t/(2*(1+t*t)))
def shape(e,eta,lam,f,be):
    r=1-e*np.cos(eta)
    if be==0: l2=1-e*e; return r,np.sqrt(np.maximum(2/r-1-l2/r**2,0)),np.sqrt(l2)/r,r
    g=lambda x: 1/x+be*lam*extra(x*lam,f); rp,ra=1-e,1+e; pp,pa=g(rp),g(ra); l2=2*(pp-pa)/(1/rp**2-1/ra**2); en=l2/(2*rp**2)-pp
    vr=np.sqrt(np.maximum(2*(en+g(r))-l2/r**2,1e-14)); return r,vr,np.sqrt(l2)/r,e*np.sin(eta)/vr
_PT={}
def period(f,be):
    if (f,be) not in _PT:
        ll=np.linspace(np.log(.7),np.log(260),44); ee=np.r_[np.linspace(.005,.9,28),np.linspace(.92,.995,8)]; n=400; eta=(np.arange(n)+.5)/n*np.pi; L,E,T=np.meshgrid(np.exp(ll),ee,eta,indexing='ij'); _PT[f,be]=(ll,ee,shape(E,T,L,f,be)[3].mean(2))
    return _PT[f,be]
def orbits(rng,s,M,f,be,shp):
    """orbits seen now at separation s (array of any shape): speeds across and along the line, in circular Newton speeds; a; e; time weight"""
    e=rng.uniform(.002,.99,shp); eta=rng.uniform(0,np.pi,shp); mu=rng.uniform(-1,1,shp); ps=rng.uniform(0,2*np.pi,shp); st=np.sqrt(1-mu*mu); a=s/((1-e*np.cos(eta))*st)
    lam=np.clip(a/R0(M,f),.7,260) if be else None; r,vr,vt,w=shape(e,eta,lam,f,be); w=w/(O.bil(*period(f,be),np.log(lam),e) if be else 1.); q=np.sqrt(s/a)
    return vt*np.sin(ps)*q,(np.where(rng.random(shp)<.5,-1,1)*vr*st+vt*mu*np.cos(ps))*q,a,e,w
SZ=dict(main=(1.99,350.),steep=(2.29,350.),flat=(1.69,350.),short=(1.99,120.),far=(1.99,1000.))    # orbit sizes a^-x up to an end [thousand au]
AL=np.array([-.4,0,.5,1,1.5,2,3]); SK=np.array([29.9,36,44,52,60.1]); MK=np.array([.55,1.,1.6,2.8]); DU,NU=.024,61; UC=(np.arange(NU)+.5)*DU
def sizew(a,sz): x,top=SZ[sz]; return a**(1-x)*(a<top)                                            # orbits counted by size, seen at a given separation
def orbit_tables(n=5000000,chunk=1000000):
    out={}
    for f,be in ((None,0),('can',1),('alt',1)):
        T={z:np.zeros((len(SK),len(MK) if f else 1,len(AL),NU*NU)) for z in SZ}; mom=np.zeros((len(SK),len(MK) if f else 1,len(AL),3))
        for i,s in enumerate(SK):
            for j,M in enumerate(MK if f else [1.]):
                rng=np.random.default_rng([33,i,j,len(f or ''),ord((f or 'n')[0])]); k=np.sqrt(boost(s,M,f)) if f else 1.
                for _ in range(n//chunk):
                    ut,ur,a,e,w=orbits(rng,s,M,f,be,chunk); c=np.minimum((np.abs(ut)/k/DU).astype(int),NU-1)*NU+np.minimum((np.abs(ur)/k/DU).astype(int),NU-1)
                    for z in SZ:
                        wz=w*sizew(a,z)
                        for l,al in enumerate(AL):
                            W=wz*e**al; T[z][i,j,l]+=np.bincount(c,W,NU*NU)
                            if z=='main': mom[i,j,l]+=W.sum(),(W*ut*ut).sum(),(W*ur*ur).sum()
        for z in SZ: out['%s_%s'%(f or 'new',z)]=(T[z]/T[z].sum(-1,keepdims=True)).astype(np.float32)
        out['mom_%s'%(f or 'new')]=mom[...,1:]/mom[...,:1]; print(f,'done',flush=True)
    np.savez(os.path.join(MY,'orbits.npz'),**out)
# ---- companions
MN=np.geomspace(.2,1.45,8); DN=np.array([55.,90.,130.,180.,240.,310.,390.,470.,550.])
ROWS=dict(main={},keep10=dict(keep=.10),keep40=dict(keep=.40),shorter=dict(lp=-.5),longer=dict(lp=.5),heavy=dict(qlo=.3),light=dict(qhi=.4),stab35=dict(stab=.35),stab10=dict(stab=.10),err100=dict(ferr=1.),err134=dict(ferr=1.34))
def row(n): r=dict(keep=.25,lp=0.,qlo=0.,qhi=1.01,stab=.2,ferr=1.17); r.update(ROWS[n]); return r
def lin(g,x): i=np.clip(np.searchsorted(g,x)-1,0,len(g)-2); return i,np.clip((x-g[i])/(g[i+1]-g[i]),0,1)
class Hidden:
    """share as the base counts it (RUWE under 1.4: the unit of A1's odds); kicks from companions with RUWE under 1.10, as these pairs are cut"""
    def __init__(s,r):
        z=np.load(os.path.join(MY,'nodes.npz')); s.n=int(z['n']); s.r=r; s.D={}
        for i in range(len(MN)):
            for j in range(len(DN)):
                a=z['%d_%d'%(i,j)]; w=a[:,6].astype(float).copy(); w[(a[:,0]>3)&(a[:,0]<100)]*=r['keep']; w[(a[:,1]<r['qlo'])|(a[:,1]>r['qhi'])]=0
                if r['lp']: w*=np.exp(-.5*((a[:,2]-H.LOGP0-r['lp'])/H.SIGP)**2+.5*((a[:,2]-H.LOGP0)/H.SIGP)**2)
                s.D[i,j]=(a,np.r_[0,np.cumsum(w)],np.r_[0,np.cumsum(w*(a[:,7]<1.10))])
    def share(s,m,d,sep):
        i,p=lin(np.log(MN),np.log(m)); j,q=lin(np.log(DN),np.log(d)); out=np.zeros(len(m)); top=s.r['stab']*sep*1e3
        for a in (0,1):
            for b in (0,1):
                w=(p if a else 1-p)*(q if b else 1-q); out+=w*np.array([s.D[x+a,y+b][1][np.searchsorted(s.D[x+a,y+b][0][:,0],t)] for x,y,t in zip(i,j,top)])/s.n
        return H.rate(m)*(sep/H.SREF)**.05*out
    def draw(s,rng,m,d,sep,n):
        """n companions of one star: kick [km/s], turned at random, and added mass"""
        i,p=lin(np.log(MN),np.log([m])); j,q=lin(np.log(DN),np.log([d])); out=np.zeros((n,3)); code=2*(rng.random(n)<p[0])+(rng.random(n)<q[0])
        for c in range(4):
            k=np.where(code==c)[0]
            if len(k):
                A,_,cw=s.D[i[0]+c//2,j[0]+c%2]; top=cw[np.searchsorted(A[:,0],s.r['stab']*sep*1e3)]; h=np.clip(np.searchsorted(cw,(rng.permutation(len(k))+rng.random(len(k)))/len(k)*top,side='right')-1,0,len(A)-1); out[k]=A[h][:,[4,5,3]]
        ph=rng.uniform(0,2*np.pi,n); c_,s_=np.cos(ph),np.sin(ph); return np.c_[out[:,0]*c_-out[:,1]*s_,out[:,0]*s_+out[:,1]*c_,out[:,2]*m]
    def kick(s,rng,P,i,p1,p2,n):
        """kick over the circular speed and mass factor for n made-up cases of pair i with a hidden star on one star or on both"""
        a,b,c=p1[i]*(1-p2[i]),p2[i]*(1-p1[i]),p1[i]*p2[i]; u=rng.random(n)*(a+b+c); K=np.zeros((n,3))
        for h,m in (((u<a)|(u>=a+b),P['M1'][i]),(u>=a,P['M2'][i])): K[h]+=s.draw(rng,m,P['d'][i],P['s'][i],h.sum())
        return K[:,:2]/P['vc'][i],1+K[:,2]/P['M'][i]
# ---- tables that do not know the motions
NC,GK=3,NU//3+1; DR=.03; RG=np.arange(0,6.3,DR); KB=.04; NKB=160; MF=(1.1,1.25); LK=np.linspace(np.log(.5),np.log(2.45),28); LH=np.linspace(LK[0],LK[-1],9); DG=np.linspace(0,5.5,70); CC=(np.arange(GK)+.5)*DU*NC
def coarse(T): q=T.reshape(T.shape[:-1]+(NU,NU)); pad=NC*GK-NU; q=np.pad(q,[(0,0)]*(q.ndim-2)+[(0,pad),(0,pad)]); return q.reshape(q.shape[:-2]+(GK,NC,GK,NC)).sum((-3,-1)).reshape(T.shape[:-1]+(GK*GK,))
def orb(f,sz):
    z=np.load(os.path.join(MY,'orbits.npz')); return z['new_'+sz].astype(float),z['%s_%s'%(f,sz)].astype(float)
def mixw(P):
    i,p=lin(np.log(SK),np.log(P['s'])); j,q=lin(np.log(MK),np.log(P['M'])); n=len(p); a=np.zeros((n,len(SK))); b=np.zeros((n,len(MK))); r=np.arange(n); a[r,i]=1-p; a[r,i+1]=p; b[r,j]=1-q; b[r,j+1]=q; return a,b
def project(W,T,w):
    """sum over the cells of the orbit table for every pair: W pairs x cells; returns pairs x (Newton, law) x alpha"""
    a,b=w; out=[]
    for t,bb in ((T[0],np.ones((len(a),1))),(T[1],b)): S=t.shape; D=(W@t.reshape(-1,S[-1]).T).reshape((len(W),)+S[:3]); out.append(np.einsum('nsma,ns,nm->na',D,a,bb))
    return np.stack(out,1)
SG=((1,1),(1,-1),(-1,1),(-1,-1))
def fixed(P,name,seed=1,nd=16000):
    """hidden stars (share; kicks as radial tables with the errors folded in) and the finder's limit, for one row"""
    r=row(name); hid=Hidden(r); n=len(P['s']); p1,p2=hid.share(P['M1'],P['d'],P['s']),hid.share(P['M2'],P['d'],P['s']); rng=np.random.default_rng([seed,33]); kb=(np.arange(NKB)+.5)*KB; KR=np.zeros((n,3,len(RG)),np.float32); pg=np.zeros((n,3)); cg=np.ones((n,3)); AH=np.zeros((n,3,len(DG)),np.float32); lim=P['R']+2*P['sig']
    for i in range(n):
        K,mf=hid.kick(rng,P,i,p1,p2,nd); K=np.hypot(K[:,0],K[:,1]); g=np.searchsorted(MF,mf); s2=max(r['ferr']*P['sig'][i]**2+KB**2/12+(1.5*P['eps'][i])**2*.5,.04**2); x=RG[:,None]*kb[None]/s2; ker=np.exp(-(RG[:,None]-kb[None])**2/2/s2)*i0e(x)/(2*np.pi*s2)
        for q in range(3):
            k=g==q
            if k.any(): pg[i,q]=k.mean(); cg[i,q]=np.sqrt(mf[k].mean()); KR[i,q]=ker@(np.bincount(np.minimum((K[k]/KB).astype(int),NKB),minlength=NKB+1)[:NKB]/k.sum())
        ring=KR[i]*2*np.pi*RG*DR; co=(DG[:,None]**2+RG[None]**2-lim[i]**2)/np.maximum(2*DG[:,None]*RG[None],1e-9); AH[i]=ring@(np.arccos(np.clip(co,-1,1))/np.pi).T
    return dict(h=1-(1-p1)*(1-p2),p1=p1,p2=p2,KR=KR,pg=pg,cg=cg,AH=AH,row=r,hid=hid,lim=lim)
def lookup(T,x,step):
    """T pairs x grid, x pairs x cells, linear"""
    y=x/step; i=np.minimum(y.astype(np.int32),T.shape[1]-2); p=np.minimum(y-i,1.); r=np.arange(len(T))[:,None]; return T[r,i]*(1-p)+T[r,i+1]*p
def cells(c): return np.repeat(c,len(c)),np.tile(c,len(c))
def accept(P,X,T,w):
    """share of bound pairs, and of pairs with a hidden star, inside the finder's limit: pairs x knots x (Newton, law) x alpha"""
    r=X['row']; tx,ty=cells(UC); cx,cy=cells(CC); sn=np.sqrt(r['ferr'])*P['sig'][:,None]; B=[];Hh=[]; Tc=[coarse(t) for t in T]
    for l in LK:
        k=np.exp(l/2); W=0
        for a,b in SG: D=np.hypot(k*a*tx[None]+P['p'][:,:1],k*b*ty[None]+P['p'][:,1:]); W=W+ndtr((X['lim'][:,None]-D-sn**2/2/np.maximum(D,.3))/sn)/4
        B.append(project(W,T,w))
    for l in LH:
        k=np.exp(l/2); W=0
        for a,b in SG:
            for q in range(3): D=np.hypot(k*X['cg'][:,q:q+1]*a*cx[None]+P['p'][:,:1],k*X['cg'][:,q:q+1]*b*cy[None]+P['p'][:,1:]); W=W+X['pg'][:,q:q+1]*lookup(X['AH'][:,q],np.minimum(D,5.49),DG[1])/4
        Hh.append(project(W,Tc,w))
    return np.stack(B,1),np.stack(Hh,1)
def dens(P,X,Ts,w,U):
    """density of the motion seen, bound and hidden, for several tables of orbits at once"""
    r=X['row']; tx,ty=cells(UC); cx,cy=cells(CC); B=[[] for _ in Ts]; Hh=[[] for _ in Ts]; Tc=[[coarse(t) for t in T] for T in Ts]; e2=(1.5*P['eps'])**2*(U**2).sum(1)/2
    for l in LK:
        k=np.exp(l/2); ad=(k*DU)**2/12+e2; a=r['ferr']*P['ctt']+ad; b=r['ferr']*P['crr']+ad; c=r['ferr']*P['ctr']; de=a*b-c*c; W=0
        for sa,sb in SG: x=(U[:,:1]-sa*k*tx[None]).astype(np.float32); y=(U[:,1:]-sb*k*ty[None]).astype(np.float32); W=W+np.exp(-.5*((b/de)[:,None].astype(np.float32)*x*x+(a/de)[:,None].astype(np.float32)*y*y-(2*c/de)[:,None].astype(np.float32)*x*y))
        W=W.astype(float)/(8*np.pi*np.sqrt(de))[:,None]
        for q,T in enumerate(Ts): B[q].append(project(W,T,w))
    for l in LH:
        k=np.exp(l/2); W=0
        for a,b in SG:
            for q in range(3): c=k*X['cg'][:,q:q+1]; W=W+X['pg'][:,q:q+1]*lookup(X['KR'][:,q],np.minimum(np.hypot(U[:,:1]-c*a*cx[None],U[:,1:]-c*b*cy[None]),6.2),DR)/4
        for q in range(len(Ts)): Hh[q].append(project(W,Tc[q],w))
    return [(np.stack(b,1),np.stack(h,1)) for b,h in zip(B,Hh)]
# ---- likelihood and fit
PN=['beta','alpha','a','r_1.02-1.05','r_1.05-1.10','d1','d2_1','d2_2','d3','strangers']; NP=len(PN); LO=np.array([-1.2,-.4,-6,-3,-3,-3,-3,-3,-3,0]); HI=np.array([2.6,3,4,4,4,4,3,3,3,60.]); _AW=CubicSpline(AL,np.eye(len(AL)))
def prior(f,signs='told',a=None,alpha=(1.,.35),strangers=(1.,2.)):
    z=np.load(A1); nm='one' if signs=='dropped' else 'full'; t,e=z['t_%s_%s'%(f,nm)],z['e_%s_%s'%(f,nm)]; mu=np.zeros(NP); sd=np.zeros(NP); sd[0]=np.inf; mu[1],sd[1]=alpha; mu[2]=t[6:10].mean(); sd[2]=.6; mu[9],sd[9]=strangers
    if signs!='dropped': ix=[10,11,13,14,15,17]; mu[3:9]=t[ix]; sd[3:9]=e[ix]*(3 if signs=='loose' else 1)
    if a=='free': sd[2]=np.inf
    return mu,sd
def share(h,P,t): h=np.clip(h,1e-6,.99); s=P['sign']; return expit(np.log(h/(1-h))+t[2]+np.r_[0,t[3:5]][s]+(t[5]+np.r_[0,t[6:8]][s])*P['ld']+t[8]*P['br'])
class Like:
    def __init__(s,P,X,dn,ac,B,mass=1.):
        s.P,s.h,s.B,s.lm=P,X['h'],B,np.log(mass); s.T=[]
        for v,g in ((dn[0],LK),(ac[0],LK),(dn[1],LH),(ac[1],LH)): s.T.append((v,PchipInterpolator(g,v,axis=1).derivative()(g).reshape(v.shape),g))
        s.area=np.pi*X['lim']**2; s.n=len(s.h); s.r=np.arange(s.n)
    def at(s,q,lk,be,aw):
        v,d,g=s.T[q]; h=g[1]-g[0]; y=np.clip((lk-g[0])/h,0,len(g)-1.0001); i=y.astype(int); u=y-i; sh=np.array([1-be,be])
        f=lambda z,j: (z[s.r,j]@aw)@sh
        return np.maximum((1+2*u)*(1-u)**2*f(v,i)+u*(1-u)**2*h*f(d,i)+u*u*(3-2*u)*f(v,i+1)+u*u*(u-1)*h*f(d,i+1),1e-12)
    def parts(s,t):
        lk=np.log(np.maximum(1+t[0]*(s.B-1),.3))+s.lm; aw=_AW(t[1]); return [s.at(q,lk,t[0],aw) for q in range(4)]
    def lnl(s,t):
        b,ab,h,ah=s.parts(t); F=share(s.h,s.P,t); q=np.clip(t[9]/s.N,0,.9); return np.sum(np.log((1-q)*((1-F)*b+F*h)/((1-F)*ab+F*ah)+q/s.area))
    N=772
def fit(L,pri,start=(.5,)):
    mu,sd=pri; fr=np.where(sd>0)[0]; pf=np.array([p for p in fr if np.isfinite(sd[p])]); sc=np.where(np.isfinite(sd),sd,.5)
    def full(x): t=mu.copy(); t[fr]=mu[fr]+x*sc[fr]; return t
    def cost(x): t=full(x); return -L.lnl(t)+.5*np.sum(((t[pf]-mu[pf])/sd[pf])**2)
    best=None; bd=[((LO[p]-mu[p])/sc[p],(HI[p]-mu[p])/sc[p]) for p in fr]
    for b0 in start:
        x=np.zeros(len(fr)); x[0]=b0/sc[0]; m=minimize(cost,x,method='L-BFGS-B',bounds=bd,options=dict(maxiter=200,ftol=1e-10,gtol=1e-4))
        if best is None or m.fun<best.fun: best=m
    x=best.x; n=len(fr); hs=.12; Hm=np.zeros((n,n)); ok=np.ones(n,bool); k=[i for i,p in enumerate(fr) if x[i]-bd[i][0]>1.5*hs and bd[i][1]-x[i]>1.5*hs]; I=np.eye(n)*hs; c0=cost(x)
    cp=[cost(x+I[i]) if i in k else 0 for i in range(n)]; cm=[cost(x-I[i]) if i in k else 0 for i in range(n)]
    for a,i in enumerate(k):
        Hm[i,i]=(cp[i]+cm[i]-2*c0)/hs**2
        for j in k[a+1:]: Hm[i,j]=Hm[j,i]=(cost(x+I[i]+I[j])+cost(x-I[i]-I[j])-cp[i]-cm[i]-cp[j]-cm[j]+2*c0)/2/hs**2
    er=np.zeros(NP); C=np.linalg.inv(Hm[np.ix_(k,k)]); er[fr[k]]=np.sqrt(np.maximum(np.diag(C),0))*sc[fr[k]]; return dict(t=full(x),er=er,c=best.fun,ok=bool(best.success),fr=fr)
# ---- made-up skies: orbits drawn anew for each pair, not from the tables
def sky(rng,P,X,f,be,t,sz='main',mass=1.,ncand=500):
    """t as in PN (alpha, odds, strangers); hidden stars and errors from X; returns motions over the circular speed"""
    n=len(P['s']); F=share(X['h'],P,t); out=np.zeros((n,2)); todo=np.arange(n); fe=X['row']['ferr']; a=np.sqrt(fe*P['ctt']); b=np.sqrt(fe)*P['ctr']/np.sqrt(P['ctt']); c=np.sqrt(np.maximum(fe*P['crr']-b*b,0)); hs=np.zeros(n,bool); hid=X['hid']; law=f if be else None
    for _ in range(300):
        m=len(todo); hf=rng.random(m)<F[todo]; K=np.zeros((m,2)); mf=np.full(m,mass)
        for j in np.where(hf)[0]: k_,g_=hid.kick(rng,P,todo[j],X['p1'],X['p2'],1); K[j]=k_[0]; mf[j]*=g_[0]
        ut,ur,A,e,w=orbits(rng,P['s'][todo,None],(P['M'][todo]*mf)[:,None],law,be,(m,ncand)); W=np.cumsum(w*sizew(A,sz)*e**t[1],1); j=np.minimum((W<rng.random(m)[:,None]*W[:,-1:]).sum(1),ncand-1); z=np.c_[ut[np.arange(m),j],ur[np.arange(m),j]]*np.sqrt(mf)[:,None]
        z=(z+K)*(1+1.5*P['eps'][todo]*rng.normal(size=m))[:,None]; g=rng.normal(size=(m,2)); z[:,0]+=a[todo]*g[:,0]; z[:,1]+=b[todo]*g[:,0]+c[todo]*g[:,1]; ok=inside(P,todo,z); out[todo[ok]]=z[ok]; hs[todo[ok]]=hf[ok]; todo=todo[~ok]
        if not len(todo): break
    ns=min(rng.poisson(t[9]),n)
    if ns: k=rng.choice(n,ns,replace=False); r=X['lim'][k]*np.sqrt(rng.random(ns)); ph=rng.uniform(0,2*np.pi,ns); out[k]=np.c_[r*np.cos(ph),r*np.sin(ph)]-P['p'][k]
    return out,hs
def inside(P,i,z): v=z+P['p'][i]; q=np.maximum((v**2).sum(1),1e-9); return np.sqrt(q)<P['R'][i]+2*np.sqrt((v[:,0]**2*P['ctt'][i]+v[:,1]**2*P['crr'][i]+2*v[:,0]*v[:,1]*P['ctr'][i])/q)
# ---- the sum
CUT=1.7
def kcs(P):
    m=np.load(os.path.join(MY,'orbits.npz'))['mom_new'][:,0]; T,R=m[:,:,0],m[:,:,1]; o,l=1,5; k=(T[:,l]-T[:,o])/(R[:,o]-R[:,l]); C=T[:,o]+k*R[:,o]; return np.interp(P['s'],SK,k),np.interp(P['s'],SK,C),(T+k[:,None]*R)/C[:,None]
def sum_tables(P,X,f,n=6000,seed=9):
    """for each pair: share inside, share under the cut, sums of y and y^2, share of fast ones; bound and hidden, Newton and the law"""
    T=orb(f,'main'); a,b=mixw(P); k,C,_=kcs(P); rng=np.random.default_rng(seed); S=np.zeros((2,2,len(P['s']),5)); fe=X['row']['ferr']; bo=boost(P['s'],P['M'],f); ia=int(np.where(AL==1)[0][0]); tx,ty=cells(UC)
    for i in range(len(P['s'])):
        K,mf=X['hid'].kick(rng,P,i,X['p1'],X['p2'],n); g=rng.normal(size=(n,2))*np.sqrt(fe)*np.array([np.sqrt(P['ctt'][i]),np.sqrt(P['crr'][i])]); u0=rng.random(n); sg=np.where(rng.random((n,2))<.5,-1,1); j_=(rng.random((n,2))-.5)*DU
        for w,(t,kk) in enumerate(((a[i]@T[0][:,0,ia],1.),(np.einsum('smc,s,m->c',T[1][:,:,ia],a[i],b[i]),np.sqrt(bo[i])))):
            c=np.minimum(np.searchsorted(np.cumsum(t),u0*t.sum()),NU*NU-1); z=(np.c_[tx[c],ty[c]]+j_)*kk*sg
            for hh in (0,1): v=(z*np.sqrt(mf)[:,None]+K if hh else z)+g; sp=np.hypot(v[:,0],v[:,1]); y=(v[:,0]**2+k[i]*v[:,1]**2-fe*(P['ctt'][i]+k[i]*P['crr'][i]))/C[i]; cat=inside(P,np.full(n,i),v); q=cat&(sp<CUT); S[hh,w,i]=cat.mean(),q.mean(),(y*q).mean(),(y*y*q).mean(),(cat&(sp>=CUT)).mean()
    return dict(S=S,k=k,C=C)
def sumfit(P,X,Q,U,f,pri):
    """beta and the number of hidden stars from the mean of y under the cut and from the number of faster pairs by sign"""
    S=Q['S']; fe=X['row']['ferr']; v=np.hypot(U[:,0],U[:,1]); inn=v<CUT; y=(U[:,0]**2+Q['k']*U[:,1]**2-fe*(P['ctt']+Q['k']*P['crr']))/Q['C']; mu,sd=pri; No=np.bincount(P['sign'][~inn],minlength=3); occ=np.bincount(P['sign'],minlength=3)>0; q0=mu[9]/772
    def mod(be,a):
        t=mu.copy(); t[2]=a; F=share(X['h'],P,t)[:,None]; A=S[0,0]+be*(S[0,1]-S[0,0]); B=S[1,0]+be*(S[1,1]-S[1,0]); return (1-F)*A,F*B
    m=mod(.5,mu[2]); m=m[0]+m[1]; w=1/np.maximum(m[:,3]/m[:,1]-(m[:,2]/m[:,1])**2,.05)
    def cost(x):
        A,B=mod(x[0],x[1]); m=A+B; my=m[:,2]/m[:,1]; e=(A[:,4]+B[:,4]*np.exp(x[2]))/m[:,0]+q0*(1-CUT**2/X['lim']**2).clip(0); M=np.maximum(np.bincount(P['sign'],e,3),1e-3)[occ]; N=No[occ]
        return .5*np.sum(w[inn]*(y[inn]-my[inn])**2)+np.sum(M-N*np.log(M))+.5*((x[1]-mu[2])/sd[2])**2+.5*(x[2]/.35)**2
    r=minimize(cost,[.5,mu[2],0],method='BFGS'); return r.x,np.sqrt(np.diag(r.hess_inv)),int((~inn).sum())
# ---- G2: cells of speed and direction
SE=np.array([0,.2,.35,.5,.65,.8,1.,1.25,1.6,9.])
def count(U): v=np.hypot(U[:,0],U[:,1]); a=np.degrees(np.arctan2(np.abs(U[:,0]),np.abs(U[:,1]))); return np.bincount((np.searchsorted(SE,v,side='right')-1)*3+np.minimum((a/30).astype(int),2),minlength=27)
def g2(rng,P,X,f,t,U,n=300):
    D=np.array([count(sky(rng,P,X,f,round(float(t[0]),3),t,ncand=300)[0]) for _ in range(n)]); m=np.maximum(D.mean(0),.05); dev=lambda N: 2*np.sum(m-N+np.where(N>0,N*np.log(np.maximum(N,1e-9)/m),0),-1); d=dev(D); o=count(U); s=dev(o); return dict(chi=s,mean=d.mean(),p=((d>=s+2).sum()+1)/(n+1),p0=((d>=s).sum()+1)/(n+1),o=o,m=m)   # the fit has made the seen one smaller by about 2: added back
def fast_one(P,X,Q,ac,T,w,B,f,U,pri):
    """one reading of MAIN and SUM"""
    L=Like(P,X,dens(P,X,[T],w,U)[0],ac,B); return fit(L,pri,(.1,.9)),sumfit(P,X,Q,U,f,pri),L
def cachefile(f): return os.path.join(MY,'cache_%s.npz'%f)
if __name__=='__main__':
    what=sys.argv[1]; t0=time.time(); tick=lambda: 't=%.0fs'%(time.time()-t0); np.set_printoptions(linewidth=170,suppress=True)
    if what=='nodes':
        rng=np.random.default_rng(330); n=40000; out={}
        for i,m in enumerate(MN):
            for j,d in enumerate(DN): o=H.companions(rng,np.full(n,m),np.full(n,d)); k=np.where((o['left']>1e-3)&(o['a']<.35*62e3))[0]; k=k[np.argsort(o['a'][k])]; out['%d_%d'%(i,j)]=np.c_[o['a'][k],o['q'][k],o['lp'][k],o['dm'][k]/m,o['kx'][k],o['ky'][k],o['left'][k],o['ruwe'][k]].astype(np.float32)
        np.savez(os.path.join(MY,'nodes.npz'),n=n,**out); print('nodes',tick())
    if what=='orbits': orbit_tables(); print(tick())
    if what=='cache':
        P=pairs(); X=fixed(P,'main'); w=mixw(P); print(LINE); print('my masses over the table: 5, 50, 95 per cent %s; limit over circular speed, middle %.2f; census share, middle %.3f; hidden kicks stay in the limit'%(np.percentile(P['M']/P['Mtab'],[5,50,95]).round(3),np.median(X['lim']),np.median(X['h'])),tick())
        k,C,my=kcs(P); print('sum: k %.2f, C %.3f; mean y under Newton for alpha %s: %s'%(k.mean(),C.mean(),AL,my.mean(0).round(3)))
        for f in FT:
            T=orb(f,'main'); ac=accept(P,X,T,w); Q=sum_tables(P,X,f); np.savez(cachefile(f),b=ac[0],h=ac[1],S=Q['S'],k=Q['k'],C=Q['C']); i0=np.argmin(abs(LK)); print(f,'boost, middle %.3f; inside the limit: bound %.3f, hidden %.3f (k2 = 1, alpha = 1); from the sum tables %.3f, %.3f'%(np.median(boost(P['s'],P['M'],f)),ac[0][:,i0,0,3].mean(),ac[1][:,4,0,3].mean(),Q['S'][0,0,:,0].mean(),Q['S'][1,0,:,0].mean()),tick(),flush=True)
    if what=='skies':
        f=sys.argv[2]; tr=float(sys.argv[3]); a,b=int(sys.argv[4]),int(sys.argv[5]); P=pairs(); X=fixed(P,'main'); w=mixw(P); T=orb(f,'main'); z=np.load(cachefile(f)); ac=(z['b'],z['h']); B=boost(P['s'],P['M'],f); pri=prior(f)
        for i in range(a,b):
            fn=os.path.join(MY,'sky_%s_%g_%03d.npz'%(f,tr,i))
            if os.path.exists(fn): continue
            t=pri[0].copy(); U,hs=sky(np.random.default_rng([33,i,int(10*tr),ord(f[0])]),P,X,f,tr,t); m,s,L=fast_one(P,X,z,ac,T,w,B,f,U,pri); np.savez(fn,t=m['t'],er=m['er'],s=s[0],se=s[1],nf=s[2],nh=hs.sum()); print(f,tr,i,'MAIN %.3f +- %.3f'%(m['t'][0],m['er'][0]),'alpha %.2f a %.2f'%(m['t'][1],m['t'][2]),'strangers %.1f'%m['t'][9],'SUM %.3f'%s[0][0],'fast %d hidden %d'%(s[2],hs.sum()),m['ok'],tick(),flush=True)
