import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import erf
R='REPO/_external_data/'
HERE=os.path.dirname(os.path.abspath(__file__))
C=299792.458; H0=70.; OM=.3; GG=4.30091e-6
SH=[(.02,.05),(.05,.08),(.08,.11)]; LC=[9.8,10.3,10.5]
FE=np.array([10.6,10.7,10.8,10.9,11.0,11.1,11.2,11.3,11.4,11.7]); NF=9
AREA={1:5600.,2:2200.}; W=1500.; DB=25.; NB=60
ACC={"canonical":9.3603e-11,"alt":1.1312e-10}; ACK={k:v*3.0857e19/1e6 for k,v in ACC.items()}
_zz=np.linspace(0,.35,3501); _e=1/np.sqrt(OM*(1+_zz)**3+1-OM); _dc=np.r_[0,np.cumsum((_e[1:]+_e[:-1])/2*np.diff(_zz))]*C/H0
DC=lambda z: np.interp(z,_zz,_dc); DA=lambda z: DC(z)/(1+z); ZD=lambda d: np.interp(d,_dc,_zz)
BASE=dict(area=1.0,scat=0.0,iso=.15,lw=False,close=.65,anyloss=.02,zerr=20.,warn=False,lcadd=0.,seed=1,law=False,niso=False,pair='half',flip=0.,rmin=30.,maxv=1500.,aobs=.842842,true=False,A1=False,area1=2720.)
def cfg(**k): d=dict(BASE); d.update(k); return d
def cfg1(**k): return cfg(**{**dict(A1=True,close=.55,anyloss=.105),**k})

# ---------- sky ----------
def loadsky():
    d=np.load(R+'wfi4/sky.npz'); D={k:d[k] for k in d.files}; D['lm1']=np.load(R+'wfi4/scale.npz')['lm']; return D
def massof(D,c):
    l=D['lm1'] if c['A1'] else D['lm']
    if not c['lw']: return l
    g=(l>10.6)&(l<11.7); return D['lw']+np.median((l-D['lw'])[g])
def sky(D,which,c,shift=0.):
    lm=massof(D,c); z=D['z']; ok=np.ones(len(z),bool)
    if c['warn']: ok&=D['warn']==0
    idx=np.flatnonzero(ok&(z>.012)&(z<.125)); ra=np.radians(D['ra'][idx]); de=np.radians(D['dec'][idx])
    X=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]; m=lm[idx]; zz=z[idx]; sk=D['sky'][idx]; red=D['red'][idx]
    h=np.flatnonzero((sk==which)&(zz>=.02)&(zz<.11)&(m>=10.6)&(m<11.7)); T=cKDTree(X); da=DA(zz)*1000
    nb=T.query_ball_point(X[h],2*np.sin(1000./da[h]/2)); n=np.array([len(q) for q in nb]); I=np.repeat(np.arange(len(h)),n); J=np.concatenate([np.asarray(q,int) for q in nb])
    k=J!=h[I]; I=I[k]; J=J[k]; H=h[I]; dv=C*(zz[J]-zz[H])/(1+zz[H]); sep=2*np.arcsin(np.clip(np.linalg.norm(X[J]-X[H],axis=1)/2,0,1)); rp=sep*da[H]
    bad=(np.abs(dv)<1500)&(m[J]>m[H]-c['iso'])&(rp<1000); lone=np.ones(len(h),bool); lone[I[bad]]=False
    sh=np.clip(((zz[h]-.02)/.03).astype(int),0,2); lc=np.array(LC)[sh]+c['lcadd']; as_=sep*206264.8
    dv=dv-shift; p=lone[I]&(np.abs(dv)<W)&(rp>=c['rmin'])&(rp<300)&(as_>55)&(m[J]>=lc[I])&(m[J]<=m[H]-c['iso'])&(sk[J]==which)
    # 40 patches: 8 strips of equal number in RA (starting in the widest empty RA range), 5 in dec
    rh=(D['ra'][idx][h]-300)%360; dh=D['dec'][idx][h]; pat=np.zeros(len(h),int); o=np.argsort(rh); st=np.empty(len(h),int); st[o]=np.arange(len(h))*8//len(h)
    for s in range(8):
        q=np.flatnonzero(st==s); oo=np.argsort(dh[q]); pat[q[oo]]=s*5+np.arange(len(q))*5//len(q)
    return dict(lm=m[h],z=zz[h],red=red[h],lone=lone,sh=sh,pat=pat,I=I[p],J=J[p],dv=dv[p],rp=rp[p],lmj=m[J[p]],redj=red[J[p]],idx=idx,h=h,fine=np.clip(np.searchsorted(FE,m[h],'right')-1,0,NF-1))
def skyhist(S,by=None):
    I=S['I']; vb=np.minimum((np.abs(S['dv'])/DB).astype(int),NB-1); col=S['red'][I].astype(int); rb=(S['rp']>=150).astype(int)
    H=np.zeros((40,2,2,3,NF,NB)); np.add.at(H,(S['pat'][I],col,rb,S['sh'][I],S['fine'][I],vb),1.); return H          # colour 0 blue 1 red
# number per volume above a star mass, corrected for the density of the shells used
ZC=[(9.5,10.3,.05),(10.3,10.5,.08),(10.5,10.6,.10),(10.6,99.,.11)]
def cumul(D,which,c):
    if c['A1'] and not c['lw']:                     # amendment A1: DESI's number per volume
        d=np.load(R+'wfi4/density.npz'); t=np.arange(9.3,12.31,.01); ln=np.log(d['n']); p=np.polyfit(d['t'][-6:-1],ln[-6:-1],1); v=np.where(t<=11.75,np.interp(t,d['t'],ln),np.interp(11.75,d['t'],ln)+p[0]*(t-11.75)); o=np.argsort(-t); return t[o],np.exp(v[o])*2720./c['area1']
    lm=massof(D,c); z=D['z']; ok=(D['sky']==which)
    if c['warn']: ok&=D['warn']==0
    ar=AREA[which]*c['area']*(np.pi/180)**2; vol=lambda a,b: ar/3*(DC(b)**3-DC(a)**3); n=lambda zc,lo: (ok&(z>=.02)&(z<zc)&(lm>=lo)).sum()/vol(.02,zc)
    ref=n(.11,10.6); ms=[]; ws=[]
    for lo,hi,zc in ZC:
        q=ok&(z>=.02)&(z<zc)&(lm>=lo)&(lm<hi); ms.append(lm[q]); ws.append(np.full(q.sum(),1/vol(.02,zc)/(n(zc,10.6)/ref)))
    ms=np.concatenate(ms); ws=np.concatenate(ws); 
    if c['warn']: ws=ws/ (D['warn'][D['sky']==which]==0).mean()
    if c['A1']: ws=ws/.895
    o=np.argsort(-ms); return ms[o],np.cumsum(ws[o])
# ---------- box ----------
AB=.842842; HB=.678; EB=np.sqrt(.307/AB**3+.693); L=250.; OBS=1000*AB/.7      # comoving Mpc/h to the observer's kpc
AH=100*EB*AB     # km/s per comoving Mpc/h
def loadbox():
    d=np.load(HERE+'/box.npz'); B={k:d[k] for k in d.files}
    for k in 'xyz': B[k]=B[k].astype(float)%L
    o=np.argsort(B['id']); i=np.searchsorted(B['id'],B['upid'],sorter=o); i=np.minimum(i,len(o)-1); hi=o[i]; B['host']=np.where((B['upid']!=-1)&(B['id'][hi]==B['upid']),hi,-1); return B
def nfwmass(r,Mv,Rv,Vm):
    """dark matter inside r (kpc); concentration from Vmax over V at the edge"""
    mu=lambda y: np.log(1+y)-y/(1+y); lc=np.linspace(np.log(2.2),np.log(80),400); cc=np.exp(lc); vr=np.sqrt(mu(2.1626)/2.1626*cc/mu(cc))
    q=np.clip(Vm/np.sqrt(GG*Mv/Rv),1.0001,vr[-1]); c=np.exp(np.interp(q,vr,lc)); return Mv*mu(np.minimum(r/Rv,3.)*c)/mu(c)
NLAW=[1.0,1.15,1.5,2.,2.5,3.,4.,5.,7.,10.,14.]
def lawM(r,M,a): g=GG*M/r**2; return (g/2+np.sqrt(g*g/4+g*a))*r*r/GG
def boxmass(B,cum,c):
    ms,nn=cum; x=np.log10(np.maximum(B['sm' if c['true'] else 'obs_sm'],1.)).astype(float); rg=np.random.default_rng(1000+c['seed'])
    if c['scat']>0: x=x+rg.normal(0,c['scat'],len(x))
    o=np.argsort(-x); n=np.empty(len(x)); n[o]=(np.arange(len(x))+.5)/(L/.7)**3; lm=np.interp(n,nn,ms,right=9.0); return lm
def box(B,lm,ax,c,shift=0.):
    """one line of sight; three shells; returns lists of pairs and lone hosts"""
    OBS=1000*c['aobs']/.7; rg=np.random.default_rng([c['seed'],ax,7]); a=[i for i in range(3) if i!=ax]; P=np.c_[B['x'],B['y'],B['z']]; V=np.c_[B['vx'],B['vy'],B['vz']].astype(float); u=P[:,ax]; vl=V[:,ax]
    sel=np.flatnonzero(lm>=9.75+min(c['lcadd'],0)); xy=P[sel][:,a]; T=cKDTree(xy,boxsize=L); m=lm[sel]; u=u[sel]; vl=vl[sel]; ve=rg.normal(0,1,len(sel))*c['zerr']; any_=rg.random(len(sel))<c['anyloss']
    out=[]; wrap=lambda d: d-L*np.round(d/L)
    Rr=1000/OBS; h0=np.flatnonzero((m>=10.6)&(m<11.7)); nb=T.query_ball_point(xy[h0],Rr); n=np.array([len(q) for q in nb]); I0=np.repeat(np.arange(len(h0)),n); J0=np.concatenate([np.asarray(q,int) for q in nb]); k=J0!=h0[I0]; I0=I0[k]; J0=J0[k]
    d=wrap(xy[J0]-xy[h0[I0]]); rp0=np.hypot(d[:,0],d[:,1])*OBS; dx=wrap(u[J0]-u[h0[I0]]); dtrue=(vl[J0]-vl[h0[I0]])+AH*dx; dv0=dtrue+ve[J0]-ve[h0[I0]]
    k=np.abs(dv0-shift*0)<1500+abs(shift)+1500*(shift!=0); I0,J0,rp0,dv0,dx,dtrue=[q[k] for q in (I0,J0,rp0,dv0,dx,dtrue)]
    pr=T.query_pairs(120/OBS,output_type='ndarray'); dd=wrap(xy[pr[:,0]]-xy[pr[:,1]]); prp=np.hypot(dd[:,0],dd[:,1])*OBS; pdv=vl[pr[:,0]]-vl[pr[:,1]]+AH*wrap(u[pr[:,0]]-u[pr[:,1]]); kk=np.abs(pdv)<3000; pr=pr[kk]; prp=prp[kk]
    for s,(z1,z2) in enumerate(SH):
        lc=LC[s]+c['lcadd']; z=ZD((DC(z1)**3+u/L*(DC(z2)**3-DC(z1)**3))**(1/3)); f55=55/206264.8*DA(z)*1000
        gone=any_.copy(); q=np.flatnonzero((prp<f55[pr[:,0]])&(m[pr[:,0]]>=lc)&(m[pr[:,1]]>=lc)); q=rg.permutation(q); lose=rg.random(len(q))<c['close']; first=rg.random(len(q))<.5
        if c['pair']=='half':
            for t in q[lose]:
                i,j=pr[t]
                if gone[i] or gone[j]: continue
                gone[i if rg.random()<.5 else j]=True
        H=h0[I0]; keep=~gone[H]&~gone[J0]; bad=keep&(np.abs(dv0)<1500)&(m[J0]>m[H]-c['iso'])
        if c['pair']=='neighbour': bad&=~((rp0<f55[H])&(rg.random(len(H))<c['close']))
        lone=~gone[h0]; lone[I0[bad]]=False
        ds=dv0-shift; p=keep&lone[I0]&(np.abs(ds)<W)&(rp0>=c['rmin'])&(rp0<300)&(rp0>=f55[H])&(m[J0]>=lc)&(m[J0]<=m[H]-c['iso'])
        g=sel[h0]; cub=(P[g]/L*3).astype(int)%3; out.append(dict(lone=lone,g=g,lm=m[h0],z=z[h0],cube=cub[:,0]*9+cub[:,1]*3+cub[:,2],fine=np.clip(np.searchsorted(FE,m[h0],'right')-1,0,NF-1),I=I0[p],Jg=sel[J0[p]],dv=ds[p],dtrue=dtrue[p],dx=dx[p],rp=rp0[p],lmj=m[J0[p]]))
    return out
def bhist(o,s,dv=None,colour=None,w=None):
    I=o['I']; dv=o['dv'] if dv is None else dv; k=np.abs(dv)<W; vb=np.minimum((np.abs(dv)/DB).astype(int),NB-1); rb=(o['rp']>=150).astype(int); col=np.zeros(len(I),int) if colour is None else colour[I].astype(int)
    H=np.zeros((27,2,2,NF,NB)); np.add.at(H,(o['cube'][I][k],col[k],rb[k],o['fine'][I][k],vb[k]),1.); return H
def satstars(B,lm):
    """for every satellite: true distance to its host (kpc), stars of the other satellites closer in"""
    h=B['host']; q=np.flatnonzero(h>=0); P=np.c_[B['x'],B['y'],B['z']]; d=P[q]-P[h[q]]; d-=L*np.round(d/L); r=np.sqrt((d**2).sum(1))*1000*AB/HB; o=np.lexsort((r,h[q])); hs=h[q][o]; ms=10.**lm[q][o]*(lm[q][o]>9.05); cs=np.cumsum(ms)-ms
    st=np.r_[True,hs[1:]!=hs[:-1]]; base=np.maximum.accumulate(np.where(st,np.arange(len(hs)),0)); cin=cs-cs[base]; r3=np.full(len(h),np.nan); mi=np.zeros(len(h)); r3[q[o]]=r[o]; mi[q[o]]=cin; return r3,mi
def lawdv(B,lm,o,r3,mi,N,foot):
    hg=o['g'][o['I']]; j=o['Jg']; own=B['host'][j]==hg; r=np.maximum(np.where(own,r3[j],100.),5.); Mh=nfwmass(r,B['m'][hg]/HB,B['r'][hg]*AB/HB,B['v'][hg].astype(float)); Ml=lawM(r,N*10.**o['lm'][o['I']]+mi[j],ACK[foot]); f=np.sqrt(Ml/Mh)
    return np.where(own,o['dtrue']*f+(o['dv']-o['dtrue']),o['dv']),own,f
# ---------- fit ----------
SG=np.exp(np.arange(np.log(35),np.log(1100),.02)); BG=np.r_[np.arange(0,.1,.005),np.arange(.1,.99,.01)]
_ed=np.arange(NB+1)*DB; _c=erf(_ed[None]/SG[:,None]/np.sqrt(2)); _g=np.diff(_c,axis=1)/_c[:,-1:]; LP=np.log((1-BG)[None,:,None]*_g[:,None,:]+BG[None,:,None]/NB+1e-300)   # sigma, floor, bin
def prof(H):
    """profile log likelihood over the floor: (n, nsigma)"""
    H=np.atleast_2d(H); return np.stack([(LP@h).max(1) for h in H]) if len(H)<4 else (H@LP.reshape(-1,NB).T).reshape(len(H),len(SG),len(BG)).max(2)
def fitw(H):
    """sigma^2 and floor"""
    H=np.asarray(H,float); sh=H.shape[:-1]; F=H.reshape(-1,NB); out=np.empty(len(F)); 
    for a in range(0,len(F),200):
        P=prof(F[a:a+200]); i=np.clip(P.argmax(1),1,len(SG)-2); r=np.arange(len(P)); y0,y1,y2=P[r,i-1],P[r,i],P[r,i+1]; den=y0-2*y1+y2; d=np.where(den<0,.5*(y0-y2)/np.where(den<0,den,-1),0); out[a:a+200]=np.exp(2*(np.log(SG[i])+np.clip(d,-1,1)*.02))
    out[F.sum(1)<=0]=np.nan; return out.reshape(sh)
def wmatch(Hb,t):
    """Hb (...,NF,NB) weighted so that its pairs follow t (...,NF); returns (...,NB)"""
    n=Hb.sum(-1); w=np.where(n>0,t/np.where(n>0,n,1),0); return (Hb*w[...,None]).sum(-2)
def three(H): sh=H.shape; return H.reshape(sh[:-2]+(3,3,NB))        # fine -> mass class, sub
def leave(H): return np.concatenate([H.sum(0)[None],H.sum(0)[None]-H])
def jk(x):
    n=len(x)-1; v=x[1:]; return np.sqrt((n-1)/n*((v-v.mean(0))**2).sum(0))
