# OST1 blind second reading: own library (sections 3 and 4)
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(k,'1')
import json,math,glob
import numpy as np
from scipy.optimize import minimize,minimize_scalar,least_squares
from scipy.stats import norm
B=''
G=B+'given/'
KPC=3.0857e19
CONV=KPC/1e6                         # (m/s^2) * CONV = km^2/s^2/kpc
A0={'canonical':9.36e-11*CONV,'alt':1.13e-10*CONV}
FT=('canonical','alt')
WIN=(.72,.93,1.07,1.52)
SD=.11*math.log(10)                  # prior of ln(star mass)
def law(gN,a): gN=np.maximum(gN,1e-9); return .5*(gN+np.sqrt(gN*gN+4*a*gN))
# ---------------- SPARC
def table():
    T={}
    for ln in open(G+'SPARC_Lelli2016c.mrt'):
        w=ln.split()
        if len(w)<18: continue
        try: v=[float(x) for x in w[1:18]]
        except ValueError: continue
        if not os.path.exists(G+'sparc_data/%s_rotmod.dat'%w[0]): continue
        T[w[0]]=dict(name=w[0],T=v[0],D=v[1],eD=v[2],fD=v[3],inc=v[4],einc=v[5],L=v[6],Reff=v[8],Rd=v[10],SBd=v[11],MHI=v[12],RHI=v[13],Vf=v[14],eVf=v[15],Q=int(v[16]))
    return T
def curves(T):
    for n,g in T.items():
        a=np.loadtxt(G+'sparc_data/%s_rotmod.dat'%n,ndmin=2)
        g['R'],g['V'],g['eV']=a[:,0],a[:,1],a[:,2]
        g['V2g']=a[:,3]*abs(a[:,3]); g['V2d']=a[:,4]*abs(a[:,4]); g['V2b']=a[:,5]*abs(a[:,5])
        g['sL']=math.hypot(math.radians(g['einc'])/math.tan(math.radians(min(g['inc'],89.99))),.5*g['eD']/g['D'])
    return T
def gN_of(g,lu,sel=slice(None),smooth=False):
    q=np.exp(lu)
    gn=(g['V2g'][sel]+q*(.5*g['V2d'][sel]+.7*g['V2b'][sel]))/g['R'][sel]
    if smooth:
        x=np.log(g['R'][sel]); x=x-x.mean(); y=np.log(np.maximum(gn,1e-9)); gn=np.exp(np.polyval(np.polyfit(x,y,2),x))
    return gn
def select(T,vmin=80,qmax=2,imin=30,imax=90.1):
    return [g for g in T.values() if g['Q']<=qmax and imin<=g['inc']<=imax and g['Vf']>=vmin]
def windows(R,X):
    x=R/X; return (x>=WIN[0])&(x<=WIN[1]),(x>=WIN[2])&(x<=WIN[3]),(x>=WIN[0])&(x<=WIN[3])
def step_sparc(g,X,a,fit=True,smooth=False,shared=False,swap=False,V=None):
    """returns None if not two points in each window"""
    V=g['V'] if V is None else V
    i,o,u=windows(g['R'],X); u=u&(V>0)&(g['eV']>0); i&=u; o&=u
    if i.sum()<2 or o.sum()<2: return None
    s=u; r=g['R'][s]; v=V[s]; ev=g['eV'][s]/v; ii,oo=i[s],o[s]
    def e(lu): return np.log(v)-.5*np.log(r*law(gN_of(g,lu,s,smooth),a))
    def chi(lu):
        d=e(lu); w=1/ev**2; L=(w*d).sum()/(w.sum()+1/g['sL']**2)
        return (w*(d-L)**2).sum()+(L/g['sL'])**2+(lu/SD)**2,L
    lu=minimize_scalar(lambda x:chi(x)[0],bounds=(-2.,2.),method='bounded',options=dict(xatol=1e-5)).x if fit else 0.
    d=e(lu); S=d[oo].mean()-d[ii].mean()
    if shared: err=math.hypot(ev[oo].mean(),ev[ii].mean())
    else: err=math.sqrt((ev[oo]**2).sum()/oo.sum()**2+(ev[ii]**2).sum()/ii.sum()**2)
    if swap: S=-S
    c,L=chi(lu)
    return dict(name=g['name'],S=float(S),e=err,lu=float(lu),L=float(L),chi=float(c),n=int(s.sum()),ni=int(ii.sum()),no=int(oo.sum()),X=float(X))
# ---------------- Milky Way
M=json.load(open(G+'milky_way.json'))
MR,MV,MC,MS,MG=[np.array(M[k]) for k in ('R','V','C','V2_stars','V2_gas')]
MCi=np.linalg.inv(MC); Sg=np.array(M['s']); RMV={f:np.array(M['RMv'][f]) for f in FT}
if RMV['canonical'].shape[0]!=len(Sg): raise SystemExit
def mw_model(f,s,read='law',a=None):
    if read=='law': return np.sqrt(MR*law((s*MS+MG)/MR,A0[f] if a is None else a))
    from scipy.interpolate import CubicSpline
    return CubicSpline(Sg,RMV[f],axis=0)(s)
def mw_step(f,read='law',fit=True,X=11.5,plant=0.,a=None,swap=False,full=False):
    V=MV.copy(); i,o,u=windows(MR,X)
    if plant: V=np.where(MR>X,V*math.exp(plant),V)
    idx=np.where(u)[0]; Ci=np.linalg.inv(MC[np.ix_(idx,idx)])
    def chi(s): d=(V-mw_model(f,s,read,a))[idx]; return d@Ci@d+((s-1)/.105)**2
    s=minimize_scalar(chi,bounds=(.3,2.),method='bounded',options=dict(xatol=1e-6)).x if fit else 1.
    e=np.log(V/mw_model(f,s,read,a)); w=np.where(o,1./max(o.sum(),1),0)-np.where(i,1./max(i.sum(),1),0)
    S=float(w@e); L=MC/np.outer(V,V); err=math.sqrt(w@L@w)
    if swap: S=-S
    r=dict(S=S,e=err,s=float(s),chi=float(chi(s)),ni=int(i.sum()),no=int(o.sum()))
    if full:
        h=1e-3; dv=(mw_model(f,s+h,read,a)-mw_model(f,s-h,read,a))/(2*h)
        J=dv[idx]; es=1/math.sqrt(J@Ci@J+1/.105**2); dS=-(w@(dv/mw_model(f,s,read,a)))
        # full linear propagation of data errors and prior through the fit
        gain=es**2*(Ci@J); wt=np.zeros(17); wt[idx]=gain; tot=w/V+dS*wt
        r.update(es=es,dSds=float(dS),e_data_fit=float(math.sqrt(tot@MC@tot+(dS*es**2/.105)**2)),e_post=float(math.sqrt(err**2+(dS*es)**2)),ering=e.tolist())
    return r
# ---------------- spread
def ml(S,e):
    S,e=np.asarray(S,float),np.asarray(e,float)
    def f(ls):
        v=np.exp(2*ls)+e**2; mu=(S/v).sum()/(1/v).sum(); return .5*(np.log(v)+(S-mu)**2/v).sum(),mu
    g=np.linspace(math.log(1e-4),math.log(1.),120); b=g[int(np.argmin([f(x)[0] for x in g]))]
    x=minimize_scalar(lambda q:f(q)[0],bounds=(b-.1,b+.1),method='bounded',options=dict(xatol=1e-6)).x
    v0=e**2
    if (v0>0).all():
        m0=(S/v0).sum()/(1/v0).sum(); n0=.5*(np.log(v0)+(S-m0)**2/v0).sum()
        if n0<=f(x)[0]: return m0,0.,1/math.sqrt((1/v0).sum()),n0
    sg=math.exp(x); v=sg**2+e**2
    return f(x)[1],sg,1/math.sqrt((1/v).sum()),f(x)[0]
def verdict(rows,mw,nosub=False,extra=0.):
    S=np.array([r['S'] for r in rows]);e=np.array([r['e'] for r in rows])
    mu,sg,emu,_=ml(S,0*e if nosub else e)
    z=abs(mw['S']-mu)/math.sqrt(sg**2+mw['e']**2+emu**2+extra**2); p=2*norm.sf(z)
    ok=e<=.03; n=int(ok.sum()); k=int((abs(S-mu)[ok]>=abs(mw['S']-mu)).sum()); pr=(1+k)/(1+n)
    w='ORDINARY' if p>=.05 else ('UNUSUAL' if p>=.0027 else 'UNSEEN'); t=abs(mu)/emu
    return dict(word=w,contested=bool((p>=.05)!=(pr>=.05)),p=float(p),p_raw=pr,z=float(z),k=k,nraw=n,S_mw=mw['S'],e_mw=mw['e'],s_mw=mw['s'],mu=float(mu),e_mu=emu,sigma=float(sg),tilt='LEVEL' if t<=2 else ('LEANS' if t<=3 else 'TILTED'),t_mu=float(mu/emu),n=len(S),e_min=float(e.min()),e_med=float(np.median(e)),e_max=float(e.max()))
def sample(T,f,xf=4.5,vmin=80,qmax=2,imin=30,imax=90.1,Xof=None,a=None,**kw):
    out=[]
    for g in select(T,vmin,qmax,imin,imax):
        X=xf*g['Rd'] if Xof is None else Xof(g)
        if X is None or not X>0: continue
        r=step_sparc(g,X,A0[f] if a is None else a,**kw)
        if r: out.append(r)
    return out
