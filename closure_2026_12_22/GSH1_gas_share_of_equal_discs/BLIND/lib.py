import numpy as np, pandas as pd, json
G=4.30091e-6 # kpc (km/s)^2 / Msun
KPC=3.0856775814913673e19
A0={'canonical':9.36e-11,'alt':1.13e-10}
GIV='BLIND_FOLDER/given/'
W=json.load(open(GIV+'gsh1_width.json')); mid=np.array(W['mid'])
L3=np.log10(1.33)
def a0k(f): return A0[f]*KPC/1e6   # (km/s)^2/kpc
def law_v2(b,r,foot): return (b+np.sqrt(b*b+4*a0k(foot)*r*b))/2
def rhi(mhi): return 10**(0.506*mhi-3.293)/2
# ---------- halos
H0=70.; RC=3*(H0/1000)**2/(8*np.pi*G) # Msun/kpc^3
FC=5.41/6.41
def nfwm(x): return np.log1p(x)-x/(1+x)
def r200(m): return (3*10**m/(800*np.pi*RC))**(1/3)
def nfw_v2(m,c,r,fc=FC):
    R=r200(m); return fc*G*10**m*nfwm(c*r/R)/nfwm(c)/r
def c_duffy(m): return 5.71*(10**m/(2e12/0.7))**-0.084
def c_dm(m): return 10**(0.905-0.101*(m-12+np.log10(0.7)))
hc=pd.read_csv(GIV+'halo_counts.csv').values; ht=pd.read_csv(GIV+'halo_table.csv').values
def smhm_moster(m):
    M1=11.590;N=.0351;b=1.376;g=.608; q=10**(m-M1); return m+np.log10(2*N/(q**-b+q**g))
def smhm_behroozi_vir(mv):
    e=-1.777;M1=11.514;a=-1.412;d=3.508;g=.316
    f=lambda x:-np.log10(10**(a*x)+1)+d*(np.log10(1+np.exp(x)))**g/(1+np.exp(10.0**-x))
    return e+M1+f(mv-M1)-f(0.)
# Mvir (BN98, z=0, Om .3) from M200c
def m200_to_vir(m,Dv=101.):
    c=c_dm(m); from scipy.optimize import brentq
    k=nfwm(c)/c**3/200.
    x=np.array([brentq(lambda y: nfwm(y)/y**3/Dv-kk,cc*0.8,cc*4) for kk,cc in zip(np.atleast_1d(k),np.atleast_1d(c))])
    return m+np.log10(nfwm(x)/nfwm(c))
_mg=hc[:,0]; _w=hc[:,1]
_ms=np.linspace(6,12.6,331)
def invert(fs,sig,kind='log'):
    out=[]
    for m in _ms:
        lp=np.log(_w)-0.5*((m-fs)/sig)**2; p=np.exp(lp-lp.max())
        out.append((p*_mg).sum()/p.sum() if kind=='log' else np.log10((p*10**_mg).sum()/p.sum()))
    return np.array(out)
_ok=_mg>9
TAB={}
def _mk():
    fm=smhm_moster(_mg); fb=smhm_behroozi_vir(m200_to_vir(_mg))
    for k in('log','lin'):
        TAB['moster_'+k]=invert(fm,.15,k); TAB['behroozi_'+k]=invert(fb,.218,k)
    TAB['behroozi_novir']=invert(smhm_behroozi_vir(_mg),.218,'log')
    man=[l.split() for l in open(GIV+'mandelbaum2016_lbg_halo_mass.tsv') if l.startswith('blue')]
    x=np.array([float(a[1]) for a in man]); y=np.array([float(a[3]) for a in man])+.05
    t=TAB['moster_log'].copy(); t=np.where(_ms>=10.24,np.interp(_ms,x,y),t); TAB['lensing']=t
    t=TAB['moster_log'].copy(); x2=np.r_[10.0,x[1:]]; y2=np.r_[np.interp(10.0,_ms,t),y[1:]]
    TAB['lensing_smooth']=np.where(_ms>=10.0,np.interp(_ms,x2,y2),t)
_mk()
def mhalo(model,ms,mt):
    if model=='count': return np.interp(mt,ht[:,0],ht[:,1])
    k={'moster':'moster_log','behroozi':'behroozi_log'}.get(model,model)
    return np.interp(ms,_ms,TAB[k])
HAL=['count','moster','behroozi','lensing']
DEF=dict(ds=0,drift=0,dg=0,dD=0,dslope=0,dlean=0,dring=0,rlean=0,lays=0,layg=0,ems=.12,dmh=0,dc=0,ring=1.10,uselean=1,h2=0,h2kind=None,fs=1.12,fg=1.28)
def forecast(model,foot,ms,mg,x,P,extra=None):
    mhi=mg-L3
    r=P['ring']*rhi(mhi)*10**(P['dring']+P['rlean']*x)
    vs=P['fs']*G*10**ms/r*10**(P['lays']*x); vg=P['fg']*G*10**mg/r*10**(P['layg']*x)
    b=vs+vg
    if model=='law': v2=law_v2(b,r,foot)
    elif model=='newton': v2=b
    elif callable(model): v2=b+model(ms,mg,r,P)
    else:
        mh=mhalo(model,ms,np.log10(10**ms+10**mg))+P['dmh']
        c=(c_duffy(mh) if model=='count' else c_dm(mh))*10**P['dc']
        v2=b+nfw_v2(mh,c,r)
    return .5*np.log10(v2)
def usual(mt): return np.polyval(mid,mt)
def huber(A,y,k=1.345,w=None,it=40):
    w0=np.ones(len(y)) if w is None else w
    ww=w0.copy(); b=None
    for _ in range(it):
        AW=A*ww[:,None]; bn=np.linalg.solve(AW.T@A,AW.T@y); r=y-A@bn
        s=1.4826*np.median(np.abs(r-np.median(r)))/1.0
        u=np.abs(r)/(k*s+1e-12); ww=w0*np.where(u<=1,1,1/np.maximum(u,1e-12))
        if b is not None and np.max(np.abs(bn-b))<1e-7: b=bn;break
        b=bn
    return b,r,ww,s
EDG=np.arange(9,11.51,.25)
def design(mt,x,edges=EDG):
    k=np.clip(np.digitize(mt,edges)-1,0,len(edges)-2)
    nb=len(edges)-1; D=np.zeros((len(mt),nb)); D[np.arange(len(mt)),k]=1
    keep=D.sum(0)>=5
    cen=(edges[:-1]+edges[1:])/2
    # galaxies of too thin steps join nearest kept step
    if not keep.all():
        kk=np.where(keep)[0]; k=kk[np.argmin(np.abs(k[:,None]-kk[None,:]),1)]
        D=np.zeros((len(mt),nb)); D[np.arange(len(mt)),k]=1; D=D[:,keep]
    return np.c_[D,mt-cen[k],x],k
# ---------- density gradient of the sample in (ms,mg)
def dens_grad(ms,mg,ms0,mg0,hf=0.8):
    X=np.c_[ms0,mg0]; C=np.cov(X.T); n=len(X); h=hf*n**(-1/6)
    Li=np.linalg.inv(np.linalg.cholesky(C)*h); Z=X@Li.T; Q=np.c_[ms,mg]@Li.T
    g=np.zeros_like(Q)
    Z=Z.astype(np.float32); Q=Q.astype(np.float32)
    for a in range(0,len(Q),500):
        q=Q[a:a+500]; d2=((q[:,None,:]-Z[None])**2).sum(2); w=np.exp(-.5*d2); s=w.sum(1)
        g[a:a+500]=(w@Z)/s[:,None]-q
    # undo smoothing of the kernel to first order: density of data convolved with h^2 C
    return (g@Li)*(1+h*h)
