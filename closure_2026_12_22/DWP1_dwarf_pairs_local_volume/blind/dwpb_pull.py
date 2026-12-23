"""DWP1 blind second program: the pulls and the links. Units kpc, km/s, Msun."""
import json, os, ctypes, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); LANE=os.path.dirname(HERE)
SCR=os.environ.get('DWPB_SCRATCH','/tmp/dw_blind')
G=6.6743e-11*1.98841e30/3.0856775814913673e19/1e6
ACC=3.0856775814913673e19/1e6           # m/s^2 -> (km/s)^2/kpc
A0={'canonical':9.3603e-11*ACC,'alt':1.1312e-10*ACC}; GEXT=1.191e-12*ACC
H0=0.0674; OM=0.315; OL=1-OM
TGYR=0.9777922216807891
tage=lambda a: 2/(3*np.sqrt(OL)*H0)*np.arcsinh(np.sqrt(OL/OM*a**3))
TS=tage(1/21.); T0=tage(1.)
EPS2=1e-4; X0=0.5*np.log(EPS2)-0.02; DX=0.006; NT=int((np.log(9000.)-X0)/DX)
RT=np.sqrt(np.maximum(np.exp(2*(X0+DX*np.arange(NT)))-EPS2,1e-10))
SOFT=RT**3/(RT**2+1)**1.5
def links():
    ls=[l.rstrip('\n').split('\t') for l in open(LANE+'/data/links.tsv')]
    h=ls[0]; D={k:[] for k in h}
    for l in ls[1:]:
        for k,v in zip(h,l): D[k].append(v)
    return {k:(v if k in('companion','primary') else np.array(v,float)) for k,v in D.items()}
nu=lambda y: 0.5*(1+np.sqrt(1+4/y))
def a0eff(b1,b2,a0):
    M=b1+b2; mu=b1*b2/M; v2=2/3*np.sqrt(G*a0)*(M**1.5-b1**1.5-b2**1.5)/mu
    return v2**2/(G*M)
_H=json.load(open(LANE+'/dwp1_halo.json')); _lr=np.log(_H['r']); _lb=np.array(_H['lmb'])
def mcold(foot,b,r):
    m=np.array(_H['m'][foot]); x=np.log10(b); i=int(np.clip(np.searchsorted(_lb,x)-1,0,len(_lb)-2)); w=(x-_lb[i])/(_lb[i+1]-_lb[i])
    lm=np.log(np.maximum(m[i],1e-30))*(1-w)+np.log(np.maximum(m[i+1],1e-30))*w   # log m, linear in log b
    x=np.log(r); y=np.interp(x,_lr,lm)
    s=(lm[4]-lm[0])/(_lr[4]-_lr[0]); return np.exp(np.where(x<_lr[0],lm[0]+s*(x-_lr[0]),y))
def moster(ms):
    N,M1,be,ga=0.0351,10**11.590,1.376,0.608
    x=np.linspace(7,14,7001); M=10**x; m=2*N*M/((M/M1)**-be+(M/M1)**ga)
    return 10**np.interp(np.log10(ms),np.log10(m),x)
RHOC=3*H0**2/(8*np.pi*G)
def nfw(M,r):
    c=10**(0.905-0.101*(np.log10(0.674*M)-12)); R=(M/(4/3*np.pi*200*RHOC))**(1/3)
    f=lambda x: np.log1p(x)-x/(1+x); return M*f(c*np.minimum(r,R)/R)/f(c), R, c
def pull(model,foot,b1,b2,L1,L2,r):
    """relative pull before softening, (km/s)^2/kpc"""
    gn=G*(b1+b2)/r**2
    if model=='N': return gn
    if model in('L0','L1'):
        a0=A0[foot]; ae=a0eff(b1,b2,a0); y=gn/ae
        if model=='L0': return gn*nu(y)
        x=GEXT/a0; ye=x*x/(1+x); return gn*nu(np.sqrt(y*y+ye*ye))
    if model=='B': return gn+G*(b1*mcold(foot,b1,r)+b2*mcold(foot,b2,r))/r**2
    if model=='H': return gn+G*(nfw(moster(0.6*L1),r)[0]+nfw(moster(0.6*L2),r)[0])/r**2
def table(*a): return pull(*a,RT)*SOFT/RT
_d=ctypes.POINTER(ctypes.c_double); ptr=lambda x:x.ctypes.data_as(_d)
def lib():
    so=SCR+'/dwpb_orbit.so'
    if not os.path.exists(so) or os.path.getmtime(so)<os.path.getmtime(HERE+'/dwpb_orbit.c'):
        os.makedirs(SCR,exist_ok=True); assert os.system('cc -O3 -shared -fPIC -o %s %s/dwpb_orbit.c -lm'%(so,HERE))==0
    L=ctypes.CDLL(so); L.orbits.restype=ctypes.c_long; L.plain.restype=ctypes.c_long; return L
def run(L,ri,eta,f,mean=1,lam=1,nit=12,tol=1e-6,ts=TS,t0=T0):
    ri=np.ascontiguousarray(ri,float); eta=np.ascontiguousarray(eta,float); f=np.ascontiguousarray(f,float); o=np.zeros((len(ri),6)); c=ctypes.c_double
    n=L.orbits(len(ri),ptr(ri),ptr(eta),NT,c(X0),c(DX),c(EPS2),ptr(f),c(H0),c(OM),c(ts),c(t0),mean,lam,nit,c(tol),ptr(o)); return o,n
