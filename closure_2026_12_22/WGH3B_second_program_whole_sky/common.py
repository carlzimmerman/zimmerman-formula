import numpy as np, ctypes, os, subprocess
from concurrent.futures import ThreadPoolExecutor
from scipy.interpolate import interp1d
from scipy.integrate import cumulative_trapezoid
HERE=os.path.dirname(os.path.abspath(__file__)); R=os.path.dirname(os.path.dirname(HERE))
X=R+'/_external_data/'; O=X+'wgh3b/'; WG=R+'/closure_2026_12_22/WGH3_pairs_weighed_on_the_whole_sky/'
CKMS=299792.458; K=6.0135e-7
_z=np.linspace(0,4,40001); Dc=interp1d(_z,np.r_[0,cumulative_trapezoid(CKMS/70/np.sqrt(.3*(1+_z)**3+.7),_z)])
dang=lambda z:Dc(z)/(1+z)                      # Mpc
kpd=lambda z:dang(z)*1e3*np.pi/180             # kpc per degree, physical
EDGE=np.array([60,71,84,100,117,137,160,186,215,250,400,630,1000.]); NR=12
GZ=[(.02,.13),(.13,.20),(.20,.30)]; GN=['near','middle','far']
ZM=np.array([.3304,.5079,.7177,.9106]); RESP=np.array([[.836,.771,.741,.621],[.844,.778,.748,.626]])
MB=np.array([-.00923,-.01895,-.04004,-.03733]); BE=np.array([0,.381,.619,.803,1.3])
DESI=X+'mss1/shadow/repo/_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits'
def nz(box=False):
    out=[]
    for b in range(4):
        if box:
            z=np.linspace(0,2.5,1251); zz=np.linspace(BE[b],BE[b+1],400)
            n=(np.exp(-.5*((z[:,None]-zz)/(.06*(1+zz)))**2)/(1+zz)).sum(1)
        else:
            f=R+'/../_external_data/desi_dr1_lensing/extracted/covariances/pzwei_sources_desy3_tom%d_zmax3.dat'%(b+1)
            z,n=np.loadtxt(f,skiprows=1,usecols=(0,1)).T
        n=n/n.sum(); z=z*ZM[b]/(z*n).sum(); out.append((z,n))
    return out
def strength(zl,nzs):
    """1/Sigma_crit in pc^2/Msun averaged over each bin, [lens,bin]"""
    zl=np.asarray(zl,float); S=np.zeros((len(zl),4)); dl=Dc(zl)
    for b,(z,n) in enumerate(nzs):
        d=np.maximum(Dc(np.minimum(z,4)),1e-6)
        for i in range(0,len(zl),2000): S[i:i+2000,b]=(np.clip(1-dl[i:i+2000,None]/d,0,None)*n).sum(1)
    return S*(K*dang(zl))[:,None]
_so=O+'cl.so'; _lib=None
def lib():
    global _lib
    if _lib is None:
        os.makedirs(O,exist_ok=True)
        subprocess.check_call(['cc','-O3','-ffast-math','-shared','-fPIC','-o',_so,HERE+'/cl.c']); _lib=ctypes.CDLL(_so)
    return _lib
class Sky:
    """sources sorted into cells of 0.1 degree"""
    def __init__(s,ra,de,e1,e2,w,b,dcs=None):
        s.c=.1; s.r0=np.floor(ra.min()); s.d0=np.floor(de.min()); s.nx=int((ra.max()-s.r0)/s.c)+1; s.ny=int((de.max()-s.d0)/s.c)+1
        c=((de-s.d0)/s.c).astype(np.int64)*s.nx+((ra-s.r0)/s.c).astype(np.int64); o=np.argsort(c,kind='stable')
        s.start=np.r_[0,np.cumsum(np.bincount(c,minlength=s.nx*s.ny))].astype(np.int64)
        s.a=[ra[o].astype(np.float64),de[o].astype(np.float64)]+[v[o].astype(np.float32) for v in (e1,e2,w)]+[b[o].astype(np.uint8)]
        s.a.append((np.zeros(len(ra)) if dcs is None else dcs[o]).astype(np.float32)); s.nb=int(b.max())+1; lib()
    def sums(s,pr,pd,z,own=None,n=None,T=None,sg=1.,nt=3):
        own=np.arange(len(pr)) if own is None else own; n=n or int(own.max())+1; mode=int(T is not None)
        T=np.zeros((len(pr),NR)) if T is None else T
        P=[np.ascontiguousarray(v,np.float64) for v in (pr,pd,kpd(z),Dc(z),dang(z),T)]; own=np.ascontiguousarray(own,np.int64)
        p=lambda v:v.ctypes.data_as(ctypes.c_void_p); LL=ctypes.c_longlong; F=ctypes.c_double; m=len(pr); nc=nt*4
        def run(t):
            i=slice(t*m//nc,(t+1)*m//nc); lo=own[i].min(); k=own[i].max()-lo+1
            out=np.zeros((k,s.nb,NR,4)); q=[np.ascontiguousarray(v[i]) for v in P]; oo=np.ascontiguousarray(own[i]-lo)
            lib().sums(*map(p,s.a),p(s.start),F(s.r0),F(s.d0),F(s.c),LL(s.nx),LL(s.ny),LL(i.stop-i.start),*map(p,q),p(oo),
                ctypes.c_int(mode),F(sg),p(EDGE),ctypes.c_int(NR),ctypes.c_int(s.nb),p(out)); return lo,k,out
        tot=np.zeros((n,s.nb,NR,4))
        with ThreadPoolExecutor(nt) as ex:
            for lo,k,o in ex.map(run,range(nc)): tot[lo:lo+k]+=o
        return tot
