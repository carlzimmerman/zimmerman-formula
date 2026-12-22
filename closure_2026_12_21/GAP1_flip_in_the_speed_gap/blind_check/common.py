"""Blind check: shared pieces (cosmology, grid, C calls). Run from the repository root."""
import numpy as np, ctypes as C, os
from concurrent.futures import ThreadPoolExecutor
TMP=os.path.join(os.environ.get('GAP1_BLIND_TMP','gap1_blind_tmp'),'')   # scratch folder for the large arrays
HERE=os.path.dirname(os.path.abspath(__file__))+'/'
OM,H0,CL=0.3,70.,299792.458
G=4.30091e-3                       # pc (km/s)^2 / Msun
SCFAC=4*np.pi*G/CL**2*1e6          # 1/Sigma_crit = SCFAC * Dl[Mpc] * (1-chil/chis)  [pc^2/Msun]
EDGES=np.array([30,60,100,160,250,400,630,1000,1600.])[:9]   # proper kpc
NR=8
RING=[1,2,3]                       # 60-100, 100-160, 160-250
_z=np.linspace(0,3,30001); _i=1/np.sqrt(OM*(1+_z)**3+1-OM)
_c=np.concatenate([[0],np.cumsum((_i[1:]+_i[:-1])/2*np.diff(_z))])*CL/H0
def chi(z): return np.interp(z,_z,_c)      # comoving Mpc, flat
lib=C.CDLL(TMP+'libshear.so')
def P(a,t): return a.ctypes.data_as(C.POINTER(t))
class Grid:
    def __init__(s,ra,dec,h=0.05,box=None):
        s.ra0,s.dec0=(ra.min()-1e-6,dec.min()-1e-6) if box is None else box[:2]
        ram,dem=(ra.max(),dec.max()) if box is None else box[2:]
        s.dd=h; s.dr=h/np.cos(np.deg2rad((s.dec0+dem)/2))
        s.nx=int((ram-s.ra0)/s.dr)+1; s.ny=int((dem-s.dec0)/s.dd)+1
        ix=((ra-s.ra0)/s.dr).astype(np.int64); iy=((dec-s.dec0)/s.dd).astype(np.int64)
        c=iy*s.nx+ix; s.order=np.argsort(c,kind='stable')
        s.start=np.concatenate([[0],np.cumsum(np.bincount(c,minlength=s.nx*s.ny))]).astype(np.int64)
    def args(s): return (P(s.start,C.c_long),C.c_double(s.ra0),C.c_double(s.dec0),C.c_double(s.dr),C.c_double(s.dd),C.c_long(s.nx),C.c_long(s.ny))
def wrap(ra): return np.where(ra>250,ra-360,ra)     # south runs -30..55, north 128..238
def load_src(region):
    a=np.load(f'_external_data/gap1/src_{region}.npy',mmap_mode='r')
    ra=wrap(np.asarray(a[0])); dec=np.asarray(a[1]); g=Grid(ra,dec); o=g.order
    f=lambda x:np.ascontiguousarray(x[o],dtype=np.float32)
    s=dict(g=g,ra=f(ra-g.ra0),dec=f(dec-g.dec0),e1=f(np.asarray(a[2])),e2=f(np.asarray(a[3])),w=f(np.asarray(a[4])),zb=f(np.asarray(a[5])))
    s['chi']=chi(s['zb'].astype(float)).astype(np.float32); return s
def stack(s,ra,dec,z,e1=None,e2=None,s1=1.,s2=1.,dz=0.2,threads=2,chunk=4000):
    n=len(ra); out=np.zeros((n,NR,5),np.float32); d=C.c_double; f=C.c_float
    ra,dec,z=[np.ascontiguousarray(x,dtype=float) for x in(ra,dec,z)]; ch=chi(z)
    e1=s['e1'] if e1 is None else e1; e2=s['e2'] if e2 is None else e2
    def job(i):
        j=min(n,i+chunk)
        lib.stack(C.c_long(j-i),P(ra[i:j],d),P(dec[i:j],d),P(z[i:j],d),P(ch[i:j],d),P(s['ra'],f),P(s['dec'],f),P(e1,f),P(e2,f),P(s['w'],f),P(s['zb'],f),P(s['chi'],f),
          *s['g'].args(),P(EDGES,d),d(dz),d(s1),d(s2),d(SCFAC),None,None,P(out[i:j],f))
    with ThreadPoolExecutor(threads) as ex: list(ex.map(job,range(0,n,chunk)))
    return out
def neigh(ra,dec,z,M,sid,nra,ndec,nz,nM,nid,dzw,rmax=1.0,thr=1.3072,threads=4,chunk=5000):
    g=Grid(nra,ndec,h=0.1); o=g.order; d=C.c_double; l=C.c_long; n=len(ra)
    N=[np.ascontiguousarray(x[o],dtype=float) for x in(nra,ndec,nz,nM)]; ni=np.ascontiguousarray(nid[o],dtype=np.int64)
    T=[np.ascontiguousarray(x,dtype=float) for x in(ra,dec,z,M)]; ch=chi(T[2]); sid=np.ascontiguousarray(sid,dtype=np.int64)
    best=np.zeros(n); cnt=np.zeros(n,np.int32)
    def job(i):
        j=min(n,i+chunk)
        lib.neigh(l(j-i),P(T[0][i:j],d),P(T[1][i:j],d),P(T[2][i:j],d),P(ch[i:j],d),P(T[3][i:j],d),P(sid[i:j],l),l(len(ni)),*[P(x,d) for x in N],P(ni,l),*g.args(),d(rmax),d(dzw),d(thr),P(best[i:j],d),P(cnt[i:j],C.c_int))
    with ThreadPoolExecutor(threads) as ex: list(ex.map(job,range(0,n,chunk)))
    return best,cnt
