import numpy as np, ctypes as C, os
from concurrent.futures import ThreadPoolExecutor
D='SCRATCH/'
R='REPO/'
L=C.CDLL(D+'core.dylib'); NT=4
c_=299792.458; H0=70.; Om=.3
G=6.67430e-11; Ms=1.98841e30; pc=3.0856775814913673e16
_z=np.linspace(0,3,30001); _E=1/np.sqrt(Om*(1+_z)**3+1-Om)
_chi=np.concatenate([[0],np.cumsum((_E[1:]+_E[:-1])/2*np.diff(_z))])*c_/H0
chi=lambda z: np.interp(z,_z,_chi)           # Mpc
Da=lambda z: chi(z)/(1+z)
DM=lambda z: 5*np.log10(chi(z)*(1+z)*1e5)    # d_L in 10 pc
# 1/Sigma_crit in pc^2/Msun = 4 pi G/c^2 * D(m) ; K per Mpc
K=4*np.pi*G/(c_*1e3)**2*(1e6*pc)*Ms/pc**2
P=lambda a: a.ctypes.data_as(C.c_void_p)
def wrap(ra): return np.where(ra>250,ra-360,ra)   # south becomes contiguous (-30..54), north 128..239
class Cat:
    def __init__(s,ra,dec,H=0.05):
        ra=wrap(np.asarray(ra,'f8')); dec=np.asarray(dec,'f8'); s.D0=np.floor(dec.min())-1; s.H=H; row=((dec-s.D0)/H).astype(int); s.nrow=row.max()+1
        s.o=np.lexsort((ra,row)); s.ra=ra[s.o]; d=np.radians(dec[s.o]); s.sd=np.sin(d); s.cd=np.cos(d); s.start=np.searchsorted(row[s.o],np.arange(s.nrow+1)).astype('i8')
    def a(s): return [C.c_long(s.nrow),C.c_double(s.D0),C.c_double(s.H),P(s.start),P(s.ra),P(s.sd),P(s.cd)]
def par(fn,n,nchunk=64):
    ed=np.linspace(0,n,nchunk+1).astype(int)
    with ThreadPoolExecutor(NT) as ex: list(ex.map(lambda k: fn(ed[k],ed[k+1]) if ed[k+1]>ed[k] else None,range(nchunk)))
d_=C.c_double; l_=C.c_long
def shear(cat,e1,e2,w,zb,ch,ra,dec,z,edges,dz=.2,e2s=1.,ras=1.):
    ra=wrap(np.ascontiguousarray(ra,'f8')); dec=np.ascontiguousarray(dec,'f8'); z=np.ascontiguousarray(z,'f8'); cl=chi(z); ed=np.asarray(edges,'f8'); nr=len(ed)-1
    out=np.zeros((len(ra),nr,6))
    def f(a,b): L.shear(*cat.a(),P(e1),P(e2),P(w),P(zb),P(ch),l_(b-a),P(ra[a:b]),P(dec[a:b]),P(z[a:b]),P(cl[a:b]),C.c_int(nr),P(ed),d_(dz),d_(K),d_(e2s),d_(ras),P(out[a:b]))
    par(f,len(ra)); return out
def counts(cat,mag,zg,ra,dec,z,lim,mlo,fz,ex=1.5):
    ra=wrap(np.ascontiguousarray(ra,'f8')); dec=np.ascontiguousarray(dec,'f8'); z=np.ascontiguousarray(z,'f8'); D_=Da(z); lim=np.ascontiguousarray(lim,'f8'); out=np.zeros((len(ra),2))
    def f(a,b): L.counts(*cat.a(),P(mag),P(zg),l_(b-a),P(ra[a:b]),P(dec[a:b]),P(z[a:b]),P(D_[a:b]),P(lim[a:b]),d_(mlo),d_(fz),d_(.5),d_(2.),d_(4.),d_(ex),P(out[a:b]))
    par(f,len(ra)); return out
def isol(cat,mr,zg,ra,dec,z,mrl,fz=.04,R1=1.):
    ra=wrap(np.ascontiguousarray(ra,'f8')); dec=np.ascontiguousarray(dec,'f8'); z=np.ascontiguousarray(z,'f8'); D_=Da(z); mrl=np.ascontiguousarray(mrl,'f8'); out=np.zeros(len(ra),'i8')
    def f(a,b): L.isol(*cat.a(),P(mr),P(zg),l_(b-a),P(ra[a:b]),P(dec[a:b]),P(z[a:b]),P(D_[a:b]),P(mrl[a:b]),d_(fz),d_(R1),P(out[a:b]))
    par(f,len(ra)); return out
def specn(cat,zg,ra,dec,z,dv=1000.,R1=1.,ex=1.):
    ra=wrap(np.ascontiguousarray(ra,'f8')); dec=np.ascontiguousarray(dec,'f8'); z=np.ascontiguousarray(z,'f8'); D_=Da(z); out=np.zeros(len(ra),'i8')
    def f(a,b): L.specn(*cat.a(),P(zg),l_(b-a),P(ra[a:b]),P(dec[a:b]),P(z[a:b]),P(D_[a:b]),d_(dv/c_),d_(R1),d_(ex),P(out[a:b]))
    par(f,len(ra)); return out
def plant(cat,zb,ch,ra,dec,z,lm,tab,lm0,dlm,lr0,dlr,Rmin,Rmax,e2s,ras):
    ra=wrap(np.ascontiguousarray(ra,'f8')); dec=np.ascontiguousarray(dec,'f8'); z=np.ascontiguousarray(z,'f8'); cl=chi(z); lm=np.ascontiguousarray(lm,'f8'); n=len(cat.ra)
    g=[np.zeros((2,n)) for _ in range(NT)]; ed=np.linspace(0,len(ra),NT+1).astype(int); tab=np.ascontiguousarray(tab,'f8')
    def f(k):
        a,b=ed[k],ed[k+1]; L.plant(*cat.a(),P(zb),P(ch),l_(b-a),P(ra[a:b]),P(dec[a:b]),P(z[a:b]),P(cl[a:b]),P(lm[a:b]),P(tab),C.c_int(tab.shape[0]),d_(lm0),d_(dlm),C.c_int(tab.shape[1]),d_(lr0),d_(dlr),d_(Rmin),d_(Rmax),d_(K),d_(e2s),d_(ras),P(g[k][0]),P(g[k][1]))
    with ThreadPoolExecutor(NT) as ex: list(ex.map(f,range(NT)))
    return sum(g)
def loadsrc():
    s={k:np.load(D+f's_{k}.npy') for k in ('ra','dec','e1','e2','w','zb','mag')}
    c=Cat(s['ra'],s['dec']); o={k:np.ascontiguousarray(s[k][c.o]) for k in ('e1','e2','w','zb','mag')}; o['chi']=chi(o['zb'].astype('f8')); return c,o
