# The frozen measuring steps (section 3 + A3): used for the sky and for every computed stream.
from common import *
import ctypes
_l=ctypes.CDLL(WORK+"libmix.dylib"); _d=ctypes.POINTER(ctypes.c_double)
_l.fitmix.argtypes=[_d,ctypes.c_int]+[ctypes.c_double]*4+[ctypes.c_int]*2+[_d]; _l.fitmix.restype=ctypes.c_double
def fitmix(d,a,b,x0=None,nstart=6,smin=0.5,smax=15.):
    d=np.ascontiguousarray(d,float); out=np.zeros(5)
    if x0 is not None: out[:4]=x0[:4]
    _l.fitmix(d.ctypes.data_as(_d),len(d),a,b,smin,smax,nstart,int(x0 is not None),out.ctypes.data_as(_d)); return out
def turn(phi,r,e,half=25.,ntimes=4,full=False,smooth=True):
    """top of a parabola: top bin on error-weighted 3-bin averages, weighted parabola within +-half, centred again on its top 4 times"""
    o=np.argsort(phi); phi,r,e=np.asarray(phi,float)[o],np.asarray(r,float)[o],np.asarray(e,float)[o]; n=len(phi); w=1/e**2
    if n<4: return None
    if smooth:
        s=np.full(n,-np.inf)
        for i in range(1,n-1):
            if phi[i+1]-phi[i-1]<20: k=slice(i-1,i+2); s[i]=np.sum(w[k]*r[k])/np.sum(w[k])
    else: s=r
    if not np.isfinite(s).any(): return None
    p0=phi[int(np.argmax(s))]
    for _ in range(ntimes+1):
        k=np.abs(phi-p0)<=half
        if k.sum()<4: return None
        x=(phi[k]-p0)/10; X=np.stack([np.ones_like(x),x,x*x],1); W=w[k]
        try: c=np.linalg.solve((X*W[:,None]).T@X,(X*W[:,None]).T@r[k])
        except np.linalg.LinAlgError: return None
        if c[2]>=0: return None
        t=-c[1]/(2*c[2]); 
        if abs(t)>6: return None
        rt=c[0]-c[1]**2/(4*c[2]); p1=p0+10*t; kuse=k; p0=p1
    if p0<phi.min()-2.5 or p0>phi.max()+2.5: return None
    return (rt,p0,int(kuse.sum()),phi[kuse]) if full else (rt,p0)
