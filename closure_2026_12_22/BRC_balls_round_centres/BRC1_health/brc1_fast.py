"""BRC1: the compiled form of brc1_lib.Term (ball.c), same call. The library is built into the system's temporary folder, nothing is left in the lane."""
import ctypes as ct,hashlib,subprocess,tempfile
from brc1_lib import *
class _T(ct.Structure): _fields_=[(k,ct.c_int) for k in "which lessb noshift nt nseg cap".split()]+[(k,ct.c_double) for k in "G a0 rb rc X L rmax step q ly0 dly".split()]+[("K",ct.c_void_p),("I",ct.c_void_p),("seg",ct.c_void_p)]
def _build():
    c=os.path.join(HERE,"ball.c"); h=hashlib.sha256(open(c,"rb").read()).hexdigest()[:16]; so=os.path.join(tempfile.gettempdir(),f"brc1_{h}.so")
    if not os.path.exists(so): t=so+f".{os.getpid()}"; subprocess.run(["cc","-O3","-ffast-math" if 0 else "-O2","-shared","-fPIC","-o",t,c,"-lm"],check=True,stderr=subprocess.DEVNULL); os.replace(t,so)
    return ct.CDLL(so)
_L=_build(); _pp=lambda a:a.ctypes.data_as(ct.c_void_p)
class Fast:
    def __init__(s,which,G,a0,sig=SIG,mean=None,X=None,L=L0,rmax=1e3,step=.12,lessb=False,mut=False,noshift=False,q=Q,tab=None):
        t=tab or (tab1(mut) if which==1 else tab2(sig)); s.K=np.ascontiguousarray(t.K,float); s.I=np.ascontiguousarray(t.I_,float); s.seg=np.array(t.seg() if which==1 else [0,1],np.int32); rb,rc=mean or (0.,0.)
        s.c=_T(which,int(lessb),int(noshift),len(s.K),len(s.seg)-1,400,G,a0,rb,rc,(XB if which==1 else XA) if X is None else X,L,rmax,step,q,LY[0],LY[1]-LY[0],s.K.ctypes.data,s.I.ctypes.data,s.seg.ctypes.data)
    def value(s,m,x,v,kind,force=True,breaks=(),parts=False,field=None):
        m,x,v=(np.ascontiguousarray(a,float) for a in (m,x,v)); k=np.ascontiguousarray(kind,np.int32); n=len(m); F=np.zeros((3,n,3)); T=ct.c_double(); b=np.ascontiguousarray(breaks,float); br=np.zeros((400,6)); nf=0 if field is None else len(field); fl=np.ascontiguousarray(field if nf else np.zeros((1,3)),float); ph=np.zeros((max(nf,1),2))
        nb=_L.value(ct.byref(s.c),n,_pp(m),_pp(x),_pp(v),_pp(k),int(force),_pp(F),ct.byref(T),len(b),_pp(b),_pp(br),nf,_pp(fl),_pp(ph)); info=br[:min(nb,400)]
        return (T.value,F if parts else F.sum(0),info) if not nf else (T.value,F.sum(0),info,ph.T)
