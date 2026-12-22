"""Driver for rp_B.c. Units kpc, km/s, 1e9 Msun; time kpc/(km/s) = 977.8 Myr."""
from rp_lib import *
BL=C.CDLL(HERE+"/rp_B.so"); d_=C.c_double; i_=C.c_int
BL.setup.argtypes=[i_]*3+[d_,i_]+[d_]*6+[D,D,d_,d_,i_]; BL.grid.argtypes=[i_,i_]; BL.grid.restype=D; BL.deposit.argtypes=[D,D,i_]; BL.sample.argtypes=[D,D,i_,D,D]; BL.energies.argtypes=[D]; BL.flags.argtypes=[i_,i_]
GN=6.674e-11*1.989e30/3.0857e19/1e6*1e9; A0C=9.3603e-11*3.0857e19/1e6; TU=3.0857e19/1e3/3.15576e13
class Grid:
    def __init__(s,n=(161,161,49),h=.15,nl=7,amin=None,amax=400.,dl=.3,G=GN,a0=A0C,eps=.02):
        s.n,s.h,s.G,s.a0=n,h,G,a0; s.amin=amin or 1.2*h; s.ns=BL.setup(*n,h,nl,s.amin,amax,dl,G,a0,eps,p_(LE),p_(NE),LU[0],LU[1]-LU[0],len(LU)); s.fix=None; s.mode="live"
    def arr(s,w): return np.ctypeslib.as_array(BL.grid(0,w),shape=s.n)
    def field(s,x,m,extra=True):
        BL.flags(0 if not getattr(s,"noshift",0) else 1,int(extra)); s.out=BL.deposit(p_(x),p_(m),len(m)); BL.field(); e=np.zeros(2); BL.energies(p_(e)); s.UN,s.UE=e
    def at(s,x,w):
        a=np.zeros_like(x); p=np.zeros(len(x)); f=s.arr(w) if isinstance(w,int) else w; BL.sample(p_(f),p_(x),len(x),p_(a),p_(p)); return a,p
    def counts(s): c=np.zeros(200,np.int32); BL.counts(c.ctypes.data_as(C.POINTER(C.c_int))); return c[:s.ns]
