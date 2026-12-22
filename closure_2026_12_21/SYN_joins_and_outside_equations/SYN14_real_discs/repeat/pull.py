"""Shell method: h at a galaxy's place from any set of point masses (own mass at the origin included)."""
import numpy as np, ctypes, os, subprocess, tempfile
from common import *
_d=os.environ.get("SYN14R_BUILD",tempfile.gettempdir()); _so=os.path.join(_d,"syn14r_shell_%d.so"%os.getpid())
subprocess.check_call(["cc","-O3","-ffast-math","-mcpu=native","-shared","-o",_so,os.path.join(os.path.dirname(os.path.abspath(__file__)),"shell.c")])
_l=ctypes.CDLL(_so); os.remove(_so); P=ctypes.POINTER(ctypes.c_double)
def _p(a): return a.ctypes.data_as(P)
class Law:
    def __init__(s,foot,screen=True,nth=12,nph=24):
        s.a0=A0[foot]; s.c=cscreen(foot); s.screen=screen; s.umax=3.6
        r,k,L,_=lone(1e11,s.a0,s.c); s.kt=np.ascontiguousarray(np.interp(np.linspace(0,s.umax,2048),r/L,k,left=1,right=0))
        m,w=np.polynomial.legendre.leggauss(nth); p=np.arange(nph)*2*np.pi/nph
        M,Ph=np.meshgrid(m,p,indexing="ij"); S=np.sqrt(1-M**2)
        s.dirs=np.ascontiguousarray(np.stack([S*np.cos(Ph),S*np.sin(Ph),M],-1).reshape(-1,3)); s.wd=np.repeat(w/2/nph,nph)
    def L(s,M): return (np.sqrt(GM*M/s.a0)/s.c)**(1/3)
    def h(s,pos,M,Mloc,rng,rmin,rmax,dl=0.1,eps=0.002,prof=False):
        """pos[0] must be the origin (own mass)."""
        n=int(np.ceil(np.log(rmax/rmin)/dl)); r=rmin*np.exp(dl*(np.arange(n)+rng.random())); wr=np.full(n,dl)
        A=rng.normal(size=(n,3,3)); Q=np.ascontiguousarray(np.linalg.qr(A)[0])
        e=np.full(len(M),eps**2); e[0]=0; x,y,z=(np.ascontiguousarray(pos[:,i]) for i in range(3))
        out=np.zeros(3); pr=np.zeros((n,3)); gm=GM*np.asarray(M,float); iL=1/s.L(np.asarray(Mloc,float))
        _l.pull(len(gm),_p(x),_p(y),_p(z),_p(gm),_p(e),_p(iL),_p(s.kt),ctypes.c_double(s.umax),int(s.screen),ctypes.c_double(s.a0),
                n,_p(r),_p(wr),len(s.wd),_p(s.dirs),_p(s.wd),_p(Q),_p(out),_p(pr))
        return (out,r,pr) if prof else out
def twobody(M1,M2,r,a0): 
    d=2/3*np.sqrt(GM*a0)/r*((M1+M2)**1.5-M1**1.5-M2**1.5)/M1
    return d, d-0.5*GM*M2/r**2
