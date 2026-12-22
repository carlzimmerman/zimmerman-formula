"""Blind repeat of SYN22: the law for two rigid round bodies made of Gaussians. Uses only E_n from syn20_lib."""
import os,sys
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
sys.dont_write_bytecode=True
import ctypes as C, numpy as np
from scipy.special import erf
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"..","..","SYN20_peaks"))
from syn20_lib import E_n,xlaw,law
L=C.CDLL(HERE+"/rp_core.so"); D=C.POINTER(C.c_double); NC=16
class PP(C.Structure): _fields_=[("n",C.c_int*2),("m",D*2),("v",D*2),("d",C.c_double),("G",C.c_double),("a0",C.c_double),("le",D),("ne",D),("lu0",C.c_double),("dlu",C.c_double),("nu",C.c_int),("noshift",C.c_int)]
L.nodes.argtypes=[C.POINTER(PP),C.c_double,C.c_double,C.c_double,C.c_int,D,C.c_int,D]
L.pull.argtypes=[D,C.c_int,D,D,C.c_int,D]; L.newt.argtypes=[D,C.c_double,C.c_double,C.c_int,D,D,C.c_int,D]
p_=lambda a:a.ctypes.data_as(D)
LU=np.linspace(np.log(1e-24),np.log(1e12),80001); _e,_n=E_n(np.exp(LU),1); LE=np.log(_e); NE=np.asarray(_n,float).copy()
class Pair:
    def __init__(s,b0,b1,G,a0,slo,shi,dens=.5,ng=8,noshift=0,extra=True):
        s.b=[(np.array(m,float),np.array(sig,float)**2) for m,sig in (b0,b1)]; s.G,s.a0,s.slo,s.shi,s.dens,s.ng,s.extra=G,a0,slo,shi,dens,ng,extra
        s.M=[b[0].sum() for b in s.b]; q=s.q=PP(); q.G,q.a0,q.lu0,q.dlu,q.nu,q.noshift=G,a0,LU[0],LU[1]-LU[0],len(LU),noshift; q.le,q.ne=p_(LE),p_(NE)
        for k in (0,1): q.n[k]=len(s.b[k][0]); q.m[k]=p_(s.b[k][0]); q.v[k]=p_(s.b[k][1])
        s.buf=np.zeros((4000,NC)); s.sst=C.c_double(0)
        s.l0,s.dl=np.log(1e-8*s.slo),.005; lr=s.l0+s.dl*np.arange(int((np.log(1e3*shi)-s.l0)/s.dl)); r=np.exp(lr/2); s.tab=[np.log(s.gN(k,r)/r) for k in (0,1)]
    def gN(s,k,r):
        r=np.asarray(r,float)[...,None]; m,v=s.b[k]; x=r/np.sqrt(2*v); small=x<1e-2
        f=np.where(small,4/np.sqrt(np.pi)*x**3/3*(1-.6*x*x),erf(x)-2/np.sqrt(np.pi)*x*np.exp(-x*x)); return s.G*(m*f).sum(-1)/r[...,0]**2
    def nodes(s,d):
        s.q.d=d; n=L.nodes(C.byref(s.q),s.slo,s.shi,s.dens,s.ng,p_(s.buf),len(s.buf),C.byref(s.sst)); assert n>0; return s.buf[:n]
    def newton(s,d):
        """size of the Newton pull between the bodies, and energy"""
        F=U=0.
        for m,v in zip(*s.b[0]):
            S=v+s.b[1][1]; x=d/np.sqrt(2*S); e=erf(x); F+=(s.G*m*s.b[1][0]*(e-2/np.sqrt(np.pi)*x*np.exp(-x*x))/d**2).sum(); U-=(s.G*m*s.b[1][0]*e/d).sum()
        return F,U
    def force(s,d):
        """force on body 0 and on body 1 along the axis 0->1, from the law's potential; and U"""
        F,U=s.newton(d); f=np.array([F,-F])
        if s.extra: n=s.nodes(d); f=f+n[:,9:11].sum(0); U-=n[:,2].sum()
        return f,U
    def stars(s,x,d,e):
        a=np.zeros_like(x); e=np.array(e,float)
        if s.extra: n=s.nodes(d).copy(); L.pull(p_(n),len(n),p_(e),p_(x),len(x),p_(a))
        for k,c in ((0,np.zeros(3)),(1,e*d)): L.newt(p_(s.tab[k]),s.l0,s.dl,len(s.tab[k]),p_(c),p_(x),len(x),p_(a))
        return a
    def one(s,k,r):
        """total pull of body k alone at radius r (separate python path: closed forms for one peak)"""
        r=np.asarray(r,float); g=s.gN(k,r)
        if not s.extra: return g
        m,v=s.b[k]; l=np.arange(np.log(s.slo)-3,np.log(s.shi),.05); t=np.exp(l)[:,None]; S=t+v; q=m*(2*np.pi*S)**-1.5; rho=q.sum(1); c=t[:,0]*(q/S).sum(1)/rho; t=t[:,0]
        e,n=E_n(s.G*rho*np.sqrt(t)/s.a0,1); R=r.reshape(-1,1); A=s.G*rho*t**1.5*e*(2*np.pi*t)**-1.5*np.exp(-R*R/2/t)*t*.05*R/t
        return g+(A*(c**3*(n-3)+(3-R*R/t)*c*c+2*c*c)).sum(1).reshape(r.shape)
