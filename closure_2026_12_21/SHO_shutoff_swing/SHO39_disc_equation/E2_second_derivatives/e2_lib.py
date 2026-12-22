"""E2 library. L = -(1/8 pi G)[2 grad phi.grad psi - a0^2 P], a0^2 P = a0^2 Q(g^2/a0^2) + F(g_i,t_ij), g = grad psi, t = grad grad psi (psi = Newton).
Vary psi:  Lap phi = div(nu g) + d_i (F_{g_i}/2) - d_i d_j (F_{t_ij}/2).
On the grid: E = sum vol F/2 with F built from linear operators on psi; the source is exactly -dE/dpsi (so the discrete equation is itself the variation of an action).
F is written in a0 = 1 units of g and a unit tide t0 (free: pure numbers do not feel it)."""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"..","..","SHO23_disc_field_kappa")); sys.path.insert(0,os.path.join(HERE,".."))
import numpy as np, scipy.sparse as sp, sho23_solver as S
A0=9.3603e-11/S.ACC; EPS=1e-30
# ---------- invariants; g=(g1,g2,g3), t=(t11,t22,t33,t12,t13,t23)
def inv(g,t):
    y2=g[0]**2+g[1]**2+g[2]**2+EPS; a,b,c=t[0],t[1],t[2]; d,e,f=t[3],t[4],t[5]; v=(a*g[0]+d*g[1]+e*g[2],d*g[0]+b*g[1]+f*g[2],e*g[0]+f*g[1]+c*g[2])
    tr=a+b+c; I2=a*a+b*b+c*c+2*(d*d+e*e+f*f); k=(v[0]*g[0]+v[1]*g[1]+v[2]*g[2])/y2; w=(v[0]**2+v[1]**2+v[2]**2)/y2
    m2=w-k*k; D2=2*(I2-2*w+k*k)-(tr-k)**2                               # misalignment^2, (difference of the perpendicular eigenvalues)^2
    q=tr/3; A,B,C=a-q,b-q,c-q; J2=I2-tr*tr/3; J3=A**3+B**3+C**3+3*(A*(d*d+e*e)+B*(d*d+f*f)+C*(e*e+f*f))+6*d*e*f
    return dict(y2=y2,tr=tr,I2=I2+EPS,m2=m2,D2=D2,J2=J2,B=J2-6*J3**2/(J2*J2+EPS),k=k)     # B: biaxiality, zero in every spherical field
PRE=dict(deep=lambda v:v["y2"]**.75, cut=lambda v:v["y2"]**.75/(1+v["y2"]**.5)**1.5, mid=lambda v:v["y2"]/(1+v["y2"]), low=lambda v:v["y2"]**.75/(1+100*v["y2"])**.75)
def _r(v): return v["tr"]**2/v["I2"]
NUM=dict(m=lambda v:v["m2"]/v["I2"], D=lambda v:v["D2"]/v["I2"], B=lambda v:v["B"]/v["I2"])
for _k in ("m","D","B"):
    f=NUM[_k]
    NUM[_k+"^2"]=lambda v,f=f:f(v)**2; NUM[_k+"^4"]=lambda v,f=f:f(v)**4; NUM[_k+" sat.03"]=lambda v,f=f:f(v)/(f(v)+.03); NUM[_k+" sat.003"]=lambda v,f=f:f(v)/(f(v)+.003)
    NUM[_k+" matter"]=lambda v,f=f:f(v)*_r(v)/3; NUM[_k+" vacuum"]=lambda v,f=f:f(v)*(1-_r(v)/3)**4
    NUM[_k+" k"]=lambda v,f=f:f(v)*v["k"]/v["I2"]**.5
NUM["mD"]=lambda v:v["m2"]*v["D2"]/v["I2"]**2; NUM["mB"]=lambda v:v["m2"]*v["B"]/v["I2"]**2; NUM["DB"]=lambda v:v["D2"]*v["B"]/v["I2"]**2
def pure(pre,num): return lambda g,t:(lambda v:PRE[pre](v)*NUM[num](v))(inv(g,t))
def dF(F,g,t):
    """first derivatives by complex step; t12,t13,t23 count both symmetric entries"""
    o=[]; h=1e-20
    for i in range(9):
        G=[x+0j for x in g]; Tt=[x+0j for x in t]
        if i<3: G[i]=G[i]+1j*h*GS
        else: Tt[i-3]=Tt[i-3]+1j*h*TS
        o.append(F(G,Tt).imag/h/(GS if i<3 else TS))
    return o[:3],o[3:]
GS=TS=1.
def Fnn(F,g,t,n,rel=1e-3):
    """second derivative along t -> t + s n n"""
    d=np.array([n[0]**2,n[1]**2,n[2]**2,n[0]*n[1],n[0]*n[2],n[1]*n[2]]); s=rel*np.sqrt(sum(x*x for x in t[:3])+2*sum(x*x for x in t[3:])+EPS); h=1e-20
    f=lambda q:F([x+0j for x in g],[t[i]+(q+1j*h*s)*d[i] for i in range(6)]).imag/(h*s); return (f(s)-f(-s))/(2*s)
class Op:
    """linear maps psi -> spherical components of g and t at the cell centres (even in theta at axis and plane)"""
    def __init__(o,g):
        o.g=g; nr,nt=g.nr,g.nt; I=sp.identity; e=np.ones(nr); Dx=sp.diags([-e[1:],e[:-1]],[-1,1]).tolil()/(2*g.dx); Dxx=sp.diags([e[1:],-2*e,e[:-1]],[-1,0,1]).tolil()/g.dx**2
        f=sp.lil_matrix((nt+1,nt))
        for j in range(1,nt): f[j,j]=1/g.dtc[j-1]; f[j,j-1]=-1/g.dtc[j-1]
        f=f.tocsr(); av=sp.diags([np.full(nt,.5),np.full(nt,.5)],[0,1],shape=(nt,nt+1)).tocsr(); df=sp.diags([-1/np.diff(g.tf),1/np.diff(g.tf)],[0,1],shape=(nt,nt+1)).tocsr(); T1=av@f; T2=df@f
        r=g.rc; ir=lambda p:sp.diags(np.repeat(r**-p,nt)); k=lambda a,b:sp.kron(a,b,format="csr"); Ir=I(nr); It=I(nt); Dx,Dxx=Dx.tocsr(),Dxx.tocsr(); cot=sp.diags(1/np.tan(g.tc))
        o.gr=ir(1.)@k(Dx,It); o.gt=ir(1.)@k(Ir,T1); o.rr=ir(2.)@(k(Dxx,It)-k(Dx,It)); o.tt=ir(2.)@(k(Ir,T2)+k(Dx,It)); o.pp=ir(2.)@(k(Dx,It)+k(Ir,cot@T1)); o.rt=ir(2.)@(k(Dx,T1)-k(Ir,T1))
        o.vol=(2*np.pi*(g.rf[1:]**3-g.rf[:-1]**3)[:,None]/3*g.dc[None,:]).copy(); o.vol[:4]=0; o.vol[-4:]=0
    def comps(o,P):
        p=P.ravel(); s=P.shape; z=np.zeros(s); return [(o.gr@p).reshape(s),(o.gt@p).reshape(s),z],[(o.rr@p).reshape(s),(o.tt@p).reshape(s),(o.pp@p).reshape(s),(o.rt@p).reshape(s),z,z]
    def source(o,PN,F,a0,t0=1.):
        g,t=o.comps(PN); a,b=dF(F,[x/a0 for x in g],[x/t0 for x in t]); v=lambda q,u:(o.vol*q*a0*a0/u/2).ravel()
        return -(o.gr.T@v(a[0],a0)+o.gt.T@v(a[1],a0)+o.rr.T@v(b[0],t0)+o.tt.T@v(b[1],t0)+o.pp.T@v(b[2],t0)+o.rt.T@v(b[3],t0))
def solve(g,o,M,a0,F=None,t0=1.):
    """quasi-linear potential and the extra potential of F at unit strength"""
    PN=g.newton(M); P=g.qumond(M,a0); X=None if F is None else g.lu.solve(o.source(PN,F,a0,t0)).reshape(PN.shape); return PN,P,X
