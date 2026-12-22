"""Blind solver for the three-potential member (written before the lane's scripts were opened).
Units: length r_M = sqrt(GM/a0), fields in a0. grad psi = rhat/r^2 - n zhat (n = Newtonian external field).
U = nu(a) a - [beta w + beta'(a.w) ahat],  w = grad chi - beta a,  lap chi = div(beta a),  lap phi = div U.
Q2 = -3 q a0/r_M, q = 1/2 int dr dmu r^-2 [-3 P2 U_r + U_th dP2/dth].  <g_r> = <U_r> over a sphere."""
import warnings; import numpy as np; warnings.filterwarnings("ignore",message=".*encountered in matmul")  # spurious flags of the BLAS build
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
GM=1.32712440018e20; AU=1.495978707e11
def nu_simple(y): return .5+np.sqrt(.25+1/y)
def nu_exp(y): return 1/(-np.expm1(-np.sqrt(y)))
def newt(ge,nu): return brentq(lambda y:y*nu(y)-ge,1e-9,1e6)
def ctrap(f,x):
    o=np.zeros_like(f); o[1:]=np.cumsum(.5*(f[1:]+f[:-1])*np.diff(x)[:,None],axis=0); return o
def run(n,nu,beta=None,Nr=3000,Nm=200,L=40,x0=-7.,x1=7.):
    """beta(s), s=|a|^2 -> (beta, dbeta/ds) for C=1; returns r, base q, extra q, base <U_r>, extra <U_r>"""
    x=np.linspace(x0,x1,Nr); r=np.exp(x); R=r[:,None]; m,wt=leggauss(Nm); st=np.sqrt(1-m*m)
    ar=1/R**2-n*m; at=n*st*np.ones_like(R); s=ar**2+at**2; a=np.sqrt(s)
    P2=1.5*m*m-.5; dP2=-3*m*st
    def q(Ur,Ut): return np.trapezoid(((-3*P2*Ur+dP2*Ut)@wt)/r**2*r,x)/2 if hasattr(np,'trapezoid') else np.trapz(((-3*P2*Ur+dP2*Ut)@wt)/r**2*r,x)/2
    v=nu(a); out=[r,q(v*ar,v*at),0.,(v*ar)@wt/2,0*r]
    if beta is None: return out
    b,bs=beta(s)
    S=bs*(ar*(-4/R**5+4*n*m/R**3)+at*2*n*st/R**3)
    P=np.zeros((L+2,Nm)); P[0]=1; P[1]=m
    for l in range(1,L+1): P[l+1]=((2*l+1)*m*P[l]-l*P[l-1])/(l+1)
    P=P[:L+1]; dP=np.zeros_like(P)
    for l in range(1,L+1): dP[l]=-l*(P[l-1]-m*P[l])/st      # dP/dtheta
    l=np.arange(L+1); sl=(S*wt)@P.T*(2*l+1)/2
    # scaled recursions keep r^l under control
    h=x[1]-x[0]; In=np.zeros_like(sl); Ou=np.zeros_like(sl); f=sl*R**2; e1=np.exp(-(l+1)*h); e2=np.exp(-l*h)
    for i in range(1,Nr): In[i]=e1*In[i-1]+.5*h*(f[i]+e1*f[i-1])
    for i in range(Nr-2,-1,-1): Ou[i]=e2*Ou[i+1]+.5*h*(f[i]+e2*f[i+1])
    c=-(In+Ou)/(2*l+1); dc=-(-(l+1)*In+l*Ou)/(2*l+1)/R
    bn=beta(np.array(n*n))[0]; c[:,1]-=bn*n*r; dc[:,1]-=bn*n
    wr=dc@P-b*ar; wth=(c/R)@dP-b*at
    aw=ar*wr+at*wth; Er=-(b*wr+2*bs*aw*ar); Et=-(b*wth+2*bs*aw*at)
    out[2]=q(Er,Et); out[4]=Er@wt/2; return out
def lor(a1=5.):
    def f(s): d=1+s/a1**2; return 1/d,-1/a1**2/d**2
    return f
if __name__=="__main__":
    a0=9.3603e-11
    for g in (1.778e-10,1.9e-10,2.32e-10):
        rM=np.sqrt(GM/a0); u=-3*a0/rM; n=newt(g/a0,nu_exp)
        print("QUMOND exp law field %.3e read as actual: %.4e ; as Newtonian: %.4e"%(g,u*run(n,nu_exp)[1],u*run(g/a0,nu_exp)[1]))
    C=1.03; n=newt(1.778e-10/a0,nu_simple); print("n",n)
    for kw in ({},dict(Nr=6000,Nm=300,L=80),dict(Nr=1500,Nm=120,L=24)):
        o=run(n,nu_simple,lor(),**kw); print("Q2 base %.4e extra %.4e total %.4e"%(u*o[1],u*C*C*o[2],u*(o[1]+C*C*o[2])))
        for k in (2,5,7,10,15,20,30): 
            B=np.interp(np.log(k*1e3*AU/rM),np.log(o[0]),(o[3]+C*C*o[4])*o[0]**2); B0=np.interp(np.log(k*1e3*AU/rM),np.log(o[0]),o[3]*o[0]**2)
            print("  s=%2d kau  <g>/gN %.4f gamma_v %.4f (beta=0: %.4f)"%(k,B,B**.5,B0**.5))
    be=C/(1+n*n/25); Lb=-2*(n*n/25)/(1+n*n/25); v=nu_simple(n); Ln=-(1/n)/(2*np.sqrt(.25+1/n))/v
    print("linear limit <G> %.4f"%(v*(1+Ln/3)+2/15*(be*Lb)**2))
