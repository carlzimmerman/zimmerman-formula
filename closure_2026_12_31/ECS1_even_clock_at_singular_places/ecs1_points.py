"""ECS1, strong point (n = 3): light rays and even slices that leave p, from algebra alone. Known answer: xi = -25.9904."""
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from ecs1_core import *
def roots(f,eta,lo=1e-3,hi=None,N=40000):
    hi=hi or 50*(eta+1)**(2/3)+50
    X=np.exp(np.linspace(np.log(lo),np.log(hi),N)); y=np.array([f(x,eta) for x in X]); out=[]
    for a,b,ya,yb in zip(X[:-1],X[1:],y[:-1],y[1:]):
        if np.isfinite(ya) and np.isfinite(yb) and ya*yb<0:
            r=brentq(f,a,b,args=(eta,),xtol=1e-14,rtol=1e-14)
            if abs(f(r,eta))<1e-6: out.append(r)
    return out
# critical eta for light: eta(X) from the ray equation has a minimum
def eta_light(X): v=np.sqrt(2/X); return X*(1/(1-v)+(S2/3)*np.sqrt(X))
r=minimize_scalar(eta_light,bounds=(2.01,100),method='bounded',options=dict(xatol=1e-12)); eta_c=r.fun
print("light can leave p from eta = %.6f on, that is xi = F3/F0^(5/2) = %.4f   (known: -25.9904); 2m/R there %.4f"%(eta_c,-1.5*eta_c,2/r.x))
# units: eta = d ts/d m in G/c^3 ; the first mass arrives at 1/eta
c3G=2.99792458e8**3/6.6743e-11; print("that is a first mass falling in slower than %.4f c^3/G = %.3e kg/s = %.0f Msun/s"%(1/eta_c,c3G/eta_c,c3G/eta_c/1.98847e30))
def exponent(X,eta):
    v,z,Rv,th=cone(X,eta); ps=np.arctanh(th); a=np.cosh(ps)-v*np.sinh(ps); k=-v*np.cosh(ps)+np.sinh(ps)
    # 4 pi rho R^2 = dm/dR at fixed t : m = R/X, dlnm/dlnR = 1 - dlnX/dlnR
    dlX=z/(eta/X+(S2/6)*np.sqrt(X)); dmdR=(1/X)*(1-dlX)
    c=(6*k*k+dmdR*np.cosh(2*ps))/a**2; return a,c,(-1+np.sqrt(1+4*c))/2,k
print("\neven cones at p (|tanh psi| < 1):  eta, 2m/R, z = (t-t_p)/R, tanh psi, dR/dl, c, beta (N ~ distance^beta; met if beta < 1)")
for eta in (1e4,1e3,100,50,25,eta_c,15,10,7,5,4,3,2.5,2,1.5,1,0.5):
    rs=[x for x in roots(cone_even,eta) if abs(cone(x,eta)[3])<1]; L=roots(cone_light,eta); zl=[z_of(x,eta) for x in L]
    print("eta %9.3f | light rays at z ="%eta,["%.4f"%z for z in sorted(zl)][:3])
    for x in rs:
        a,c,be,k=exponent(x,eta); v,z,Rv,th=cone(x,eta); print("      2m/R %.5f  z %.5f  tanh %.5f  dR/dl %.5f  c %.5f  beta %.5f"%(2/x,z,th,a,c,be))
# where the even cones first exist: eta(X) from cone_even = 0 is monotone piecewise; find the fold by bisection on the number of roots
def good(eta): return [x for x in roots(cone_even,eta) if abs(cone(x,eta)[3])<1]
a,b=7.0,10.0
while b-a>1e-7:
    mid=.5*(a+b)
    if good(mid): b=mid
    else: a=mid
x=good(b); print("\neven slices can reach p from eta = %.5f on, that is xi = %.4f ; 1/eta = %.4f c^3/G ; roots there 2m/R = %s, beta = %s"%(b,-1.5*b,1/b,["%.4f"%(2/q) for q in x],["%.4f"%exponent(q,b)[2] for q in x]))
