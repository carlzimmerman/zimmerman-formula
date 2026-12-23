"""BLQ1 check of blind system B2 (second form): the push X costs a constant energy density beta a^2/K wherever it is not zero.
Own calculation. Units a = K/(4 pi) = 1 unless said. Information only; adopts nothing; no gate word moves."""
import numpy as np
from math import log, sqrt, pi, exp
def g_law(M, r): gb=M/r**2; return .5*(gb+sqrt(gb*gb+4*gb))
def rc(M):                      # halo pull = 5.4 M / r^2
    lo,hi=.1*sqrt(M),50*sqrt(M)
    for _ in range(80):
        r=.5*(lo+hi); h=g_law(M,r)*r*r-M
        lo,hi=(r,hi) if h<5.4*M else (lo,r)
    return r
p=lambda y: y*y/(1+y)-y+log(1+y)
def Rf(M,beta):                 # D = 5.4M/R^2, y = D/(1-D), p(y)=beta
    lo,hi=rc(M),1e4*sqrt(M)
    for _ in range(100):
        R=.5*(lo+hi); D=5.4*M/R**2; lo,hi=(R,hi) if p(D/(1-D))>beta else (lo,R)
    return R
D=5.4/rc(1)**2/4; beta=p(D/(1-D))
print("rim radius over sqrt(M/a): %.3f; halo's own pull at the rim over a: %.3f; total pull there %.3f"%(rc(1),5.4/rc(1)**2,g_law(1,rc(1))))
print("beta that ends the push at twice the rim: %.3e; pull of the push at its end: %.4f a"%(beta,D/(1-D)))
print("end over rim for masses 1e-4 1 1e4:",*["%.4f"%(Rf(M,beta)/rc(M)) for M in (1e-4,1,1e4)])
# energy of a trial end radius R, by direct integration: J = int 4 pi r^2 [ (Psi(y)+beta)/K + h X ], X(R)=0; is R_f the lowest, and below X = 0 (J = 0)?
def J(R,M=1.,n=20000):
    r=np.linspace(1e-3,R,n); h=np.where(r<rc(M),[g_law(M,x)*x*x-M for x in r],5.4*M); d=h/r**2; y=d/(1-d)
    Psi=y-np.log(1+y); T=lambda f:float(np.sum(.5*(f[1:]+f[:-1])*np.diff(r)))
    X=-(T(y)-np.concatenate([[0],np.cumsum(.5*(y[1:]+y[:-1])*np.diff(r))])); dh=np.gradient(h,r)
    return T(r*r*(Psi+beta))+T(dh*X)
Rs=[1.0,1.5,1.9,2.0,2.1,2.5,4]; print("energy at end/rim ="," ".join("%.1f: %.5f"%(q,J(q*rc(1))) for q in Rs),"(lowest should be at 2.0; no push = 0)")
# two halos right on top of each other
r=.2*rc(1); d=(g_law(1,r)*r*r-1)/r**2; print("halo's own pull at 0.2 rim: %.2f a, two on top of each other %.2f a (the push has no answer from 1 a on)"%(d,2*d))
# real scales
G=6.674e-11; Ms=1.989e30; kpc=3.0857e19
for nm,a in (("canonical",9.3603e-11),("alt",1.1312e-10)):
    f=lambda m: rc(1)*sqrt(G*m*Ms/a)/kpc
    print("%s: rim for 1e9 1e10 1e11 Msun: %.0f %.0f %.0f kpc; two galaxies of 1e11 fall freely from %.0f kpc apart; push ends at a pull of %.2e m/s2"%(nm,f(1e9),f(1e10),f(1e11),4*f(1e11),D/(1-D)*a))
# early universe: typical pull of the smooth unevenness, linear theory, matter era. g = 1.5 Om H0^2 (1+z)^2 D(z) * (3-D displacement today)
# displacement today: 1-D rms about 6 Mpc/h (from the usual spectrum; assumed here, not computed), so 3-D 10.4 Mpc/h
H0=2.27e-18; Om=.315; s=6*sqrt(3)/.7*3.0857e22
def Dg(z):
    x=np.linspace(1e-4,1/(1+z),20000); E=np.sqrt(Om/x**3+1-Om); I=np.sum(1/(x*E)**3)*(x[1]-x[0]); return E[-1]*I
for nm,a in (("canonical",9.3603e-11),("alt",1.1312e-10)):
    print(nm,"typical early pull over the push's end pull at z = 0 1 2 3 5 10 100:",*["%.1f"%(1.5*Om*H0**2*(1+z)**2*Dg(z)/Dg(0)*s/(a*D/(1-D))) for z in (0,1,2,3,5,10,100)])
