"""step 6 and the vertical pull. (a) thin limit: layer half-thickness b -> 0 for a near-Kuzmin disc and an exponential disc; (b) vertical pull with the term on, over the quasi-linear one, at 2.5 Rd"""
import warnings; warnings.filterwarnings("ignore",category=RuntimeWarning)
import numpy as np, e2_lib as L, sho23_solver as S
from e2_scan import disc
Rd=3.; M=.3*L.A0*Rd**2/S.G; R=np.array([1,2,3,4])*Rd
def kz(b,a=Rd): return lambda R,z:b*b*M/4/np.pi*(a*R*R+(a+3*np.sqrt(z*z+b*b))*(a+np.sqrt(z*z+b*b))**2)/(R*R+(a+np.sqrt(z*z+b*b))**2)**2.5/(z*z+b*b)**1.5
def exk(h): # surface density of a Kuzmin disc with an exponential layer (no far tail)
    return lambda R,z:M*Rd/(2*np.pi*(R*R+Rd*Rd)**1.5)*np.exp(-z/h)/(2*h)
print("(a) d ln V per unit strength at 1,2,3,4 Rd, grid 200x128"); 
for nm in ("m","D"):
    for lab,rh in (("Miyamoto",kz),("Kuzmin surface density, exp layer",exk)):
        for q in (.1,.05,.025,.0125,.00625):
            g=S.Grid(.03*Rd,200*Rd,200,128); m=g.mass(rh(q*Rd)); o=L.Op(g); PN,P,X=L.solve(g,o,m,L.A0,L.pure("deep",nm)); print(f"  {nm} {lab:34s} h/Rd {q:<8g}"+" ".join(f"{v:+.5f}" for v in g.gplane(X,R)/g.gplane(P,R)/2),flush=True)
print("(b) vertical pull relative to the quasi-linear one at R = 2.5 Rd, y0 = .3, h = .1 Rd, strength +2 (D) or +1 (m)")
g,o,m=disc(.3); i=np.argmin(abs(g.rc-2.5*Rd)); PN=g.newton(m); P=g.qumond(m,L.A0); z=g.rc[i]*np.cos(g.tf[1:-1])/(.1*Rd); sel=[np.argmin(abs(z-q)) for q in (.5,1,2,3,5,10)]
for p in ("deep","cut"):
    for nm,c in (("D",2),("m",1)): X=g.lu.solve(o.source(PN,L.pure(p,nm),L.A0)).reshape(PN.shape)*c; print("  ",p,nm,c,"z/h (.5,1,2,3,5,10):",np.round((np.diff(X[i])/np.diff(P[i]))[sel],3))
