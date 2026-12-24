import os; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.optimize import minimize_scalar
pi=np.pi; L=np.log(4)-1
# rank model with one flat field X: W = h X f f' + h mu (f f2' + f2 f') - h mu^2 X. x=|X|/mu, V in units h^4 mu^4/(64 pi^2)
def V1(x):
    W=np.array([[x,1.],[1.,0.]]); A=W@W; P=np.diag([1.,0.])
    F=lambda e: float(np.sum(np.where(e>1e-13,e**2*np.log(np.maximum(e,1e-300)),0.)))
    b=sum(F(np.linalg.eigvalsh(A+s*P)) for s in (1,-1)); f=2*F(np.linalg.eigvalsh(A))
    return 2*(b-f)                                   # two equal copies
v0=V1(0.); dV=lambda x:V1(x)-v0
print("one-loop mass^2 of the flat field: number %.6f, formula 8(log4-1) = %.6f; in h^4 mu^2 = %.6f"%(dV(.01)/1e-4,8*L,L/(8*pi**2)))
u=np.geomspace(1e-3,1e3,13)
print("charge on the flat field: n = 2 w u, w^2 = dV/du, u=x^2. E/n over the mass of one charge; pressure by two ways")
D=lambda u:(dV(np.sqrt(u*1.0005))-dV(np.sqrt(u*.9995)))/(u*.001)
def E(n):
    r=minimize_scalar(lambda lu:n*n/(4*np.exp(lu))+dV(np.exp(lu/2)),bounds=(-9,12),method="bounded",options={"xatol":1e-10}); return r.fun
for a in u:
    w=np.sqrt(D(a)); n=2*w*a; e=w*w*a+dV(np.sqrt(a)); p=w*w*a-dV(np.sqrt(a))
    if 1e-2<a<5e2:
        p2=n*(E(n*1.001)-E(n*.999))/(.002*n)-E(n)
        print("  u=%9.3g n=%9.3g E/(n m)=%.4f pressure=%.4e (from E(n)) %.4e"%(a,n,e/n/np.sqrt(8*L),p,p2))
print("the pressure is negative at every density: charge on the flat direction pulls itself together")
G=6.6743e-11;c=2.99792458e8;hb=1.054571817e-34;ev=1.602176634e-19
H0=67.4e3/3.0856776e22; rho=.685*3*H0**2/(8*pi*G)*c**2*(hb*c)**3/ev**4   # eV^4
Mp=np.sqrt(hb*c/(8*pi*G))*c**2/ev
print("rho^(1/4) = %.3f meV, reduced Planck mass %.3e eV"%(rho**.25*1e3,Mp))
# pull scale of the sector a0 = m_X c^2-type (1/length); kappa = a0 Mp sqrt(8 pi/rho); rho = h^2 mu^4
k=np.sqrt(8*pi*L/(8*pi**2))
print("kindest scale, a0 = m_X: kappa = %.4f h Mp/mu"%k)
for h in (1.,1e-10,1e-20):
    mu=(rho/h**2)**.25; print("  h=%g kappa=%.3g / %.3g"%(h,k*h*Mp/mu,k*h*Mp/mu/1.21))
h=(.5/k/Mp)**(2/3)*rho**(1/6)
mu=(rho/h**2)**.25; print("kappa=1/2 needs h = %.3g (check: kappa = %.4f)"%(h,k*h*Mp/mu))
print("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
