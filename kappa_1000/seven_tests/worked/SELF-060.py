# SELF-060: well with edge pull a0 = H^2 R; depth = (kick)^2/2 = b a0 R  ->  a0/(cH) = (kick/c)/sqrt(2 b)
import numpy as np
from scipy.integrate import quad
K=np.sqrt(8*np.pi/3); c=299792.458
kicks={"no spin, about 175":175.,"spins in the plane, about 4000":4000.,"greatest from a circling pair, about 5000":5000.,"greatest from any collision, 28562":28562.}
# m(x): share of mass inside x=r/R, m(1)=1
def nfw(k): f=lambda y:np.log(1+y)-y/(1+y); return lambda x:f(k*x)/f(k)
def pl(k): return lambda x:x**3*((1+k*k)/(1+k*k*x*x))**1.5
prof={"even ball":lambda x:x**3,"ball rho~1/r":lambda x:x*x,"rho~1/r^2, core 1% cut":lambda x:x if x>0.01 else 1e4*x**3,
 "NFW c=5":nfw(5),"NFW c=10":nfw(10),"Plummer core R/5":pl(5),"Plummer core R/20":pl(20)}
def by_pull(m): return quad(lambda x:m(x)/x**2,1e-7,1,limit=400,points=[0.01])[0]
def by_shell(m):   # potential at centre from shells: int dm/x - 1
    x=np.geomspace(1e-7,1,400001); M=np.array([m(q) for q in x]) ; return np.sum(np.diff(M)/np.sqrt(x[1:]*x[:-1]))-1
print("b centre to edge: 'gross' without, 'net' with the vacuum's repulsion (net = gross - 1/2); two ways for gross")
print("columns: kappa for the four kicks, net depth; last: kick needed for kappa=1/2")
for n,m in prof.items():
    g=by_pull(m); h=by_shell(m); b=g-0.5
    if b<1e-6: print(f"  {n:24s} gross {g:.4f} / {h:.4f}  net 0: no well at all"); continue
    print(f"  {n:24s} gross {g:.4f} / {h:.4f}  net {b:.4f}  "+"  ".join(f"{v/c/np.sqrt(2*b)*K:.4f}" for v in kicks.values())+f"   {0.5/K*np.sqrt(2*b)*c:9.0f} km/s")
print("Escape to infinity ignoring the vacuum, even ball (b=3/2) and point-like edge (b=1):")
for b in (1.5,1.0): print("  b",b,"  ".join(f"{v/c/np.sqrt(2*b)*K:.4f}" for v in kicks.values()))
print("Net b that would give kappa=1/2:", "  ".join(f"{(v/c*K/0.5)**2/2:.2e}" for v in kicks.values()))
print("\nReal sizes: is a well of that depth near the vacuum's limit? (a0 = 9.36e-11 / 1.131e-10; kappa=1/2; b=1)")
for a0,k in ((9.36e-11,.5),(1.131e-10,.5)):
    H=a0*K/k/2.99792458e8
    for v in (5000.,28562.):
        R=(v*1e3)**2/(2*a0); print(f"  a0 {a0:.3e}, kick {v:6.0f}: R = {R/3.0857e22:7.2f} Mpc, repulsion/pull at edge = {H*H*R/a0:.5f}")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
