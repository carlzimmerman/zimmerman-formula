"""ELAST-074: steady tension of a bundle whose fibres are renewed at the rate space grows."""
import numpy as np
from scipy.integrate import quad
np.seterr(all="ignore")
END="Adopts nothing. kappa = 1/2 FITTED; not theory closed."
k=lambda s: np.sqrt(4*np.pi/s)
# u = exp(-Ht) = 1/stretch, age weight 3 u^2 du, E=(1/u-1)/eps, whole share 1/(1+E)
q=lambda f: quad(f,0,1,epsabs=1e-13,epsrel=1e-11,limit=400)[0]
stored=q(lambda u:3*u**2*0.5*(1/u-1)**2*u)
lost  =q(lambda u:u**3*0.5*(1/u-1)**2*u**2/u/u)      # energy of fibres breaking, over 3H
tens  =q(lambda u:u**3*(1-u)/u/u)                    # work of stretching, over 3H
print("one family, eps=1, energy per fibre density N a0^2/(4 pi G):")
print(f" stored {stored:.6f} (1/8)  lost by breaking/(3H) {lost:.6f} (1/24)  tension {tens:.6f} (1/6)")
print(f" tension - stored = {tens-stored:.6f} : not equal unless the lost energy is kept as cold heat")
rng=np.random.default_rng(1); t=rng.exponential(1/3,4_000_000); l=np.exp(t)
print(f" Monte Carlo over ages: stored {np.mean((l-1)**2/2/l):.4f}  tension {np.mean((l-1)/3):.4f}  mean stretch-1 {np.mean(l-1):.4f} (1/2)")
print(f" same with the law's own W=ln(1+E)-E/(1+E) instead of the stored energy: {q(lambda u:3*u*u*(-np.log(u)-1+u)):.6f} (1/12)")
print(f" stretch read as ln: tension {quad(lambda z:np.exp(-3*z)*z/(1+z),0,np.inf)[0]:.6f}")
print("kappa canonical / alt for eps=1:")
for n,s in (("one family, 1/6",1/6),("three crossed families, 1/2",.5),("evenly spread directions, 5/6",5/6)):
    print(f" {n:32s} s={s:.4f}  {k(s):.3f} / {k(s)/1.21:.3f}")
def run(eps):
    F=lambda u:(1/u-1)/eps
    cap=q(lambda u:3*u*u/(1+F(u))); sl=q(lambda u:3*u*u/(1+F(u))**2)
    T=q(lambda u:u*u*F(u)/(1+F(u))/u/eps)
    y=np.logspace(-2,1,31); E0=cap/sl
    R=np.array([q(lambda u:3*u*u*(1/(1+F(u))-1/(1+F(u)+v*E0))) for v in y])/cap
    return T/(cap**2/sl), np.max(np.abs(R/(y/(1+y))-1)), T, 0.5/eps
print("vacuum fibres already stretched: law read off on top of that, three families")
print(" eps     s(3 fam)  kappa can/alt   worst miss of law's shape   mean vacuum strain/a0")
for e in (3,1,.3,.1,.05,.03,.02,.01):
    s,d,T,m=run(e); s*=3
    print(f" {e:<6} {s:9.3f}  {k(s):.3f}/{k(s)/1.21:.3f}   {100*d:6.1f} %   {m:.2f}")
print(f"window 0.29..0.83 asks s = {4*np.pi/.83**2:.1f} .. {4*np.pi/.29**2:.1f}; 1/2 asks {16*np.pi:.2f}")
print(END)
