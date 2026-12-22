"""Audit: feeding at a0/c in cosmic time with another integrator; unfed medium; cold part pays; growth; voids."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.stats import norm
D,R=.685,9.1e-5; M=1-D-R
print("4. feeding at a0/c (LSODA in cosmic time, variable = medium energy density eps)")
def go(e,s,v0,seed=1e-12):
    def f(t,q):
        a,eps,v=q; H=np.sqrt(M/a**3+R/a**4+eps+v); y=np.sqrt(1.5*max(eps,0)/e); return [a*H,-3*H*s/e*eps+y*v,-y*v]
    ev=lambda t,q:q[0]-1; ev.terminal=True
    o=solve_ivp(f,(0,3),[5e-4,seed,v0],method="LSODA",rtol=1e-9,atol=1e-14,events=ev,dense_output=True)
    return o
for e,s in ((2,2),(3,3),(4,14/3),(5,5)):
    v0=brentq(lambda v:go(e,s,v).y[1:,-1].sum()-D,.68,1.1); o=go(e,s,v0); a,eps,v=o.y
    y=np.sqrt(1.5*eps/e); y1=np.interp(.5,a,y); i=np.argmin(abs(a-.5)); E1=np.sqrt(M*8+R*16+np.interp(.5,a,eps+v))
    k=y[-1]*np.sqrt(8*np.pi/3/D); print(f"  s={s:.3f} kappa {k:.4f} canonical {k*D**.5:.4f} alt; a0(z=1)/today {y1/y[-1]:.3f} eta {np.log(y1/y[-1])/np.log(E1):+.2f} (E(1)={E1:.3f}); w {-1+s*2/3*y[-1]**2/D:.4f}; start vac/today {v0/D:.3f}")
print("  closed form bead %.4f"%(np.sqrt(2*np.pi/3)*np.tanh(np.arcsinh(np.sqrt(D/(1-D)))/2)/2))
print("4b. NO feeding: P ~ a^(-3 s/e); a0 ~ sqrt(P)")
for n,r in (("bound medium (bead, tied)",1.),("three directions bound in one, massless",7/6)):
    for z in (1,2): print(f"  {n}: eta(0..{z}) = {1.5*r*np.log(1+z)/np.log(np.sqrt(.315*(1+z)**3+.685)):.2f} (record: 0 to 1.82)  a0 ratio {(1+z)**(1.5*r):.2f}")
print("\n5. cold part pays")
OM=.315; OC=OM*(1-1/6.41)
def P(k,f): return k*k/4/np.pi*(D if f=="canonical" else 1)
def grow(s_e,mode):
    """X = clumping mass density + s P, thins as a^-3. mode local: loss follows local expansion; uniform: loss 3 H s P everywhere"""
    fs=s_e/OM
    def F(u,q):
        d,th=q; a3=np.exp(3*u); m=OM/a3; Om=m/(m+D); f=fs*a3
        src={'none':1.5*Om*d,'local':1.5*Om*d,'uniform':1.5*Om*d,'theirs':1.5*Om*(1-f)*d}[mode]
        return [th*((1-f) if mode=='uniform' else 1),-(2-1.5*Om)*th+src]
    o=solve_ivp(F,(np.log(1e-3),0),[1e-3,1e-3],rtol=1e-10,atol=1e-14,dense_output=True); return o.sol(0)[0],o.sol(-np.log(1.5))[0]
g=grow(0,'none'); print("  growth factor/a today %.4f"%g[0])
def t(aend): u=np.linspace(0,np.log(aend),20001); y=1/np.sqrt(OM*np.exp(-3*u)+D); return ((y[1:]+y[:-1])/2*np.diff(u)).sum()*14.4
for f,km in (("canonical",.456),("alt",.377)):
  for k in (.5,km):
    for n,e,s in (("bead",2,2),("three",4,14/3),("tied",5,5)):
      p=P(k,f); a=(OC/s/p)**(1/3)
      l=f"  {f:9s} {k:.3f} {n:5s} held/original cold {e*p/OC*100:.1f}%; spent/original {s*p/OC*100:.1f}%; held/cold left {e*p/(OC-s*p)*100:.1f}%; until a={a:.2f} ({t(a):.1f} Gyr)"
      if k==.5:
        q=grow(e*p,'theirs'); q2=grow(s*p,'theirs'); u=grow(s*p,'uniform'); 
        l+=f"; growth lower: theirs {100*(1-q[0]/g[0]):.2f}, with s {100*(1-q2[0]/g[0]):.2f}, uniform loss {100*(1-u[0]/g[0]):.2f}, loss following local expansion 0"
      print(l)
print("  volume with total density below the need (log-normal field, sigma = rms on the smoothing scale; rough)")
for sig in (1.,2.,3.):
    v=np.log(1+sig**2); print(f"   sigma {sig}: "+" ".join(f"below {q}: {norm.cdf((np.log(q)+v/2)/v**.5):.2f};" for q in (.10,.15,.24,.26,.35,.37)))
