"""Audit: (1) cost per piece for several media, (2) distances in w, (3) Gaussian w0,wa tail against published numbers."""
import json, numpy as np
from pathlib import Path
from scipy.integrate import quad
from scipy.optimize import minimize
print("1. cost s = (energy + mean net pressure)/kT; bound directions net zero (von Laue)")
def av(E,d,g):
    Z=quad(lambda p:p**(d-1)*np.exp(-E(p)),0,np.inf)[0]; return quad(lambda p:g(p)*p**(d-1)*np.exp(-E(p)),0,np.inf)[0]/Z
m=20.; H=lambda p:np.sqrt(m*m+p*p)-m
print("  massless 1D %.4f; massless 3D bound in one %.4f; tied sideways (springs, 2 x 1/2 kT) %.4f"%(av(lambda p:p,1,lambda p:p)+1, av(lambda p:p,3,lambda p:p)+1+2/3, av(lambda p:p,3,lambda p:p)+1+1))
print("  heavy m=20, 3D bound in one %.4f"%(m+av(H,3,H)+1+2/3))
for a in (1,2,4,50): 
    V=lambda z:z**a
    print(f"  massless bead, holding energy z^{a}: s = {1+av(V,1,V):.3f}  (= 1 + 1/{a}; only power 1 gives the law's shape)")
print("  tied sideways by constant force instead of springs: %.1f"%(3+1+2))
print("  energy p^2/2 with rest energy booked elsewhere, constant force: s = %.3f"%(av(lambda p:p*p/2,1,lambda p:p*p/2)+1))
print("  internal ladder or slow overdamped height with no carrier energy: s = 1 (height only)")
W={"CMB":(-1.055,.036),"P+":(-.995,.023),"U3":(-.997,.027),"D5":(-.971,.021)}
NC={"P+":(-.914,.040),"U3":(-.866,.052),"D5":(-.872,.039)}
KM={"canonical":(.456,.053,1.),"alt":(.377,.044,.685)}
print("\n2. distances; second row: same with the error of measured kappa folded in; third: DESI + supernovae WITHOUT microwave background")
for f,(k0,ek,D) in KM.items():
  for kn,k,e in (("1/2",.5,0),("meas",k0,ek)):
    for s in (2,3,14/3,5):
      x=s*k*k/4/np.pi/D; dx=2*x*e/k
      print(f"  {f:9s} {kn:4s} s={s:.2f} w>={x-1:.4f} "+" ".join(f"{(x-1-a)/b:+.2f}" for a,b in W.values())+(" | "+" ".join(f"{(x-1-a)/np.hypot(b,dx):+.2f}" for a,b in W.values()) if e else "")+" | noCMB "+" ".join(f"{(x-1-a)/b:+.2f}" for a,b in NC.values()))
ch=json.load(open(Path(__file__).resolve().parents[1]/"../../campaign_fresh_gravity/CFG549_dark_energy_evolution_prediction/cfg549_results.json"))["chains"]
pub=dict(cmb=12.5,pantheonplus=10.7,union3=17.4,desy5=21.0)
print("\n3a. Gaussian d2 of (-1,0) against published Delta chi2 (DESI DR2 table 6)")
G={}
for q,v in ch.items():
    mu=np.array(v["w0wa_mean"]);Ci=np.linalg.inv(v["w0wa_cov"]);G[q]=(mu,Ci); d=np.array([-1,0])-mu; print(f"  {q:13s} {d@Ci@d:.2f} published {pub[q]}")
print("3b. constant-w slice of the same Gaussian against published constant w")
for (q,(mu,Ci)),(a,b) in zip(G.items(),W.values()):
    c=mu[0]+Ci[0,1]/Ci[0,0]*(-(0-mu[1]))*-1 if 0 else mu[0]-Ci[0,1]/Ci[0,0]*(0-mu[1]); print(f"  {q:13s} slice {c:.3f} +- {Ci[0,0]**-.5:.3f}   published {a} +- {b}")
def low(q,l):
    mu,Ci=G[q]; r=minimize(lambda p:(p-mu)@Ci@(p-mu),[l+.05,0.],constraints=[dict(type='ineq',fun=lambda p:p[0]-l),dict(type='ineq',fun=lambda p:p[0]+p[1]-l)],method="SLSQP",options=dict(ftol=1e-12)); return r.fun,r.x
print("3c. price: own minimiser; and price along constant w from the published means and errors")
for f,(k0,ek,D) in KM.items():
  for kn,k in (("1/2",.5),("meas",k0)):
    for s in (2,3,14/3,5):
      x=s*k*k/4/np.pi/D
      print(f"  {f:9s} {kn:4s} s={s:.2f} Gaussian "+" ".join(f"{low(q,-1+x)[0]-low(q,-1.)[0]:6.2f}" for q in G)+"  constant-w "+" ".join(f"{((x-1-a)**2-max(-1-a,0)**2)/b**2:6.2f}" for a,b in W.values()))
