"""RLH1: which single change returns the printed halo numbers? Written after check K1 failed. Usage: python3 -I rlh1_k1_scan.py <this folder>"""
import sys, math, os, numpy as np
L=sys.argv[1]; src=open(os.path.join(L,"rlh1.py")).read().split("# ---- K1, K2")[0].replace("os.path.dirname(os.path.abspath(__file__))","L"); sys.argv=["x"]; exec(src)
F=np.concatenate([[0],np.cumsum((TT[1:]*GAM[1:]+TT[:-1]*GAM[:-1])/2*np.diff(LN))]); F-=np.interp(math.log(NBAR),LN,F)
print("depth in K at n_H = 1e-3, 1e-2, 1e-1, 1:",[round(float(np.interp(math.log(q),LN,F))) for q in (1e-3,1e-2,1e-1,1)])
def prof(M200,c,mode,H0=67.77e-3,f=1.):
    r2=(2*G*M200/(200*H0**2))**(1/3); r=np.geomspace(2e-3,600,1500); m=lambda y:np.log1p(y)-y/(1+y)
    if mode=="mean": r2*= .31**(-1/3)
    pot=G*M200/r2*np.log1p(c*r/r2)/(r/r2)/m(c)
    if mode=="r200": pot=np.maximum(pot-G*M200/r2*math.log1p(c)/m(c),0)
    if mode=="ends": pot=np.where(r<r2,pot-G*M200/r2*math.log1p(c)/m(c)+G*M200/r2,G*M200/r)
    return r,np.interp(f*pot/CS2,F,LN),r2
pr=[4.00e5,3.29e19,1.48e19,3.43e18,27.3,.66,1.5]
print("printed J1351:",pr)
for mode,f in (("inf",1),("ends",1),("r200",1),("mean",1),("inf",.72),("inf",.70),("inf",.68),("inf",.66)):
  for fit in "ABC":
    eta=share("HM01",fit)[0]; r,y,r2=prof(7.49e9,5.72,mode,f=f); c=Cloud(r,y,eta); v=[c.mass(5),c.N0,c.seen(WV,3.6),c.seen(WF,3.6),c.W,c.at(1e19),c.at(1e18)]
    r,y,r2=prof(5e9,11.4,mode,f=f); c2=Cloud(r,y,eta); mg=float(np.sum((4*math.pi*r**3*RHO*np.exp(y))[1:]*np.diff(np.log(r))*(r[1:]<r2)))
    e9=share("HM12",fit)[0]; r,y9,_=prof(5.04e9,12.94,mode,f=f); c3=Cloud(r,y9,e9)
    print(f"{mode:5s} f {f:.2f} {fit} | "+" ".join(f"{q:9.3g}" for q in v)+f" | misfit {math.sqrt(np.mean([math.log(a/b)**2 for a,b in zip(v,pr)])):.2f} | BL17 example: gas {mg:.2g} (3e7), N0 {c2.N0:.2g} (1e20), 1e18 at {c2.at(1e18):.2f} (1.25), n0 {math.exp(y[0]):.2g} | Cloud-9 fit M_HI {c3.M:.2g} (5.5e5)")
