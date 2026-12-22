"""RLH1, quoted in AMENDMENT_A1.md: the critical halo mass and the factors that return the printed numbers. Usage: python3 -I rlh1_factors.py <this folder>"""
import sys, math, os, numpy as np
L=sys.argv[1]; src=open(os.path.join(L,"rlh1.py")).read().split("# ---- K1, K2")[0].replace("os.path.dirname(os.path.abspath(__file__))","L"); sys.argv=["x"]; exec(src)
F=np.concatenate([[0],np.cumsum((TT[1:]*GAM[1:]+TT[:-1]*GAM[:-1])/2*np.diff(LN))]); F-=np.interp(math.log(NBAR),LN,F)
def prof(M200,c,f=1.,H0=67.77e-3,cap=True):
    r2=(2*G*M200/(200*H0**2))**(1/3); r=np.geomspace(2e-3,600,1500); m=lambda y:np.log1p(y)-y/(1+y); pot=G*M200/r2*np.log1p(c*r/r2)/(r/r2)/m(c); return r,np.interp(f*pot/CS2,F,LN),r2
gas=lambda r,y,r2: float(np.sum((4*math.pi*r**3*RHO*np.exp(y))[1:]*np.diff(np.log(r))*(r[1:]<r2)))
print("\ncritical mass (gas needed = cosmic share 0.157 of the halo), c = 10, by factor f:")
for f in (1,.95,.77,.72):
    ms=np.geomspace(1e9,2e10,300); fr=[gas(*prof(m,10,f))/m for m in ms]; k=int(np.argmax(np.array(fr)>.157)); print(f"  f {f}: {ms[k]:.3g} Msun; gas share at 5e9: {gas(*prof(5e9,10,f))/5e9:.3f}, at 3e9: {gas(*prof(3e9,10,f))/3e9:.3f}")
from scipy.optimize import brentq
eta=share("HM01","A")[0]
def fit_f(M,c,want,uv="HM01"): e=share(uv,"A")[0]; return brentq(lambda f: math.log(want[0](Cloud(*prof(M,c,f)[:2],e))/want[1]),.55,.99,xtol=1e-3)
print("factor f that returns: J1351 mass 4.0e5:",round(fit_f(7.49e9,5.72,(lambda c:c.mass(5),4.0e5)),3)," Cloud-9 (5.04e9, 12.94, HM12) mass 5.5e5:",round(fit_f(5.04e9,12.94,(lambda c:c.M,5.5e5),"HM12"),3)," BL17 example N0 1e20:",round(fit_f(5e9,11.4,(lambda c:c.N0,1e20)),3)," 2.5e9 halo, c 12, N0 1e15:",round(fit_f(2.5e9,12,(lambda c:c.N0,1e15)),3))
