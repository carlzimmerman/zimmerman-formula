"""GAP join (after the premises, dated 2026-12-22): where may the held clock let go? Full metric, units c = H = 1, Lambda = 3.
Outside r_j the clock flows, its flux m is constant: (rF)' = 1 - L r^2 - 2a^2 r^2 w, n' = sigma, speed^2 = n^2 - F must stay >= 0.
Beyond the peak r_pk of the flux the law's extra density is negative and the clock's own mode grows there (HLT1); before the peak the outside speed^2 should come out negative.
MUTATE=1 asks for joins BEFORE the peak to be allowed: must fail, exit 1."""
import os,sys,json,math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
MUT=os.environ.get("MUTATE")=="1"
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"gap_solve.py")).read(); os.environ["MUTATE"]="0"
want=MUT; exec(src[:src.index("kap=[")]); MUT=want; bad=0
def speed2(a,rj,Fj,m,R):
    P=m/a; I=quad(lambda q:q*q*float(w(P/(q*q-P))),rj,R,epsabs=0,epsrel=1e-12,limit=400)[0]
    F=(rj*Fj+(R-rj)-L*(R**3-rj**3)/3-2*a*a*I)/R; sp=math.sqrt(P)
    return (math.sqrt(Fj)+a*sp/2*math.log((R-sp)*(rj+sp)/((R+sp)*(rj-sp))))**2-F
rows=[]
for foot in NC:
    for k in (0.1,0.377,0.456,0.5,1.0,10.0):
        for mu in (1e-6,1e-3,0.1):
            a=k*NC[foot]; Mb=mu*MN; Rb=0.3*(3*Mb/L)**(1/3); s,ri,x0=held(a,Mb,Rb); r0=float(s.t_events[0][0])
            X=lambda q:math.sqrt(max(s.sol(q)[0],0)); fl=lambda q:q*q*a*X(q)/(1+X(q))
            rp=float(minimize_scalar(lambda q:-fl(q),bounds=(0.6*r0,0.999*r0),method="bounded",options=dict(xatol=1e-12*r0)).x); v={}
            for t in (0.9,0.97,1.0,1.02):
                rj=t*rp
                if rj>=r0: continue
                Fj=float(F_of(rj,X(rj),1,a)[0]); S=[speed2(a,rj,Fj,fl(rj),rj*(1+d)) for d in (0.003,0.01,0.03,0.1,0.3,1,3,10)]; v[t]=min(S)/(L*r0*r0)
            rows.append(dict(foot=foot,kappa=k,mu=mu,rpk=rp/r0,S=v)); print(foot,k,mu,"r_pk/r0 %.4f"%(rp/r0)," ".join("%.2f:%.2e"%q for q in v.items()))
ck("a join before the peak "+("works" if MUT else "never works (speed^2 < 0)"),all((min(q["S"][0.9],q["S"][0.97])>=0)==MUT for q in rows) if not MUT else all(q["S"][0.97]>=0 for q in rows))
ck("a join at the peak or just beyond works, every kappa and mass",all(q["S"][1.0]>=-1e-9 and q["S"].get(1.02,0)>=0 for q in rows))
json.dump(rows,open("gap_join_MUTATE.json" if MUT else "gap_join.json","w"),indent=1); print("FAILS",bad); sys.exit(1 if bad else 0)
