"""GAP horizon: choice (a), the clock at rest all the way out. Units c = H = 1, Lambda = 3, a = a0/(cH). Outside the balance radius the pull is outward, s = a x = |sigma|.
Equations (from gap_derive.py, constraint differentiated and joined with the flux form):
  2 r a y (2x+x^2)/(1+x)^2 x' = -[2 s y - 2 L r - 4 a^2 r w + (y - r s)(2 s - 4 p)],  y' = -s + 2 p + r a x'/(1+x)^2,  (ln N)' = -s/y,  y = sqrt F, p = a x/(1+x).
Two checks: DOP853 against Radau, and finite differences of the original flux form. MUTATE=1 removes the law's stress w: then the horizon must become regular and the test fail (exit 1)."""
import os,sys,json,math
import numpy as np
from scipy.integrate import solve_ivp
MUT=os.environ.get("MUTATE")=="1"; L=3.0; bad=0; NC={"canonical":math.sqrt(3/(8*math.pi)),"alt":math.sqrt(3/(8*math.pi*0.685))}
def ck(n,ok,d=""):
    global bad; bad+=(not ok); print("PASS" if ok else "FAIL",n,d,flush=True)
def w(x):
    if MUT: return 0.0
    return x*x/2-2*x**3/3+3*x**4/4 if x<1e-3 else math.log1p(x)-x/(1+x)
def slopes(r,x,y,a):
    s=a*x; p=s/(1+x)
    num=2*s*y-2*L*r-4*a*a*r*w(x)+(y-r*s)*(2*s-4*p)
    xp=-num*(1+x)**2/(2*r*a*y*x*(2+x)); return xp,-s+2*p+r*a*xp/(1+x)**2
def run(a,r0,meth):
    if r0==0: ri=1e-6; y0=1.0; x0=math.sqrt(L*ri/3/a)
    else: y0=math.sqrt(1-L*r0*r0); ri=r0*(1+1e-8); x0=math.sqrt(L*(ri-r0)/(a*y0))
    y0=ri*a*x0+math.sqrt((ri*a*x0)**2+1-L*ri*ri-2*a*a*ri*ri*w(x0))   # on the constraint from the first step (without this the first law missed by 2 per cent)
    f=lambda r,u:(lambda q:[2*math.sqrt(abs(u[0]))*q[0],q[1],-a*math.sqrt(abs(u[0]))/u[1]])(slopes(r,math.sqrt(abs(u[0])),u[1],a))
    stop=lambda r,u:u[1]-0.1*y0
    stop.terminal=True
    s1=solve_ivp(f,[ri,1e4],[x0*x0,y0,0.0],method=meth,rtol=1e-11,atol=1e-16,events=stop,dense_output=True)
    r1=s1.t[-1]; x1=math.sqrt(s1.y[0,-1]); y1=s1.y[1,-1]
    # then ln y is the running variable, down to F = 1e-120
    def g(l,u):
        x=math.exp(u[1]); y=math.exp(l); xp,yp=slopes(u[0],x,y,a); return [y/yp,xp/x*y/yp,-a*x/yp]
    s2=solve_ivp(g,[math.log(y1),-138.0],[r1,math.log(x1),s1.y[2,-1]],method=meth,rtol=1e-10,atol=1e-13,dense_output=True)
    return s1,s2
res=[]
for foot in NC:
    for k in [0.01,0.1,0.377,0.456,0.5,1.0,10.0]:
        for r0 in [0.0,0.02,0.04]:
            a=k*NC[foot]; A=run(a,r0,"DOP853"); B=run(a,r0,"Radau")
            rh=A[1].y[0,-1]; T=[]
            for lF in [-2,-10,-30,-60,-120]:
                u=A[1].sol(lF*math.log(10)/2) if lF*math.log(10)/2<A[1].t[0] else None
                if u is not None: T.append((lF,math.exp(u[1]+u[2])*a,a*math.exp(u[1]+lF*math.log(10)/2)))   # surface gravity |sigma| N, and |sigma| sqrt F, at F = 10^lF, units of H
            # finite-difference check of (rF)' = 1 - L r^2 - 2a^2 r^2 w + 2 y (r^2 p)' and of the constraint
            rr=np.linspace(A[0].t[0]+0.3*(A[0].t[-1]-A[0].t[0]),A[0].t[0]+0.9*(A[0].t[-1]-A[0].t[0]),7); er=0
            for q in rr:
                h=1e-5; z=lambda r:(lambda u:(math.sqrt(abs(u[0])),u[1]))(A[0].sol(r)); X,Y=z(q); fl=lambda r:r*r*a*z(r)[0]/(1+z(r)[0]); rF=lambda r:r*z(r)[1]**2
                C=1-L*q*q-2*a*a*q*q*w(X); er=max(er,abs((rF(q+h)-rF(q-h))/2/h-C-2*Y*(fl(q+h)-fl(q-h))/2/h),abs(Y*Y-2*q*a*X*Y-C))
            res.append(dict(foot=foot,kappa=k,r0=r0,rh=rh,dr=abs(B[1].y[0,-1]-rh),dT=abs(math.exp(B[1].y[1,-1]+B[1].y[2,-1]-A[1].y[1,-1]-A[1].y[2,-1])-1),fd=er,T=T))
            print(foot,k,"r0",r0,"r_h %.7f"%rh,"surface gravity %.6f"%T[-1][1],"|sigma| sqrt F at F = 10^n:"," ".join("%d:%.5g"%(t[0],t[2]) for t in T),"| methods %.1g %.1g, equation %.1g"%(res[-1]["dr"],res[-1]["dT"],er),flush=True)
ck("two integrators agree and the original equations hold",all(q["dr"]<1e-6 and q["dT"]<1e-5 and q["fd"]<1e-4 for q in res),"worst %.1g %.1g %.1g"%(max(q["dr"] for q in res),max(q["dT"] for q in res),max(q["fd"] for q in res)))
st=[(q["T"][-1][2]-q["T"][-2][2])/((q["kappa"]*NC[q["foot"]])**2*q["rh"]*30*math.log(10)) for q in res]
ck("the horizon's temperature is finite for every kappa",all(abs(q["T"][-1][1]/q["T"][-2][1]-1)<1e-6 for q in res))
ck("but |sigma| sqrt F (so the slope of F, and the curvature) grows without end, by a0^2 r_h ln(1/sqrt F), for every kappa > 0",all(0.9<g<1.1 for g in st),"ratio to that rule %.4f to %.4f"%(min(st),max(st)))
fl=[]
for foot in NC:
    for k in [0.01,0.1,0.377,0.456,0.5,1.0,10.0]:
        q=[z for z in res if z["foot"]==foot and z["kappa"]==k]; e=[]
        for z in q[1:]: e.append((q[0]["rh"]-z["rh"])*(q[0]["rh"]+z["rh"])/2*(q[0]["T"][-1][1]+z["T"][-1][1])/2/(L*z["r0"]**3/3)-1)
        fl.append(e)
print("first law for a small mass, T dS/dM + 1 at r0 = 0.02, 0.04:"," ".join("%.1e,%.1e"%tuple(e) for e in fl))
ck("first law T dS = -dM in the limit of a small mass, every kappa",all(abs(e[0])<0.01 and abs(e[0])<abs(e[1])+1e-4 for e in fl))
json.dump(res,open("gap_horizon_MUTATE.json" if MUT else "gap_horizon.json","w"),indent=1); print("FAILS",bad); sys.exit(1 if bad else 0)
