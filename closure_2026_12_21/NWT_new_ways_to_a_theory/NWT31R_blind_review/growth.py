#!/usr/bin/env python3
"""NWT31R step 4 (iii): own linear growth for the yielding rule with a range that shrinks back in time. Baryons (1/6.41) and cold (5.41/6.41), both start at a = 0.001, gas at rest and even.
Baryons feel their own pull plus the larger of the cold's pull and the law's extra; the extra of one wave k: own pull * W3(y) / (1 + W3 (a/k)^2 / L(z)^2), L(z) = L / E(z)^(p/2),
W3 = W + y W'/3 (response averaged over directions), y = baryon web field / a0. Second reading ('switch'): the web field itself decides who pulls, as the rule for whole pulls says.
Own power spectrum (Eisenstein and Hu 1998, no wiggles), own integrator (scipy LSODA). nice -n 10 python3 -B growth.py -> growth.out. Information only; adopts nothing; footings never pooled."""
import os, sys
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
import numpy as np, math
from scipy.integrate import solve_ivp
Om,h,fb,s8,ns=.315,.674,1/6.41,.81,.965; H0=h*1e5/3.0856775814913673e22; MPC=3.0856775814913673e22; A0={"canonical":9.3603e-11,"alt":1.1312e-10}
E2=lambda a:Om/a**3+1-Om
k=np.geomspace(1e-5,200,8000); w=np.gradient(np.log(k))*k
om,ob=Om*h*h,Om*h*h*fb; th=2.7255/2.7; s=44.5*math.log(9.83/om)/math.sqrt(1+10*ob**.75); al=1-.328*math.log(431*om)*fb+.38*math.log(22.3*om)*fb**2
Gm=Om*h*(al+(1-al)/(1+(.43*k*s)**4)); q=k/h*th**2/Gm; L0=np.log(2*math.e+1.8*q); T=L0/(L0+(14.2+731/(1+62.5*q))*q*q)
P=k**ns*T*T; x=k*8/h; P*=s8**2/(np.sum(P*(3*(np.sin(x)-x*np.cos(x))/x**3)**2*k*k*w)/(2*math.pi**2))
WEB=1.5*H0**2*Om*math.sqrt(np.sum(P*w)/(2*math.pi**2))*MPC                    # rms peculiar pull of all matter today, m/s^2
W=lambda y:np.sqrt(.25+1/y)-.5; W3=lambda y:W(y)-1/(6*y*np.sqrt(.25+1/y))
def run(a0,kM,L=None,p=0,fac=1.,rule="mode",ex=True,std=None):
    def rhs(t,y):
        a=math.exp(t); e2=E2(a); o=Om/a**3/e2; f=2-1.5*o; own=1.5*o*fb*y[1]; cold=1.5*o*(1-fb)*y[0]; pull=cold
        if ex:
            Dc,Db=std(t)[:2]; D=((1-fb)*Dc+fb*Db)/std.norm; Y=max(fac*fb*WEB*D/a**2*max(y[1]/max(Db,1e-30),1e-3)/a0,1e-9); r=0. if L is None else (a/kM)**2*e2**(p/2)/L**2
            e=own*W3(Y)/(1+W3(Y)*r)
            if rule=="mode": pull=max(cold,e)
            else: pull=e if W(Y)/(1+W(Y)*r)*y[1]*fb>(1-fb)*y[0] else cold
        return [y[2],y[3],own+cold-f*y[2],own+pull-f*y[3]]
    S=solve_ivp(rhs,(math.log(1e-3),0),[1,0,1,0],method="LSODA",rtol=1e-7,atol=1e-9,dense_output=True,max_step=.02 if ex else .05); return S.sol
std=run(None,1,ex=False)
class St:
    def __init__(s,f): s.f=f; q=f(0.); s.norm=(1-fb)*q[0]+fb*q[1]
    def __call__(s,t): return s.f(t)
SD=St(std)
def ratio(sol,z):
    t=-math.log(1+z); q,b=sol(t),SD(t); return ((1-fb)*q[0]+fb*q[1])/((1-fb)*b[0]+fb*b[1])-1,q[1]/b[1]-1
if __name__=="__main__":
    out=[]; 
    def pr(s): print(s,flush=True); out.append(s)
    pr(f"baryons' web pull today / a0: canonical {fb*WEB/A0['canonical']:.4f}, alt {fb*WEB/A0['alt']:.4f}")
    for f,L6 in (("canonical",43.518),("alt",40.225)):
        for lab,kw in (("no range",{}),(f"L {L6} Mpc, power 6",dict(L=L6,p=6))):
            for rule in ("mode","switch"):
                S={kk:run(A0[f],kk,rule=rule,std=SD,**kw) for kk in (.05,.2,.5,1.,3.)}
                pr(f"[{f}] {lab}, {rule}: matter (per cent) "+"; ".join(f"k {kk}: z0 {100*ratio(v,0)[0]:+.2f} z2 {100*ratio(v,2)[0]:+.2f}" for kk,v in S.items())+" | gas k 3: "+", ".join(f"z{z} {100*ratio(S[3.],z)[1]:+.1f}" for z in (2.2,3,4.2)))
        kk=np.geomspace(.03,3,9); r0=np.array([ratio(run(A0[f],q,L=L6,p=6,std=SD),0)[0] for q in kk]); xr=np.interp(np.log(k),np.log(kk),r0); win=P*(3*(np.sin(x)-x*np.cos(x))/x**3)**2*k*k*w; pr(f"[{f}] power 6: linear sigma_8 today {100*(math.sqrt(np.sum(win*(1+xr)**2)/np.sum(win))-1):+.1f} per cent over the standard cold component")
        for fac in (1/3,3): S={kk:run(A0[f],kk,L=L6,p=6,fac=fac,std=SD) for kk in (.05,.2,3.)}; pr(f"[{f}] power 6, web field x {fac:.2g}: matter largest at k 0.05, 0.2 {100*max(ratio(S[kk],z)[0] for kk in (.05,.2) for z in (0,2)):+.2f}; gas k 3 {100*max(ratio(S[3.],z)[1] for z in (2.2,3,4.2)):+.1f}")
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"growth.out"),"w").write("\n".join(out)+"\n")
