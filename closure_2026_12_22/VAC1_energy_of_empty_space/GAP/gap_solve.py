"""GAP solve: a galaxy in de Sitter space, full metric. Units c = H = 1 (Lambda = 3), K = 4 pi G. a = a0/(cH) = kappa sqrt(3/(8 pi)) [canonical], divided by sqrt(0.685) [alt].
Matter: a smooth ball on circular orbits (tangential pressure only). Method A: the reduced equation for z = x^2, adaptive steps.
Method B: the flux form with an implicit trapezoid and the constraint, never using A's expanded coefficient.
MUTATE=1 gives the vacuum an attractive sign (Lambda -> -Lambda) in the solver: no balance radius, must fail, exit 1."""
import os,sys,json,math
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
MUT=os.environ.get("MUTATE")=="1"; L=-3.0 if MUT else 3.0; bad=0; out={}
MN=1/(3*math.sqrt(3.0)); NC={"canonical":math.sqrt(3/(8*math.pi)),"alt":math.sqrt(3/(8*math.pi*0.685))}
def ck(n,ok,d=""):
    global bad; bad+=(not ok); print("PASS" if ok else "FAIL",n,d,flush=True)
def w(x): return np.where(x<1e-3,x*x/2-2*x**3/3+3*x**4/4,np.log1p(x)-x/(1+x))
def shape(s):  # smooth ball: enclosed share of the matter and its slope, radius 1
    s=min(s,1.0); return (35*s**3-42*s**5+15*s**7)/8,(105*s**2-210*s**4+105*s**6)/8
def F_of(r,x,e,a):
    C=1-L*r*r-2*a*a*r*r*w(x); R=np.sqrt(r*r*a*a*x*x+C); y=C/(R+e*r*a*x) if e>0 else r*a*x+R
    return y*y,y,R,C
def dx_num(r,x,e,a,src):
    F,y,R,C=F_of(r,x,e,a); W=w(x)
    return 4*e*r*a*x*y*x/(1+x)-2*r*r*y*(a*a*x*x-L-2*a*a*W)/R-src,F,y,R   # the large terms cancelled by hand
def held(a,Mb,Rb,tol=1e-10):
    """from the centre until the pull is zero (r0); z = x^2"""
    def rhs(r,z):
        x=math.sqrt(max(z[0],1e-300)); src=2*Mb*shape(r/Rb)[1]/Rb if r<Rb else 0.0
        num,F,y,R=dx_num(r,x,1,a,src)
        return [num*(1+x)**2*R/(-a*r*r*F*(2+x))]
    ri=1e-4*Rb; g=Mb*105/8*ri/3/Rb**3-L*ri/3; x0=(g+math.sqrt(g*g+4*a*g))/2/a
    ev=lambda r,z: z[0]
    ev.terminal=True; ev.direction=-1
    s=solve_ivp(rhs,[ri,10.0 if MUT else 0.999999/math.sqrt(3)],[x0*x0],method="DOP853",rtol=tol,atol=1e-12*x0*x0,events=ev,dense_output=True)
    return s,ri,x0
def methodB(a,Mb,Rb,ri,x0,N):
    """implicit trapezoid of (rF)' + 2 sqrt F (r^2 K P)' = 1 - L r^2 - 2a^2 r^2 w - 2 M_b' ; returns the radius where the pull is zero"""
    rN=(3*Mb/L)**(1/3); r=ri; x=x0
    grid=np.concatenate([np.geomspace(ri,0.5*rN,N//2)[1:],np.linspace(0.5*rN,1.05*rN,N//2)[1:]]); F,y,_,C=F_of(r,x,1,a); mb=Mb*shape(r/Rb)[0]
    for rn in grid:
        mbn=Mb*shape(rn/Rb)[0]
        def res(xn):
            Fn,yn,_,Cn=F_of(rn,xn,1,a)
            return rn*Fn-r*F+(y+yn)*(rn*rn*a*xn/(1+xn)-r*r*a*x/(1+x))-0.5*(rn-r)*(C+Cn)+2*(mbn-mb)
        lo,hi=0.0,max(2*x,1e-12)
        if res(lo)<=0: return r,rn   # the pull reaches zero inside this step
        k=0
        while res(hi)>0 and k<80: hi*=2; k+=1
        xn=brentq(res,lo,hi,xtol=1e-16,rtol=1e-13); r,x,mb=rn,xn,mbn; F,y,_,C=F_of(r,x,1,a)
    return None,None
kap=[0.01,0.1,0.377,0.456,0.5,1.0,10.0,100.0]; mus=[1e-12,1e-9,1e-6,1e-3,0.1]
rows=[]; nsol=0
for foot in NC:
    for k in kap:
        for mu in mus:
            a=k*NC[foot]; Mb=mu*MN; rN=(3*Mb/abs(L))**(1/3); Rb=0.3*rN
            s,ri,x0=held(a,Mb,Rb)
            ok=(len(s.t_events[0])==1)
            if not ok: rows.append(dict(foot=foot,kappa=k,mu=mu,ok=False,why="body too small for its mass")); continue
            r0=float(s.t_events[0][0]); Minf=L*r0**3/3
            rr=np.linspace(ri,r0*(1-1e-9),4000); xx=np.sqrt(np.maximum(s.sol(rr)[0],0)); F,y,_,_=F_of(rr,xx,1,a)
            v2=rr*a*xx/y                             # r A' = orbital speed^2 / c^2
            flux=rr*rr*a*xx/(1+xx)
            i=int(np.argmax(flux)); g=lambda q:-(q*q*a*(lambda X:X/(1+X))(math.sqrt(max(s.sol(q)[0],0))))
            from scipy.optimize import minimize_scalar
            o=minimize_scalar(g,bounds=(rr[max(i-2,0)],rr[min(i+2,3999)]),method="bounded",options=dict(xatol=1e-12*r0)); rp=float(o.x); m=-float(o.fun)
            # outside, clock flowing, join at the peak: (rF)' = 1 - L r^2 - 2a^2 r^2 w, n' = sigma, clock speed^2 = n^2 - F >= 0
            Fj=float(F_of(rp,math.sqrt(s.sol(rp)[0]),1,a)[0])
            def outside(R):
                P=m/a; xr=lambda q:P/(q*q-P)
                I=quad(lambda q:q*q*float(w(xr(q))),rp,R,epsabs=0,epsrel=1e-11,limit=400)[0]
                Fo=(rp*Fj+(R-rp)-L*(R**3-rp**3)/3-2*a*a*I)/R
                sp=math.sqrt(P); dn=a*sp/2*math.log((R-sp)*(rp+sp)/((R+sp)*(rp-sp)))
                return Fo,(math.sqrt(Fj)+dn)
            S=[]
            for R in rp*np.array([1.01,1.03,1.1,1.3,2,5,20,100,1000]):
                Fo,no=outside(float(R)); S.append(no*no-Fo)
            top=rp*2
            while outside(top)[0]>0: top*=1.3
            lo=rp
            rh=brentq(lambda R:outside(R)[0],top/1.3 if top>rp*2 else rp,top) if outside(top/1.3 if top>rp*2 else rp*1.0000001)[0]>0 else float('nan')
            # exact SdS horizon for the join at r0
            fz=lambda q:1-2*Minf/q-L*q*q/3; rc=brentq(fz,r0,1.5)
            Th=abs(2*Minf/rc**2-2*L*rc/3)/2
            rows.append(dict(foot=foot,kappa=k,mu=mu,ok=True,r0=r0,r0_over_newton=r0/rN,Minf_over_Mb=Minf/Mb,vmax2=float(v2.max()),minF=float(F.min()),rpk_over_r0=rp/r0,flux_over_Mb=m/Mb,Smin=min(S),rh_join_peak=rh,rh_join_r0=rc,T_over_dS=Th))
            nsol+=1
R=[q for q in rows if q["ok"]]
print("foot kappa M/M_N | r0/r_N  Minf/Mb  v^2max  minF  r_pk/r0  m/Mb  minS  r_h(peak) r_h(r0) T/T_dS")
for q in rows: print(q["foot"],q["kappa"],q["mu"],"|"," ".join("%.6g"%q[k] for k in ("r0_over_newton","Minf_over_Mb","vmax2","minF","rpk_over_r0","flux_over_Mb","Smin","rh_join_peak","rh_join_r0","T_over_dS")) if q["ok"] else "NONE")
G=[q for q in rows if q["mu"]<1e-2]
ck("galaxies and clusters (up to 1e-3 of the largest mass): the held clock reaches a balance radius with F > 0, orbits below light, every kappa",all(q["ok"] and q["minF"]>0 and q["vmax2"]<1 for q in G),"%d of %d"%(sum(q["ok"] for q in G),len(G)))
if R:
    ck("join at the peak of the extra flux: clock speed^2 >= 0 outside, horizon crossed, every case",all(q["Smin"]>=-1e-13 and q["rh_join_peak"]>0 for q in R),"min S %.3g"%min(q["Smin"] for q in R))
    ck("r_pk/r0 between 0.4^(1/3) = 0.7368 and 1",all(0.736<q["rpk_over_r0"]<1 for q in R),"%.4f to %.4f"%(min(q["rpk_over_r0"] for q in R),max(q["rpk_over_r0"] for q in R)))
# inverse construction: choose the lapse, A' = eps s (1 - s^2)^3 / r0, read the matter off. Any kappa, any mass up to Nariai (M = Lambda r0^3/3 exactly)
def density(a,r0,eps,N=4000):
    r=np.linspace(1e-4*r0,r0*(1-1e-6),N); s=r/r0; Ap=eps*s*(1-s*s)**3/r0
    y=np.zeros(N)+0.5
    lo=np.zeros(N); hi=np.ones(N)
    for _ in range(60):   # bisection on the constraint, monotone in y
        y=(lo+hi)/2; h=y*y*(1+2*r*Ap)-(1-L*r*r-2*a*a*r*r*w(Ap*y/a)); lo=np.where(h<0,y,lo); hi=np.where(h<0,hi,y)
    x=Ap*y/a; F=y*y; fl=r*r*a*x/(1+x); d=lambda q:np.gradient(q,r,edge_order=2)
    kr=(1-L*r*r-2*a*a*r*r*w(x)-d(r*F)-2*y*d(fl))/(2*r*r)     # K rho
    return kr[2:-2].min()/L,x.max(),(r*Ap).max(),F.min(),abs(y[-1]**2/(1-L*r0*r0)-1)
if not MUT:
    inv=[]
    for foot in NC:
        for k in kap:
            for mu in [1e-12,1e-6,1e-3,0.1,0.5,0.9,0.99]:
                a=k*NC[foot]
                # the mass M = mu M_N of the outside; r0 from M = Lambda r0^3/3
                r0=(3*mu*MN/L)**(1/3); g=lambda e:density(a,r0,e)[0]
                e=5.0
                while g(e)<=0.05: e/=1.3
                d=density(a,r0,e); inv.append(dict(foot=foot,kappa=k,mu=mu,eps=e,minKrho_over_Lambda=d[0],xmax=d[1],v2max=d[2],Fmin=d[3]))
    ck("inverse construction: for every kappa and every mass up to 0.99 Nariai a body of positive density with the law switched on",all(q["minKrho_over_Lambda"]>0 and q["xmax"]>0 and q["v2max"]<1 and q["Fmin"]>0 for q in inv),"%d cases, largest g/a0 from %.2g to %.2g"%(len(inv),min(q["xmax"] for q in inv),max(q["xmax"] for q in inv)))
    out["inverse"]=inv
# method B
if not MUT:
    dev=[]
    for k,mu in [(0.01,1e-6),(0.377,1e-3),(0.5,1e-9),(0.5,1e-3),(0.5,0.1),(10.0,0.1),(100.0,1e-3)]:
        a=k*NC["canonical"]; Mb=mu*MN; rN=(3*Mb/L)**(1/3); Rb=0.3*rN; s,ri,x0=held(a,Mb,Rb); r0=float(s.t_events[0][0])
        b=methodB(a,Mb,Rb,ri,x0,4000); d=max(abs(b[0]/r0-1),abs(b[1]/r0-1)); dev.append(d); print("B",k,mu,"A %.8g"%(r0/rN),"B between %.8g and %.8g"%(b[0]/rN,b[1]/rN))
    ck("method B finds the same balance radius within its step",max(dev)<6e-4,"worst %.2g"%max(dev)); out["B_dev"]=dev
json.dump(dict(rows=rows,**out),open("gap_solve_MUTATE.json" if MUT else "gap_solve.json","w"),indent=1)
print("FAILS",bad); sys.exit(1 if bad else 0)
