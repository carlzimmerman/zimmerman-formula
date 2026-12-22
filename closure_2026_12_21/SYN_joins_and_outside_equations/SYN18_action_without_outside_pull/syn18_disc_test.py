"""Known answers for syn18_disc.py: point mass, a ball against the 1D solver, grids twice as fine, ideal exponential discs. Writes syn18_disc_test.out"""
import sys,time; sys.dont_write_bytecode=True
from syn18_disc import *
from syn18_point import P_mat
from scipy.special import j1 as J1
O=open(HERE+"/syn18_disc_test.out","w"); BAD=0; T=time.time()
def P(*x): print(*x,flush=True); print(*x,file=O,flush=True)
def ck(ok,m):
    global BAD; P(("PASS " if ok else "FAIL ")+m); BAD+=not ok
def sphere_Q(gN,r,a_in=1e-3,rmax=60.,dl=.2,lmin=.02,lmax=400.,lcut=0.):
    """1D form Q for a round body: extra pull at r (gN callable)"""
    out=0
    for l in np.exp(np.arange(np.log(lmin),np.log(lmax)+dl,dl)):
        if l<lcut: continue
        s=np.concatenate([np.geomspace(1e-3,rmax,900),np.arange(rmax*1.02,rmax+13*l,.3*l)]) if l>.05*rmax else None
        o=np.zeros(len(r))
        for i,ri in enumerate(r):      # local grids
            q=np.arange(-40,41)*.3*l*.5+ri; q=q[q>0]; ss=np.arange(1e-3,1)*0; 
            v=np.array([ (P_mat([x],(p:=np.abs(x+np.arange(-40,41)*.15*l)+1e-9),np.where(x+np.arange(-40,41)*.15*l>0,.15*l,0.),l)@gN(p))[0] for x in q])
            o[i]=(P_mat([ri],q,np.full(len(q),.15*l),l)@(v*boost(abs(v))))[0]
        out=out+o*dl
    return out
R=np.array([.5,1,2,4.]); s0=.015
m=Matter([(lambda S:4*np.pi*np.exp(-S*S/2/s0**2)/(2*np.pi*s0**2),[.025,.05],.1,"gauss",s0,0)]); a=Pull(m,R,dl=.2,ngrp=1,step=.25,nz=60).pull([1.])[0]; ck(abs(a/law_extra(1/R**2)-1).max()<3e-3,f"small round blob gives the point-mass law: ratios {(a/law_extra(1/R**2)).round(4)}")
b=1.; rho=3/(4*np.pi*b**3)*4*np.pi; m=Matter([],(np.array([b]),np.array([rho]),0)); R=np.array([.3,.7,1.,1.5,3.])
class _:pass
m.parts=[(lambda S:0*S,[.5],1.,"gauss",.2,0)]; a=Pull(m,R,ngrp=1,dl=.2,lmin=.03,step=.25,nz=60).pull([1.])[0]; e=sphere_Q(lambda r:np.where(r<b,r/b**3,1/np.maximum(r,1e-9)**2),R,lmin=.03)
ck(abs(a/e-1).max()<5e-3,f"uniform ball, disc code against the 1D solver: ratios {(a/e).round(4)}; against the round relation {(a/law_extra(np.where(R<b,R/b**3,1/R**2))).round(3)}")
RR=np.array([.25,.5,.75,1,1.5,2,2.5,3,4,5,6,8,10.])
def newton(R,h,kind):
    k=np.linspace(1e-4,60,40000); mm=(np.arange(400)+.5)/400; zz=-h*np.log(1-mm) if kind=="exp" else h*np.arctanh(mm)
    f=np.array([np.exp(-q*zz).mean() for q in k]); w=f*k/(1+k*k)**1.5; return np.array([np.trapz(w*J1(k*r),k) for r in R])     # G M = 1
def disc(y0,kind="exp",h=.15,**kw):
    M=Matter([(lambda S:2*np.exp(-S),[1,2,4,8],14.,kind,h,0)]); return Pull(M,RR,ngrp=1,**kw)
P("ideal exponential discs, exponential height 0.15 Rd: log10 of speed over the round relation, form Q\n  R/Rd     "+" ".join(f"{r:6.2f}" for r in RR)); gN=newton(RR,.15,"exp"); D={f:disc(1,f=f) for f in (1,2)}; Df=disc(1,step=.25,nz=64,dl=.15); w=0
for y0 in (.03,.1,.3,1,3,10):
    for f in (1,2): e=D[f].pull([y0])[0]; P(f"  filter {f} y0={y0:5.2f} "+" ".join(f"{v:+.3f}" for v in np.log10((y0*gN+e)/law(y0*gN))/2))
    e1,e2=D[1].pull([y0])[0],Df.pull([y0])[0]; w=max(w,abs(e1/e2-1)[1:].max())
ck(w<.01,f"finer grids in all directions move the extra pull by at most {w:.1e} from half a length on (line 0.01)")
P(f"{'ALL PASS' if not BAD else str(BAD)+' FAIL'}  ({time.time()-T:.0f} s)"); sys.exit(BAD>0)
