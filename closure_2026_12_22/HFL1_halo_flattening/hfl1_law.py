"""HFL1: shape of the pull made by a flattened galaxy. Units: G M = 1, a0 = 1, so lengths are in r_M = sqrt(GM/a0) and surface densities in a0/G.
Laws: A = non-linear (AQUAL) field, Q = quasi-linear, R = round reading (only the visible mass itself is flattened)."""
import os,sys
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np,scipy.sparse.linalg as sl
from scipy.special import gammaincinv,gamma
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"../../closure_2026_12_21/SHO_shutoff_swing/SHO23_disc_field_kappa"))
import sho23_solver as S23
G=S23.G; MUT=os.environ.get("HFL1_MUTATE","")
def nu(y): return .5+np.sqrt(.25+1/np.maximum(y,1e-300)) if MUT!="flatnu" else np.full_like(y,3.)
def mu(x): return x/(1+x)
def deproject(I,ms):
    """spherical (or spheroidal, edge-on) density from a surface profile I(R): rho(m) = -(1/pi) Int_0^inf I'(m cosh u) du"""
    u=np.concatenate([np.linspace(0,2,400),np.linspace(2,16,700)[1:]]); lR=np.linspace(np.log(ms[0])-.1,np.log(ms[-1])+17,60001); R=np.exp(lR); d=np.gradient(I(R),lR)/R; o=np.empty_like(ms)
    for i,m in enumerate(ms): x=np.log(m)+np.log(np.cosh(u)); o[i]=np.trapz(-np.interp(x,lR,d),u)/np.pi
    return np.maximum(o,1e-300)
def sersic(n): b=gammaincinv(2*n,.5); return lambda R:np.exp(-b*np.maximum(R,1e-300)**(1/n))
class Body:
    """list of (mass share, half-light radius, axis ratio, surface profile); every part is a spheroid flattened along the axis"""
    def __init__(s,parts,outer=None):
        s.parts=[]; s.outer=outer
        for w,re,q,I in parts:
            m=np.geomspace(1e-5,3e3,700); r=deproject(I,m); M=4*np.pi*np.trapz(r*m**3,np.log(m)); s.parts.append((w/M/q/re**3,re,q,np.log(m),np.log(r)))
        s.re=min(p[1] for p in s.parts)
    def rho(s,R,z):
        o=0.
        for k,re,q,lm,lr in s.parts: o=o+k*np.exp(np.interp(.5*np.log(R**2+(z/q)**2)-np.log(re),lm,lr))
        return o
class Shape:
    def __init__(s,body,nr=440,nt=64,rmax=2e4,ye=0.,laws="AQR",tol=1e-7):
        g=S23.Grid(1e-3*body.re,rmax,nr,nt); s.g=g; M=g.mass(body.rho)/G; mc=(np.cos(g.tf[:-1])+np.cos(g.tf[1:]))/2; s.P=[np.ones(nt),(3*mc**2-1)/2-0*mc,(35*mc**4-30*mc**2+3)/8]
        # averages of P2, P4 over each angular cell (exact)
        a,b=np.cos(g.tf[1:]),np.cos(g.tf[:-1]); s.P[1]=((b**3-a**3)-(b-a))/2/(b-a); F=lambda c:(7*c**5-10*c**3+3*c)/8; s.P[2]=(F(b)-F(a))/(b-a)
        if body.outer:                                   # flattening of the outer light scaled by body.outer[1] beyond body.outer[0] half-light radii
            m0=M.sum(1,keepdims=True)*g.dc/g.dc.sum(); w=np.clip(np.log(g.rc/(.5*body.outer[0]*body.re))/np.log(4),0,1)[:,None]; M=m0+(M-m0)*(1+(body.outer[1]-1)*w)
        s.M=M; s.V=2*np.pi*(g.rf[1:]**3-g.rf[:-1]**3)/3; s.b=s.multi(M*G); s.phi={}; s.eff={"R":None}
        PN=g.newton(M); s.PN=PN
        if "Q" in laws: x,y=g.grads(PN); s.eff["Q"]=s.multi((g.op(nu(np.hypot(x,ye)),nu(np.hypot(y,ye)))@PN.ravel()).reshape(nr,nt)/(4*np.pi)); 
        if "A" in laws:
            xe=(ye+np.sqrt(ye**2+4*ye))/2 if ye else 0.; b=4*np.pi*G*M.ravel(); nb=np.linalg.norm(b); x,y=g.grads(PN); P=PN*1.; f=1/(1+0*x)
            # start from the round answer of the same mass
            m=np.cumsum(M.sum(1))*2*G; gn=m/g.rf[1:]**2; gt=gn*nu(gn); P=-np.cumsum((gt*g.rf[1:]*g.dx)[::-1])[::-1][:,None]*np.ones((1,nt)); P=P-0
            P=P+(0.)
            I=g.op(np.ones((nr,nt)),np.ones((nr,nt-1)))
            for it in range(200):
                x,y=g.grads(P); A=g.op(mu(np.maximum(np.hypot(x,xe),1e-14)),mu(np.maximum(np.hypot(y,xe),1e-14))); res=np.linalg.norm(A@P.ravel()-b)/nb
                if res<tol: break
                P=P+.7*(sl.spsolve(A,b).reshape(nr,nt)-P)
            s.res,s.it=res,it; s.PA=P; s.eff["A"]=s.multi((I@P.ravel()).reshape(nr,nt)/(4*np.pi))
        s.eff["R"]=[s.b[0],s.b[1],s.b[2]]
    def multi(s,GM): return [(4*l+1)*(GM*s.P[l]).sum(1)/s.V for l in range(3)]      # GM: G times mass per cell (upper half); density multipoles l = 0, 2, 4
    def project(s,law,R):
        """surface densities S0(R), S2(R) for a view along the plane; S2 > 0 along the galaxy's long axis"""
        r0,r2,r4=s.eff[law]; a,b=s.g.rf[:-1],s.g.rf[1:]; rc=np.sqrt((a**2+a*b+b**2)/3); o0=np.empty(len(R)); o2=np.empty(len(R)); sg=-1. if MUT=="sign" else 1.
        for i,x in enumerate(R):
            w=2*(np.sqrt(np.maximum(b**2-x**2,0))-np.sqrt(np.maximum(a**2-x**2,0))); t=np.minimum(x**2/np.maximum(rc,x)**2,1); o0[i]=(w*(r0+r2*(.75*t-.5)+r4*(35*.375*t**2-15*t+3)/8)).sum(); o2[i]=sg*(w*(-.75*t*r2+(-17.5*t**2+15*t)/8*r4)).sum()
        return o0,o2
def A_of(R,S2):
    L=np.log(R); w=S2*R**4; I=np.concatenate([[0],np.cumsum(.5*(w[1:]+w[:-1])*np.diff(L))])
    if MUT=="noinner": I=I*0
    return -S2+6*I/R**4
RG=np.geomspace(1e-3,1e3,601)
def table(sh,laws="AQR"):
    o={}
    for k in laws:
        R=RG[(RG>3*sh.g.rf[0])&(RG<.1*sh.g.rf[-1])]; s0,s2=sh.project(k,R); m=np.concatenate([[0],np.cumsum(.5*((s0*R**2)[1:]+(s0*R**2)[:-1])*np.diff(np.log(R)))])+s0[0]*R[0]**2/2; o[k]=(R,A_of(R,s2),2*m/R**2-s0,s0,s2)
    return o
if __name__=="__main__":
    import time
    bad=[]; say=lambda n,ok,t:(bad.append(n) if not ok else None,print(("PASS " if ok else "FAIL ")+n+" "+t))
    t0=time.time(); b=Body([(1,.4,.7,sersic(4))]); sh=Shape(b); T=table(sh); print("one solve",round(time.time()-t0,1),"s; residual",sh.res,"steps",sh.it,"mass",2*sh.M.sum()*G)
    # K2 round body
    r=table(Shape(Body([(1,.4,1.,sersic(4))]))); w=(T["A"][0]>3)&(T["A"][0]<60); say("K2 round body",max(abs(r[k][1][w]).max()/abs(T[k][2][w]).max() for k in "AQ")<1e-4,"largest A / DeltaSigma %.1e"%max((abs(r[k][1][w])/abs(r[k][2][w])).max() for k in "AQ"))
    # K5 own quadrupole
    b5=Body([(1,.05,.6,sersic(2))]); s5=Shape(b5,rmax=2e5); g=s5.g; Q=(s5.M*G*s5.P[1]*g.rc[:,None]**2).sum()*2; i=np.argmin(abs(g.rc-20)); P2=(s5.PN*g.dc*s5.P[1]).sum(1)*5; Qf=-P2[i]*g.rc[i]**3; n=2; bb=gammaincinv(4,.5); an=gamma(8)/gamma(4)/bb**4*.05**2*1.5*(.6**2-1)/3; say("K5 own quadrupole",abs(Qf/an-1)<.01 and abs(Q/an-1)<.01,"from the field %.4e, summed %.4e, exact %.4e"%(Qf,Q,an))
    # K4 far field
    c=(g.rc>60)&(g.rc<600); q=s5.eff["Q"]; rat=(q[1]/q[0])[c]*g.rc[c]**2/an; q=s5.eff["A"]; sl_=np.polyfit(np.log(g.rc[c]),np.log(abs(q[1]/q[0])[c]),1)[0]; say("K4 far field",abs(np.median(rat)/4.5-1)<.03 and abs(sl_/3**.5+1)<.03,"quasi-linear height %.3f (4.5), non-linear slope %.3f (%.3f)"%(np.median(rat),sl_,-3**.5))
    # K3 elliptical NFW through the same projection
    import hfl1_template as TP
    qh=.9; gg=sh.g; rho=lambda R,z:(lambda m:1/m/(1+m)**2)(np.sqrt(R**2+(z/qh)**2)); keep=sh.eff; M=gg.mass(rho); sh.eff=dict(H=sh.multi(M)); R=np.geomspace(.002,60,900); s0,s2=sh.project("H",R); eh=(1-qh)/(1+qh); x=R/np.sqrt(qh); A=A_of(R,s2); T_=4*np.interp(np.log(x),TP._L,TP._T); S0=np.interp(np.log(x),TP._L,TP._S); k=np.median((s0/S0)[(R>.1)&(R<5)]); w=(R>.3)&(R<8); f=(A[w]*T_[w]*k).sum()/((T_[w]*k)**2).sum()/eh; say("K3 elliptical NFW",abs(f-1)<.01,"returns %.4f of its input"%f); sh.eff=keep
    # K6 grid
    s6=table(Shape(b,nr=880,nt=128)); w=(T["A"][0]>3)&(T["A"][0]<30); d=max(abs(np.interp(np.log(T[k][0][w]),np.log(s6[k][0]),s6[k][1])/T[k][1][w]-1).max() for k in "AQ"); say("K6 grid doubled",d<.03,"largest change %.4f"%d)
    print("all checks",("PASS" if not bad else "FAIL: "+", ".join(bad)))
