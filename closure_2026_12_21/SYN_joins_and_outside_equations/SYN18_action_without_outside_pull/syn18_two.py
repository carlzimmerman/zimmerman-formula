"""SYN18 R2 and R3: two bodies in form Q. Is a body's inside blind to a host's pull (R2), and does a body fall as it should (R3)?  python3 -B syn18_two.py [MUTATE]
Units G = a0 = 1. Bodies are gaussian balls, so P_l g_N is known in closed form; one integral over space per size l. Body m at the origin, host M on the z axis at D. Information only."""
import os,sys,numpy as np
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v,"1")
sys.dont_write_bytecode=True
from syn18_disc import boost,rker,law,law_extra,NF
MUT="MUTATE" in sys.argv; HERE=os.path.dirname(os.path.abspath(__file__)); N=NF[1]
def band(R,z,l,bod,uni=0.):
    """grad of the potential at size l (outward), components R,z; bod: list of (mass, z position, softening)"""
    a=b=0
    for M,zz,e in bod: q2=l*l+e*e; c=4*np.pi*N*l*l*M*(2*np.pi*q2)**-1.5*np.exp(-(R*R+(z-zz)**2)/2/q2)/q2; a=a+c*R; b=b+c*(z-zz)
    return a,b-uni
def sizes(e,far,dl): return np.exp(np.arange(np.log(.15*e),np.log(far)+dl,dl))
def extra(bod,R0,z0,eps,uni=0.,dl=.15,h=.12,lo=None,far=None):
    """extra acceleration (R,z) at (R0,z0), averaged over a gaussian ball of width eps"""
    out=np.zeros(2); far=far or 200*max([abs(b[1]) for b in bod]+[R0,abs(z0)]+[b[2] for b in bod]); lo=lo or min([b[2] for b in bod])
    for l in sizes(lo,far,dl):
        p2=l*l+eps*eps; p=p2**.5; n=int(6.6/h); S=(np.floor(R0/(h*p))+np.arange(-n,n+1)+.5)*h*p; S=S[S>0]; w=np.full(len(S),h*p); w=np.where(S<.6*h*p,w*11/12,w)*S; z=z0+(np.arange(-n,n)+.5)*h*p
        a,b=band(S[:,None],z[None],l,bod,uni); f=boost(np.hypot(a,b)); a,b=a*f,b*f; k0,k1,k2,k3=(q*w for q in rker(np.array(max(R0,1e-9*p)),S,p2)); d=z0-z; g=np.exp(-d*d/2/p2)/np.sqrt(2*np.pi)/p*h*p; c=-N*l*l*dl
        out-=c*np.array([k3@(a@g)+k1@(b@(-d*g/p2)),k2@(a@(-d*g/p2))+k0@(b@((d*d/p2-1)*g/p2))])
    return out
def mono(bod,r,uni=0.,dl=.15,h=.1,nth=64):
    """extra inward pull at distance r from the origin, averaged over all directions"""
    x,wx=np.polynomial.legendre.leggauss(nth); out=0
    for l in sizes(min(b[2] for b in bod),200*max([r]+[abs(b[1]) for b in bod]),dl):
        t=l*l; n=int(6.6/h); s=(np.floor(r/(h*l))+np.arange(-n,n+1)+.5)*h*l; s=s[s>0]; a,b=band(s[:,None]*np.sqrt(1-x*x),s[:,None]*x,l,bod,uni); f=boost(np.hypot(a,b)); v=((a*np.sqrt(1-x*x)+b*x)*f*wx).sum(1)/2
        u=r*s/t; e=np.exp(-(r-s)**2/2/t); q=np.exp(-2*np.minimum(u,300)); us=np.maximum(u,1e-3); i0=np.where(u<1e-3,1-u,(1-q)/2/us); i1=np.where(u<2e-2,u/3*(1-u+.6*u*u),(us*(1+q)-(1-q))/2/us**2)
        out+=dl*(N*t*4*np.pi*(2*np.pi*t)**-1.5*e*(2*r*s/t**2*i0-(r*r+s*s)/t**2*i1-i1/t)*s*s*h*l*v).sum()
    return out
def qumond(bod,r,nth=400):
    """the same average for the law that reads the pull at one point"""
    x,wx=np.polynomial.legendre.leggauss(nth); R,z=r*np.sqrt(1-x*x),r*x; a=b=0
    for M,zz,e in bod: d=np.sqrt(R*R+(z-zz)**2); a=a+M*R/d**3; b=b+M*(z-zz)/d**3
    g=np.hypot(a,b); f=law_extra(g)/g; return ((a*R+b*z)/r*f*wx).sum()/2
if __name__=="__main__":
    import time; T=time.time(); O=open(HERE+f"/syn18_two{'_MUTATE' if MUT else ''}.out","w"); BAD=0
    def P(*x): print(*x,flush=True); print(*x,file=O,flush=True)
    def ck(ok,m):
        global BAD; P(("PASS " if ok else "FAIL ")+m); BAD+=not ok
    r=1.; e=.05; b1=[(1.,0.,e)]; w=abs(mono(b1,r)/law_extra(1.)-1); q=-extra(b1,0.,r,1e-6)[1]/law_extra(1.); q2=-extra(b1,r,0.,1e-6)[0]/law_extra(1.); ck(max(w,abs(q-1),abs(q2-1))<5e-3,f"one body alone gives the law: average {1+w:.4f}, along the axis {q:.4f}, across it {q2:.4f}")
    P("\nR2. Change of the body's extra pull at r = 1 when a host is added (host's own field taken off), per cent. y = the body's own g_N/a0 at r, H = host's Newtonian pull over the body's there")
    P("     y     H   D/r | this law: average   along axis (away, toward)   across | with the host's own halo inside r left in | law read at one point: average"); worst=0; wo=0; wd=0
    for y in (.01,1.):
        for H in (.1,1.,10.):
            for D in (10.,30.,100.):
                bod=[(y,0.,e),(H*y*D*D,D,.05*D)]; u=H*y if MUT else 0.; ho=bod[1:]; a0=mono(bod[:1],r); ah=mono(ho,r); a1=mono(bod,r,u); c=100*(a1-ah-a0)/a0; raw=100*(a1-a0)/a0; qo=qumond(bod[:1],r); qc=100*(qumond(bod,r)-qumond(ho,r)-qo)/qo
                E=lambda B,R0,z0,uu=0.:extra(B,R0,z0,1e-6,uu,dl=.2,lo=.05); s=[]
                if D<100:
                    c0=E(bod,0.,1e-6,u)-E(ho,0.,1e-6); s=[100*(((E(bod,R0,z0,u)-E(ho,R0,z0)-c0)@np.array(nv))/-a0-1) for R0,z0,nv in ((0.,-r,(0,-1)),(0.,r,(0,1)),(r,0.,(1,0)))]; wd=max(wd,max(abs(np.array(s))))
                worst=max(worst,abs(c)); wo=max(wo,abs(qc)); P(f"  {y:5.2f} {H:5.1f} {D:5.0f} | {c:+8.3f}             "+("  ".join(f"{v:+7.2f}" for v in s) if s else "      -        -        -")+f"          | {raw:+8.2f}            | {qc:+8.1f}")
    ck(worst<=1 and wo>10,f"R2: largest change of the average {worst:.3f} per cent (line 1), the one-point law's {wo:.0f} per cent (must pass 10); largest in a single direction {wd:.1f} per cent")
    if not MUT:
        P("\nR3a. Force on m and on M at low pulls, over the two-body formula"); D=1.; ok=True
        for mr in (1.,.1,.01):
            M=1e-8; m=mr*M; ee=.02; bod=[(m,0.,ee),(M,D,ee)]; F=m*extra(bod,0.,0.,ee)[1]; Fb=M*extra(bod,0.,D,ee)[1]; ex=(2/3)*((M+m)**1.5-M**1.5-m**1.5)/D-0; nw=m*M/D**2; ok&=abs((F+nw)/ex-1)<.02 and abs(F+Fb)<1e-3*abs(F); P(f"   m/M = {mr:5.2f}: {(F+nw)/ex:.4f} on m, {(-Fb+nw)/ex:.4f} on M; sum over force {(F+Fb)/F:+.1e}")
        ck(ok,"R3a and R3c: within 2 per cent of the formula, and the two forces cancel to 1e-3")
        P("R3b. Fall of a light body in the host's pull, over the round law at the same distance"); ok=True
        for y in (.01,1.,10.):
            o=[]
            for mr in (1e-2,1e-4): m=mr*y; ee=.02; bod=[(m,0.,ee*(1 if mr>1e-3 else .2)),(y,D,ee)]; F=extra(bod,0.,0.,bod[0][2])[1]; o.append((F+y)/law(y))
            c=2/3*.1*law_extra(y)/law(y); ok&=abs(o[1]-1)<.02 and abs(o[0]+c-1)<.02; P(f"   g_N/a0 = {y:5.2f}: m/M = 0.01 {o[0]:.4f} (body's own back-reaction at low pulls would take off {c:.4f}); m/M = 0.0001 {o[1]:.4f}")
        ck(ok,"R3b: within 2 per cent of the test-body fall")
    P(f"{'ALL PASS' if not BAD else str(BAD)+' FAIL'} ({time.time()-T:.0f} s)"); sys.exit(BAD>0)
