"""Own check for HEQ2, written before RESULT.md, HEQ2.lean and the numbers were opened. Units G = 1."""
import numpy as np
print("1. pull at rest, in a0: g_b(g,f) = g - g/(f(f+g)); law g^2/(1+g); least pull (1-f^2)/f")
for f in (1,.999,.99,.9,.5):
    print(f, "least pull %.4f"%((1-f*f)/f), ["%.4g/%.4g"%(g-g/(f*(f+g)), g*g/(1+g)) for g in (.01,.1,1.,10.)])
print("2. growth 1100 -> 1, z=1100..0 matter age, ordinary part 1/6.41")
e=1/6.41
def grow(f,eb,db0,z1=1100.,z2=0.,n=20000):
    y=np.array([1.,1. if db0 is None else db0,1.,0.]) # dc, db, dc', db' (x=ln a)
    if db0 is None: y[3]=1.
    h=np.log((1+z1)/(1+z2))/n
    F=lambda y:np.array([y[2],y[3],-.5*y[2]+1.5*(eb*y[1]+(1-eb)*(1-f*f)*y[0]),-.5*y[3]+1.5*(eb*y[1]+(1-eb)*y[0])])
    for _ in range(n):
        a=F(y);b=F(y+h/2*a);c=F(y+h/2*b);d=F(y+h*c);y=y+h/6*(a+2*b+2*c+d)
    return y
for f in (0,.5,.9,.99,1):
    M=1.5*np.array([[(1-e)*(1-f*f),e],[1-e,e]]); m=max(np.linalg.eigvals(M).real)
    s=-.25+np.sqrt(.0625+m); s0=-.25+np.sqrt(.0625+1.5*(1-f*f))
    y=grow(f,e,0.); y2=grow(f,e,0.,1099.,0.)
    print(f,"power of a: with ordinary %.3f, cold alone %.3f (p=%.3f);"%(s,s0,2*s0/3),
      "times: 1100^s %.0f, cold alone %.0f; ordinary smooth at start: cold %.0f ordinary %.0f; to z=1: %s"%(1100**s,1100**s0,y[0],y[1],np.round(grow(f,e,0.,1100.,1.)[:2],1)))
print("3a. charge mode: p^2+p/3+(2/3)w=0, w=1-e or 1 ->", [np.roots([1,1/3,2/3*w]) for w in (1,1-e)])
print("3b. round shells, collapse from rest-ish; share inside radii holding 10,30,60 % of the mass")
def run(kind,a0,seed=1,N=3000,T=12.,dt=.002,hot=0.,qB=1.):
    r_=np.random.default_rng(seed); u=(np.arange(N)+.5)/N
    if kind=="even": rp=u**(1/3); rm=u**(1/3)
    if kind=="shift": rp=.9*u**(1/3); rm=u**(1/3)*1.03
    if kind=="core+": rp=(.5*u)**(1/3); rm=(.5+.5*u)**(1/3)
    r=np.r_[rp,rm]; mB=1/qB; q=np.r_[np.ones(N),-np.ones(N)]/(2*N); m=np.r_[np.ones(N),mB*np.ones(N)]/(2*N)
    cm=np.r_[np.ones(N),-qB*np.ones(N)]
    s=np.r_[.12*np.ones(N),(hot if hot else .12)*np.ones(N)]
    v=s*r_.normal(size=2*N); L=r*s*np.hypot(r_.normal(size=2*N),r_.normal(size=2*N)); ep=.02
    def acc(r):
        o=np.argsort(r); M=np.empty(2*N);Q=np.empty(2*N)
        M[o]=np.cumsum(m[o])-m[o]/2; Q[o]=np.cumsum(q[o])-q[o]/2
        r2=r*r+ep*ep; n=Q/r2; nn=np.clip(np.abs(n)/a0,0,.95); X=n/(1-nn)
        return -M/r2+cm*X+L*L/(r*r2)
    out=[];a=acc(r);k=0;t=0
    while t<T:
        v+=a*dt/2;r=r+v*dt;b=r<0;r[b]*=-1;v[b]*=-1;r=np.maximum(r,1e-4);a=acc(r);v+=a*dt/2;t+=dt;k+=1
        if k%50==0:
            o=np.argsort(r);C=np.cumsum(m[o]);Q=np.cumsum(q[o])/C;out.append([t]+[Q[np.searchsorted(C,x*C[-1])] for x in(.1,.3,.6)])
    o=np.array(out); 
    for lo,hi in((0,.5),(2,4),(8,12)):
        w=o[(o[:,0]>=lo)&(o[:,0]<=hi)][:,1:]; print("   t %g-%g mean"%(lo,hi),np.round(w.mean(0),3),"rms",np.round(np.sqrt((w**2).mean(0)),3),"max |.|",np.round(abs(w).max(0),3))
for a0 in (1e6,3.):
    for k in("even","shift","core+"): print(k,"a0",a0); run(k,a0)
for h in(.4,.8): print("even, minus kind hot",h); run("even",1e6,hot=h)
print("minus kind 20 times lighter with 20 times the charge per mass, hot 2.0"); run("even",1e6,hot=2.,qB=20.,dt=.0005,T=12.)
