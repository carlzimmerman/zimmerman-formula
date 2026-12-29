"""WPD1: what each theory says about two stars far apart, derived from its own equation, with no wide pair read.
 A  the sum u_t^2 + k u_r^2 for any orbit shapes, on orbits integrated step by step (Newton's force and a boosted one)
 B  pull between two stars under the bare law g^2/(a0+g)=gN, as a field theory (QUMOND form: g = longitudinal part of nu(gN) gN),
    with and without the Galaxy's pull; full three-dimensional integral, checked on two limits known in closed form
 C  everything ordinary that the readings leave out
Information only; adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import numpy as np
from numpy.polynomial.legendre import leggauss
G=6.6743e-11; MS=1.98841e30; PC=3.0856776e16; AU=1.495978707e11; KAU=1e3*AU
A0=dict(can=9.3603e-11,alt=1.1312e-10); VG,RG=233e3,8.2e3*PC; GE=VG**2/RG
nu=lambda y:.5+np.sqrt(.25+1/y)
gn_of=lambda g,a0:g*g/(a0+g)
rng=np.random.default_rng(1)
# ---------- A
def partA(b):
    """each orbit is stepped evenly in the angle tau, dt = r sqrt(a) dtau, and every look is weighted with r, so that looks count by time"""
    out=[]; n=30000; f=lambda r:(1+b*(r*r/4)/(1+r*r/4))/r**2
    for sh in ('round','even','thermal'):
        a=np.exp(rng.uniform(np.log(.03),np.log(40),n)); e={'round':np.sqrt(rng.random(n))*.3,'even':rng.random(n)*.98,'thermal':np.sqrt(rng.random(n)*.96)}[sh]
        x=np.zeros((n,2));v=np.zeros((n,2)); x[:,0]=a*(1+e); v[:,1]=np.sqrt((1-e)/(1+e)/a*f(a)*a*a); sa=np.sqrt(a)[:,None]; r=lambda x:np.sqrt((x*x).sum(1))[:,None]
        D=lambda x,v:(lambda R:(R*sa*v,-R*sa*x*f(R)/R))(r(x)); h=.045*rng.uniform(.6,1.2,n)[:,None]; N=2800;   # own step each, so that phases are not shared
        num=np.zeros(5); den=np.zeros(5)
        pick=set(rng.choice(np.arange(200,N),110,replace=False))
        for k in range(N):
            k1=D(x,v);k2=D(x+h/2*k1[0],v+h/2*k1[1]);k3=D(x+h/2*k2[0],v+h/2*k2[1]);k4=D(x+h*k3[0],v+h*k3[1])
            x=x+h/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); v=v+h/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
            if k in pick:
                u=rng.normal(size=(n,3)); u/=np.linalg.norm(u,axis=1)[:,None]; w=rng.normal(size=u.shape); w-=u*(u*w).sum(1)[:,None]; w/=np.linalg.norm(w,axis=1)[:,None]
                X=x[:,:1]*u+x[:,1:]*w; V=v[:,:1]*u+v[:,1:]*w; s=np.hypot(X[:,0],X[:,1]); R=r(x)[:,0]; ur=(X[:,0]*V[:,0]+X[:,1]*V[:,1])/s; ut=(X[:,0]*V[:,1]-X[:,1]*V[:,0])/s; W=R/a
                for i,s0 in enumerate((.5,1.,2.,4.,8.)):
                    q=np.log(s/s0)/.35; B=np.exp(-q*q/2)*W; num[i]+=(B*(1-q/.35)*ur**2+B*ut**2).sum(); den[i]+=(B*s*s*f(R)/R).sum()
        print("  boost %.2f %-8s"%(b,sh),np.round(num/den,3),flush=True)
def partA0():
    print("A. time average of d/dt[G(s) s.u] = 0: left side over right side in five windows of s (1 = exact), no shape told"); partA(0.)
def partA1(): partA(.35)
# ---------- B
xr,wr=leggauss(24)
def angles(nt=48,np_=48):
    c,w=leggauss(nt); p=(np.arange(np_)+.5)*2*np.pi/np_; C,Ph=np.meshgrid(c,p,indexing='ij'); s=np.sqrt(1-C*C)
    return np.stack([s*np.cos(Ph),s*np.sin(Ph),C],-1).reshape(-1,3),(w[:,None]*np.ones(np_)*2*np.pi/np_).ravel()
def pull(m1,m2,d,a0,ge,ang=0.,nt=64,nph=32,rmax=4e3,nr=360):
    """extra (phantom) acceleration of star 1 from  g_ph = longitudinal part of P=(nu-1)gN, by shells around star 1; star 2 at distance d along z; Galaxy's pull ge (true) at angle ang. units SI"""
    n,w=angles(nt,nph); gne=gn_of(ge,a0) if ge else 0.; E=gne*np.array([np.sin(ang),0,np.cos(ang)])
    Pe=(nu(gne/a0)-1)*E if ge else np.zeros(3)
    x2=np.array([0,0,d]); lr=np.linspace(np.log(1e-3),np.log(rmax),nr); h=lr[1]-lr[0]; tot=np.zeros(3)
    for l in lr:
        r=d*np.exp(l); X=r*n; D=X-x2; dd=np.linalg.norm(D,axis=1)
        g=-G*m1*n/r**2-G*m2*D/np.maximum(dd,1e-6*d)[:,None]**3+E; gm=np.linalg.norm(g,axis=1)
        P=(nu(gm/a0)-1)[:,None]*g-Pe
        tot+=((P-3*n*(n*P).sum(1)[:,None])*w[:,None]).sum(0)*h      # div g = div P, by parts: g_L = P/3 + 1/(4 pi) int (P - 3 n n.P)/r^3; the local term is a0 r-hat, zero over a shell
    return tot/(4*np.pi)
def boost(M,q,d,a0,ge,ang=0.,**k):
    """relative pull along the pair over Newton's, G(m1+m2)/d^2; both stars, uniform part drops out"""
    m1=M/(1+q); m2=M-m1; a1=pull(m1,m2,d,a0,ge,ang,**k)
    a2=a1 if q==1 and ge==0 else None
    if a2 is None:
        b=pull(m2,m1,d,a0,ge,np.pi-ang,**k); a2z=b[2]        # star 2 looks along -z: mirror
    else: a2z=a1[2]
    return 1+(a1[2]+a2z)/(G*M/d**2)
def partB():
    print("\nB. pull between two stars under the bare law over Newton's")
    sgn=[]
    a0=A0['can']; M=1.5*MS
    # check 1: deep limit without outside pull, Milgrom's two-body force: 2/3 sqrt(G a0) [M^1.5-m1^1.5-m2^1.5]/d
    for q in (1.,.3):
        d=np.sqrt(G*M/a0)*300; m1=M/(1+q); m2=M-m1; F=2/3*np.sqrt(G*a0)*(M**1.5-m1**1.5-m2**1.5)/d; th=F*(1/m1+1/m2)/(G*M/d**2)
        print("  check 1, deep limit, mass ratio %.1f: integral %.2f, closed form %.2f"%(q,boost(M,q,d,a0,0.),th))
    # check 2: outside pull far above the pair's: nu_e(1+K sin^2/2 ...) -> 1/r potential nu_e(1+K/2 sin^2)
    y=gn_of(GE,a0)/a0; ne=nu(y); K=-(1/(y*y))/(2*np.sqrt(.25+1/y))/ne*y; d=np.sqrt(G*M/a0)*60
    for ang in (0.,np.pi/2):
        print("  check 2, Galaxy's pull wins, angle %2.0f: integral %.3f, closed form %.3f"%(np.degrees(ang),boost(M,1.,d,a0,GE,ang,rmax=3e2),ne*(1+K/2*np.sin(ang)**2)))
    print("  Galaxy's pull %.3e m/s2"%GE)
    for f,a0 in A0.items():
        y=gn_of(GE,a0)/a0; ne=nu(y); K=-(1/(y*y))/(2*np.sqrt(.25+1/y))/ne*y; far=ne*(1+K/3)
        print("  %s: y_e %.3f nu_e %.3f K %.3f; far limit, all angles: pull x %.3f, speed x %.3f"%(f,y,ne,K,far,np.sqrt(far)))
        for gN in (30.,10.,3.,1.,.3,.1,.06):
            d=np.sqrt(G*M/a0/gN); c,w=leggauss(4); c=(c+1)/2; w=w/2
            withG=sum(wi*boost(M,1.,d,a0,GE,np.arccos(ci),rmax=1e3) for ci,wi in zip(c,w)); no=boost(M,1.,d,a0,0.); no3=boost(M,.3,d,a0,0.)
            sg=np.sqrt; reg=dict(can=(.1614,1.4647),alt=(.1917,1.1513))   # the form used in all readings (WBM8)
            print("   gN/a0 %.2f, %5.1f kAU: speed x %.3f with the Galaxy's pull | %.3f without it (mass ratio 0.3: %.3f; one light star: %.3f) | form used in our readings %.3f"%(gN,d/KAU,sg(withG),sg(no),sg(no3),sg(nu(gN)),1+reg[f][0]*reg[f][1]/(reg[f][1]+gN)),flush=True)
# ---------- C
def partC():
    print("\nC. ordinary effects; M = 1.5 Msun, typical true distance r = 1.27 s (mean of r/s weighting by 4/pi)")
    M=1.5; g=4.30091e-3; rho=.1; print("  share of the law's boost per 1 per cent in pull: %.3f / %.3f (far limit)"%tuple(.01/(b-1) for b in FAR.values()))
    for s in (5,20,30,45,60):
        r=1.273*s*KAU/PC; tide=4*np.pi/3*rho*r**3/M; v=np.sqrt(g*M/r); P=2*np.pi*r/v*.9778
        rJ=(g*M/(4*15.3e-3*(15.3e-3+11.9e-3)))**(1/3.)
        sig=30.; D=16*np.sqrt(2*np.pi)*g*g*.4*.04*np.log(1+r*sig**2/(g*.8))/sig   # both stars kicked, Chandrasekhar's slow limit; stars .04 Msun/pc3 of .4 Msun
        tion=v*v/D*.9778/1e3
        cold=4*np.pi/3*.01*r**3/M
        print("  s %2d kAU: orbit %5.1f Myr, r/r_J %.2f, Galaxy's mean tide adds %.2f %% to v^2, cold dark energy inside %.3f %%, passing stars undo it in about %.0f Gyr"%(s,P,r/rJ,100*tide,100*cold,tion))
    print("  light-speed corrections v^2/c^2 about %.0e; mass lost by the stars per orbit under 1e-6"%(.2/3e5)**2)
FAR={}
for f,a0 in A0.items():
    y=gn_of(GE,a0)/a0; ne=nu(y); K=-(1/(y*y))/(2*np.sqrt(.25+1/y))/ne*y; FAR[f]=ne*(1+K/3)
if __name__=="__main__":
    import sys
    for p in sys.argv[1:]: globals()['part'+p]()
