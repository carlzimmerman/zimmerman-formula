"""ECS1 core: even slices (K = 0) through a round cloud of cold matter (Lemaitre-Tolman-Bondi, zero energy at infinity)
joined to the ordinary hole outside. Units G = c = M = 1.

  ds^2 = -dt^2 + R'^2 dr^2 + R^2 dOmega^2,  R^(3/2) = (3/2) sqrt(2 m) (ts(r) - t),  v = -dR/dt = sqrt(2 m/R)
  u = d_t, w = (1/R') d_r ; slice tangent e = sinh(psi) u + cosh(psi) w ; normal n = cosh(psi) u + sinh(psi) w
  K = div n.  With l = ln r and d = t - ts(0):
     dd/dl   = R_l tanh(psi)
     dpsi/dl = (v/2) m_l/m + (3/2) v R_l/R - 2 (R_l/R) tanh(psi) + K R_l/cosh(psi)
  outside:  n(R) = -C/R^2 (K = 0),  e(R)^2 = 1 - 2/R + C^2/R^4
  T = Schwarzschild time that the slice tends to far away.
MUT = 'matter' halves the two matter terms, MUT = 'curv' halves the curvature term (sabotage)."""
import numpy as np
from scipy.integrate import solve_ivp, quad
S2=np.sqrt(2.0); CC=3*np.sqrt(3.0)/4
MUT=None

class Cloud:
    def __init__(s,n,b,core=None):
        s.n=n; s.b=float(b); s.even=(n is None); s.core=core
        s.q0=1.0 if s.even else (n+3.0)/n
        if core: s.q0=1/(1-core[0]/(1+1/core[1]))
        s.ts0=(2/3)*s.b**1.5/S2/np.sqrt(s.q0)
    def shell(s,l):
        x=np.exp(l)/s.b
        if s.core:                                       # dense core in a nearly even cloud: m = q x^3 (1 - w), w = A s/(1 + s/B), s = x^3
            A,B=s.core; y=x**3; w=A*y/(1+y/B); wl=3*A*y/(1+y/B)**2; m=s.q0*y*(1-w)
            return m,3-wl/(1-w),s.ts0*np.expm1(-0.5*np.log1p(-w)),s.ts0*0.5*wl*(1-w)**-1.5
        if s.even: return x**3, 3.0, 0.0, 0.0
        u=3*x**s.n/(s.n+3); m=s.q0*x**3*(1-u)
        mlp=3-s.n*u/(1-u)
        dts=s.ts0*np.expm1(-0.5*np.log1p(-u))          # ts(r) - ts(0)
        tsl=s.ts0*0.5*s.n*u*(1-u)**-1.5                 # d ts / d ln r
        return m,mlp,dts,tsl
    def geo(s,l,d):
        m,mlp,dts,tsl=s.shell(l); D=dts-d
        if D<=0: return m,mlp,dts,tsl,D,np.nan,np.nan,np.nan
        R=(1.5*np.sqrt(2*m)*D)**(2/3); v=np.sqrt(2*m/R); Rl=R*mlp/3+v*tsl
        return m,mlp,dts,tsl,D,R,v,Rl

def rhs(l,y,cl,K=0.0):
    d,psi=y; m,mlp,dts,tsl,D,R,v,Rl=cl.geo(l,d)
    if not D>0: return [0.0,0.0]
    a,c=1.0,2.0
    if MUT=='matter': a=0.5
    if MUT=='curv': c=1.0
    th=np.tanh(psi)
    k=0.0 if K==0 else K*Rl/np.cosh(min(abs(psi),700.))
    return [Rl*th, a*(0.5*v*mlp+1.5*v*Rl/R)-c*(Rl/R)*th+k]

def run(cl,l0,d0,psi0,l1=None,K=0.0,rtol=1e-11,dense=False,stop_turn=False,method='DOP853'):
    l1=np.log(cl.b) if l1 is None else l1
    def sing(l,y,*_):                                    # relative distance to the singular moment of this shell
        m,mlp,dts,tsl,D,R,v,Rl=cl.geo(l,y[0]); return (D/max(abs(dts),abs(y[0]),1e-300) if D==D else -1.)-1e-9
    sing.terminal=True
    ev=[sing]
    return solve_ivp(rhs,(l0,l1),[d0,psi0],method=method,rtol=rtol,atol=[1e-300,1e-13],args=(cl,K),events=ev,dense_output=dense,max_step=0.5)

def outside(Rb,psib,tb,v=None):
    """C, e(R) at the surface, whether the slice gets out to infinity, T. A slice may shrink first outside the cloud (e(R) < 0), turn at the
    outer zero R+ of R^4 - 2R^3 + C^2 and then grow: it gets out if C < 3 sqrt(3)/4 and the surface lies outside R+."""
    v=np.sqrt(2/Rb) if v is None else v
    C=-Rb**2*(-v*np.cosh(psib)+np.sinh(psib)); eR=np.cosh(psib)-v*np.sinh(psib); Rp=None
    if abs(C)<CC:
        rr=np.roots([1,-2,0,0,C*C]); rr=rr[abs(rr.imag)<1e-7].real; Rp=rr.max() if len(rr) else 1.5
        if Rb<Rp*(1-1e-12): return C,eR,False,np.inf
    elif eR<=0: return C,eR,False,np.inf
    w=lambda R: np.sqrt(max(1-2/R+C*C/R**4,1e-300))
    R1=max(Rb,4.0)
    def dpg(R):
        vv=np.sqrt(2/R); return (vv*vv-C*C/R**4)/(w(R)*(vv*w(R)+C/R**2)) if C>0 else (vv*w(R)-C/R**2)/((1-2/R)*w(R))
    tpg=tb
    if Rp is not None and C>0:                           # R = R+ + x^2 takes the root out; w^2 R^4 = (R - R+) q(R)
        q=lambda R: R**3+(Rp-2)*R**2+(Rp-2)*Rp*R+(Rp-2)*Rp**2
        def piece(x,sg):                                 # dt/dx on the branch e(R) = sg w
            R=Rp+x*x; rq=np.sqrt(max(q(R),1e-300)); W=x*rq/R**2; vv=np.sqrt(2/R)
            return (vv*vv-C*C/R**4)/(vv*W+C/R**2)*2*R**2/rq if sg>0 else None
        def back(x):                                     # shrinking branch, walked outward: R falls from Rb to R+
            R=Rp+x*x; rq=np.sqrt(max(q(R),1e-300)); W=x*rq/R**2; vv=np.sqrt(2/R); return -(C/R**2+vv*W)/(1-vv*vv)*2*R**2/rq
        xs=lambda a,b:[a]+[c for c in (1e-5,1e-4,1e-3,1e-2,3e-2,.1,.3) if a<c<b]+[b]
        xb=np.sqrt(max(Rb-Rp,0.)); x1=np.sqrt(R1-Rp)
        if eR<0:
            if Rb>=2: return C,eR,False,np.inf
            tpg+=sum(quad(back,a,bb,limit=400,epsabs=1e-12,epsrel=1e-11)[0] for a,bb in zip(xs(0,xb)[:-1],xs(0,xb)[1:])); a0=0.
        else: a0=xb
        if R1>Rb or eR<0: tpg+=sum(quad(piece,a,bb,args=(1,),limit=400,epsabs=1e-12,epsrel=1e-11)[0] for a,bb in zip(xs(a0,x1)[:-1],xs(a0,x1)[1:]))
    elif R1>Rb:
        cuts=[Rb]+[c for c in (1.5-0.1,1.5-1e-2,1.5-1e-3,1.5-1e-4,1.5,1.5+1e-4,1.5+1e-3,1.5+1e-2,1.6,2.0) if Rb<c<R1]+[R1]
        for a,bb in zip(cuts[:-1],cuts[1:]): tpg+=quad(dpg,a,bb,limit=400,epsabs=1e-12,epsrel=1e-11)[0]
    G=2*np.sqrt(2*R1)+2*np.log((np.sqrt(R1)-S2)/(np.sqrt(R1)+S2))
    g=lambda y: C/((1-2*y)*np.sqrt(max(1-2*y+C*C*y**4,1e-300)))          # y = 1/R
    ys=abs(C)**-0.5 if C else 1.0; cut=[0.0]+[c for c in (.03*ys,.1*ys,.3*ys,ys,3*ys,10*ys,30*ys,100*ys,1e3*ys) if c<1/R1]+[1/R1]
    T=tpg-G-sum(quad(g,a,bb,limit=400,epsabs=1e-13,epsrel=1e-12)[0] for a,bb in zip(cut[:-1],cut[1:]))
    return C,eR,True,T

def finish(cl,sol):
    if sol.status==1 or not sol.success: return dict(ok=False,why='singular' if sol.status==1 else sol.message)
    l,d,psi=sol.t[-1],sol.y[0,-1],sol.y[1,-1]
    m,mlp,dts,tsl,D,R,v,Rl=cl.geo(l,d)
    C,eR,out,T=outside(R,psi,cl.ts0+d,v)
    return dict(ok=out,why='' if out else 'turns back',Rb=R,psib=psi,tb=cl.ts0+d,C=C,eR=eR,T=T)

def from_centre(cl,dc,lmin=None,**k):
    """slice with a smooth centre whose own time is ts(0) + dc, dc < 0"""
    l0=np.log(cl.b*1e-7) if lmin is None else lmin
    # start deep enough that the shell is well inside the smooth core
    while True:
        m,mlp,dts,tsl,D,R,v,Rl=cl.geo(l0,dc)
        if dts<1e-9*(-dc) and v<1e-5: break
        l0-=1.0
    return run(cl,l0,dc+0.5*R*v,v,**k)

# --- self-similar point (n = 3): ts - ts0 = eta m near p.  X = R/m, z = d/R
def z_of(X,eta): return eta/X-(S2/3)*np.sqrt(X)
def cone(X,eta):
    v=np.sqrt(2/X); z=z_of(X,eta); Rv=-(v/2)*z/(eta/X+(S2/6)*np.sqrt(X)); th=v+Rv/2
    return v,z,Rv,th
def cone_even(X,eta):                                    # zero when the cone d = z R is an even slice
    v,z,Rv,th=cone(X,eta); return z*(1-v*th)-th
def cone_light(X,eta):                                   # zero when the cone is an outgoing light ray
    v,z,Rv,th=cone(X,eta); return z*(1-v)-1
