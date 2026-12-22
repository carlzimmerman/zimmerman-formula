from rp_lib import *
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
out=open(HERE+"/rp_A.out","w")
def say(*a): print(*a,flush=True); print(*a,file=out,flush=True)
say("Test A. G=1, a0=1, ball width 0.2, start 10 apart, almost at rest radially (0.001 inward), sideways speed set for a pass near 0.2. Each body has its own force and its own path.")
def run(M,vt,noshift=0,T=60,dens=1.):
    P=Pair(([M[0]],[.2]),([M[1]],[.2]),1.,1.,1e-6,1e12,dens=dens,noshift=noshift); m=np.array(M,float); mt=m.sum()
    y0=np.array([-10*m[1]/mt,0,10*m[0]/mt,0, 1e-3*m[1]/mt,-vt*m[1]/mt,-1e-3*m[0]/mt,vt*m[0]/mt])
    def rhs(t,y):
        dv=y[2:4]-y[:2]; d=np.hypot(*dv); f,_=P.force(d); e=dv/d; return np.r_[y[4:],f[0]/m[0]*e,f[1]/m[1]*e]
    ev=lambda t,y:(y[2:4]-y[:2])@(y[6:8]-y[4:6]); ev.direction=-1; ev.terminal=True   # next farthest point
    s=solve_ivp(rhs,(0,T),y0,method="DOP853",rtol=1e-9,atol=1e-11,events=ev,first_step=1e-2); return P,s,m
def grade(M,vt,noshift=0):
    P,s,m=run(M,vt,noshift); y=s.y; dv=y[2:4]-y[:2]; d=np.hypot(*dv); FU=[P.force(x) for x in d]; f=np.array([a for a,_ in FU]); U=np.array([b for _,b in FU])
    KE=.5*m[0]*(y[4]**2+y[5]**2)+.5*m[1]*(y[6]**2+y[7]**2); E=KE+U; J=m[0]*(y[0]*y[5]-y[1]*y[4])+m[1]*(y[2]*y[7]-y[3]*y[6])
    p=np.hypot(m[0]*y[4]+m[1]*y[6],m[0]*y[5]+m[1]*y[7])
    say(f"masses {M}{' SHIFT TERM LEFT OUT' if noshift else ''}: closest {d.min():.3f}, ends t {s.t[-1]:.2f} at {d[-1]:.3f}; largest force {abs(f).max():.3f}; |sum of forces|/largest {abs(f.sum(1)).max()/abs(f).max():.1e}; energy error/largest kinetic {abs(E-E[0]).max()/KE.max():.1e}; ang. mom. {abs(J/J[0]-1).max():.1e}; momentum left/{'{'}m1 v1{'}'} {p.max()/(m[1]*np.hypot(y[6],y[7]).max()):.1e}")
    return P,d.min()
def jumps(P,lo,name):
    # every place where a peak is born or dies lies between: look at finer and finer steps, near the places of largest change
    dc=brentq(lambda d:(P.nodes(d),P.sst.value>0)[1]-.5,.25,1.5,xtol=1e-10); r=[]
    for h in (1e-2,1e-3,1e-4):
        q=[]
        for c in (dc,lo,.6,1.,3.,9.9): x=c+h*np.arange(-6,7); x=x[x>=lo]; F=np.array([P.force(a)[0] for a in x]); q.append(abs(np.diff(F,axis=0)).max())
        x=np.arange(lo,10,h)if h==1e-2 else None
        if x is not None: F=np.array([P.force(a)[0] for a in x]); q.append(abs(np.diff(F,axis=0)).max())
        r.append(max(q))
    say(f"   {name}: second peak exists only beyond {dc:.6f}; largest change of force between neighbours at steps 1e-2 1e-3 1e-4: "+" ".join(f"{a:.2e}" for a in r)+f"; power of the step {np.log(r[0]/r[2])/np.log(100):.3f} (needs 0.3)")
for M,g in (((1.,.5),.04),((1.,.1),.04)):
    v=brentq(lambda v:(lambda s:np.hypot(*(s[1].y[2:4]-s[1].y[:2])).min()-.2)(run(M,v,dens=.5)),.01,.12,xtol=5e-4)
    say(f"sideways speed {v:.4f}"); P,lo=grade(M,v); jumps(P,.2,str(M)); grade(M,v,1)
