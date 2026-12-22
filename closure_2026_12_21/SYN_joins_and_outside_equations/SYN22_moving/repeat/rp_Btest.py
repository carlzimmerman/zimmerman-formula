from rp_Blib import *
import time
BL.setlf.argtypes=[d_]*3; BL.setlf(2.,4.,6.)   # sizes per grid level as in the runs
out=open(HERE+"/rp_Btest.out","w")
def say(*a): print(*a,flush=True); print(*a,file=out,flush=True)
rng=np.random.default_rng(3); g=Grid(n=(81,81,41)); say("sizes",g.ns)
# 1 known law of one body: a ball of width 0.5 kpc, 1e9 Msun, against the round-body program (rp_lib)
u=rng.normal(size=(100000,3)); u=np.r_[u,-u]*.5+[.03,.05,.02]; m=np.full(len(u),1/len(u)); g.field(u,m)
P=Pair(([1.],[.5]),([1e-9],[.5]),GN,A0C,.18**2,1e6)
r=np.array([.3,.5,1,2,3,4,5.]); 
for nm,ax in (("x",[1,0,0]),("diagonal",[.7071068,.7071068,0])):
    x=r[:,None]*np.array(ax)+[.03,.05,.02]; aN,_=g.at(x,1); aE,_=g.at(x,2); say(f"one ball, pull along {nm}: Newton grid/exact",(-(aN@ax)/P.gN(0,r)).round(4),"extra grid/exact",(-(aE@ax)/(P.one(0,r)-P.gN(0,r))).round(4))
# 2 two balls against the two-body program: total force on each
def two(d,q=.5):
    n=40000; a=rng.normal(size=(n,3))*.4; a=np.r_[a,-a]; x=np.r_[a-[d/2,0,0],a+[d/2,0,0]]+.01; m=np.r_[np.full(2*n,1/2/n),np.full(2*n,q/2/n)]; g.field(x,m); aN,_=g.at(x,1); aE,_=g.at(x,2); k=2*n
    P=Pair(([1.],[.4]),([q],[.4]),GN,A0C,.18**2,1e6); f,_=P.force(d); fN=P.newton(d)[0]; FE=[(m[:k]*aE[:k,0]).sum(),(m[k:]*aE[k:,0]).sum()]; FN=(m[:k]*aN[:k,0]).sum()
    say(f"two balls {d} kpc apart: Newton {FN:.2f} exact {fN:.2f}; extra on each {FE[0]:.2f} {FE[1]:.2f}, exact {f[0]-fN:.2f}")
for d in (3.,1.6,1.): two(d)
# 3 full variation against differences of U: a lumpy, noisy disc, a random push of every particle and of one part
n=20000; R=np.minimum(rng.gamma(2,.6,n),4.5); t=rng.uniform(0,2*np.pi,n); x=np.c_[R*np.cos(t),R*np.sin(t),.2*rng.normal(size=n)]; x[:3000]=x[:3000]*.12+[2,1,0]; x[3000:5000]=x[3000:5000]*.12+[-1,-2,.1]; m=np.full(n,1/n)
for eps in (.02,.002):
    g=Grid(n=(81,81,41),eps=eps); g.field(x,m); aN,_=g.at(x,1); aE,_=g.at(x,2); say(f"eps {eps}: peaks at each size",g.counts().tolist(),"left out",g.out)
    for nm,v in (("random push of all",rng.normal(size=x.shape)),("one lump moves",np.r_[np.ones((3000,3))*[1,.5,.2],np.zeros((n-3000,3))]),("smooth swirl and stretch",np.c_[-x[:,1]+.5*x[:,0],x[:,0],x[:,2]])):
        U=[]
        for h in (1e-3,-1e-3): y=x+h*v; g.field(y,m); U.append((g.UN,g.UE))
        N=-(U[0][0]-U[1][0])/2e-3,-(U[0][1]-U[1][1])/2e-3; say(f"   {nm}: work of forces / fall of U: Newton {(m[:,None]*aN*v).sum()/N[0]:.6f}  extra {(m[:,None]*aE*v).sum()/N[1]:.6f}  ({N[1]:.3f})")
    g.noshift=1; g.field(x,m); aX,_=g.at(x,2); say(f"   shift term left out, last push: {(m[:,None]*aX*v).sum()/N[1]:.4f}; forces do not sum to zero by {np.abs((m[:,None]*aX).sum(0)).max()/np.abs(m[:,None]*aX).sum():.1e} (with it {np.abs((m[:,None]*aE).sum(0)).max()/np.abs(m[:,None]*aE).sum():.1e})")
