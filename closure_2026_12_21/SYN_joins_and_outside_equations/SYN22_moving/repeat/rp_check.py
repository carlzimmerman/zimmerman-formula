from rp_lib import *
out=open(HERE+"/rp_check.out","w")
def say(*a): print(*a); print(*a,file=out,flush=True)
rt=lambda M1,M2:2/3*((M1+M2)**1.5-M1**1.5-M2**1.5)
# far bodies in the weak limit; star field against one-body law and against finite differences; force against -dU/dd
P=Pair(([1.],[.2]),([.5],[.2]),1,1,1e-6,1e12)
for d in (300.,1000.): f,_=P.force(d); say(f"two bodies {d}: extra force x d {(f[0]-P.newton(d)[0])*d:.6f}, usual weak-limit formula {rt(1,.5):.6f}, sum {f.sum():.1e}")
for d in (10.,3.,1.,.6,.45,.3,.2):
    f,U=P.force(d); h=1e-3*d; num=(P.force(d+h)[1]-P.force(d-h)[1])/2/h; P.dens=1.; f2,_=P.force(d); P.dens=.5
    say(f"d {d}: force {f[0]:.8f} sum {f.sum():.1e}; dU/dd {num:.8f}; twice the sizes {f2[0]:.8f}; death size s* {P.sst.value:.5g}")
Q=Pair(([1.],[.2]),([1e-9],[.2]),1,1,1e-6,1e12); r=np.array([.3,1,3,10,30.])
say("one body, extra over the point law:",Q.one(0,r)/law(1/r**2)); x=np.c_[r,0*r,0*r]; say("   by the star program:",-Q.stars(x,1e3,[0,0,1.])[:,0]/law(1/r**2))
# star pull = pull on a body of tiny mass is the same functional: check curl-free + reaction: sum over a light Gaussian body
rng=np.random.default_rng(1); y=rng.normal(size=(200000,3))*.2; y=np.r_[y,-y]
for d in (3.,.6): a0=P.stars(y,d,[0,0,1.])[:,2].mean(); a1=P.stars(y+[0,0,d],d,[0,0,1.])[:,2].mean(); f,_=P.force(d); say(f"d {d}: body forces from averaging the star pull over each body {a0:.5f} {a1*.5:.5f}; from the law {f[0]:.5f} {f[1]:.5f}")
