"""SYN22 C, why the first run of the two meeting galaxies lost energy: two rigid round clumps on the same grid, moved together in steps as long as the live run's, against the exact few-body program.
python3 -B syn22_gridpair.py fixed | slide | follow -> parts/gridpair_*.json. fixed: the same 75 ball sizes at every step (first run). slide: the whole ladder of sizes slides by a golden-ratio share of one rung at every step. follow: second version of the grid program, every peak followed to the size where it dies. Canonical. No data."""
import sys,json; how=sys.argv[1]; sys.argv=["x","none"]
import numpy as np, syn22_live as V, syn22_few as F
a0=F.A0["canonical"]; c=V.SET["C"]; g=np.random.default_rng(4); n=20000; w=1.5; x=g.normal(size=(n,3))*w; x=np.concatenate([x,-x])*[1,1,.7]; m=1e9/len(x); G=V.Grid(c["n"],c["h"],a0,100*m); G.two=how=='follow'; B=F.Bodies([1e9,1e9],[w*w+.4**2*.25]*2,[0,1],a0=a0,far=100.)
d=np.arange(28.,5.,-.33); R=[]; s=G.h**2
for i,q in enumerate(d):
    X=np.ascontiguousarray(np.concatenate([x-[q/2,0,0],x+[q/2,0,0]])); rho=G.put(X,m).copy()
    G.s0=s*np.exp(G.dl*((i*.6180339887)%1)) if how=="slide" else s
    e,U=G.extra(rho); a=np.empty_like(X); p=np.empty(len(X)); V.lib.force(len(X),X,G.n,G.h,G.o,e,G.ins,a,p); f=m*a[len(x):,0].sum(); f0=m*a[:len(x),0].sum(); b,Fo,_=B.solve(np.array([[0,0,0],[q,0,0]],float)); fN=F.GN*1e18/q**2; R.append((float(q),float(f),float(Fo[1,0]+0*fN),float(U),float(b),float(f+f0)))
R=np.array(R); json.dump(R.tolist(),open(f"{F.HERE}/parts/gridpair_{how}.json","w")); K=.5*2e9*np.sqrt(F.GN*2e9*a0); fN=F.GN*1e18/R[:,0]**2; ex=R[:,2]+(fN if abs(R[0,2])>abs(R[0,1])*1.02 else 0*fN)
print(how,"force of the grid over the exact extra force, first rows",(R[:8,1]/ex[:8]).round(3),"scatter",np.std(R[:,1]/ex).round(4)); wk=lambda f:float(((f[1:]+f[:-1])/2*np.diff(R[:,0])).sum()); print("work done from 28 to 5 kpc, over half M V^2: grid",wk(R[:,1])/K,"exact",wk(ex)/K,"-> error",(wk(R[:,1])-wk(ex))/K,"; largest sum of forces over force",abs(R[:,5]/R[:,1]).max())
