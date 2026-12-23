from core import *
import sys
gal=[q for q in S0 if use(q,"main")]
NM=int(sys.argv[1]); foot=sys.argv[2]
g=np.random.default_rng(7)
base=[prep(q) for q in gal]
P={}
x0=np.array([b[4] for b in base]); print("n",len(gal),"x sd",x0.std().round(3),"x range",x0.min().round(2),x0.max().round(2))
for sm in (0.0,0.15):
  for pl in (0.0,-0.06):
    o=[]
    for t in range(NM):
        V=[];pert=[]
        for q,(r,b,lms,m,x) in zip(gal,base):
            v=np.sqrt(law_v2(r,b,foot)); n=len(r)
            e=np.minimum(np.maximum(q["eV"],3.3),0.3*q["V"])
            ly=np.zeros(n); ly[-1]=pl*x+g.normal(0,0.05)
            v=np.maximum(v*10**ly+g.normal(0,1,n)*e*(v/q["V"]),5.)
            V.append(v); eD=min(q["eD"]/q["D"],0.3)/2.3026
            pert.append((g.normal(0,sm),g.normal(0,.05),g.normal(0,.08),g.normal(0,eD)))
        m,x,ye,yi=table(gal,"law_"+foot,V=V,pert=pert)
        ok=m>9
        o.append([slope(m[ok],x[ok],(ye-yi)[ok]),slope(m[ok],x[ok],ye[ok]),slope(m[ok],x[ok],yi[ok])])
    o=np.array(o); print(foot,"star noise",sm,"planted",pl,"-> d",o[:,0].mean().round(4),"scatter",o[:,0].std().round(4)," edge",o[:,1].mean().round(4)," inside",o[:,2].mean().round(4),flush=True)
