from lib import *
from scipy.optimize import minimize
s,foot=sys.argv[1:3]; D=draws(s); base=M2(s,foot); n=rdata(base,s)
def bestat(mx,n,x):
    r=min((X.minimize(lambda p:X.nll(n,mx.prob(x,p[0],p[1]*.05,[p[2]*.1],p[3]*.01)),[a,1.0/.05,f/.1,.1],method="Nelder-Mead",options=dict(maxiter=1500,xatol=1e-3,fatol=1e-3)) for a,f in((1.0,.2),(1.5,.45))),key=lambda r:r.fun); return r
print(s,foot,"PROFILE coarse grid mixture"); 
pr=[(x,bestat(base,n,x)) for x in (-.6,-.4,-.25,-.125,0,.125,.25,.4,.5,.75,1)]; m0=min(r.fun for _,r in pr)
print([(x,round(r.fun-m0,1)) for x,r in pr],flush=True)
fine=M2(s,foot,grid=np.arange(-.6,1.21,.05)); print("fine grid fit",summ(fine,n),flush=True)
# speed scale per acceleration bin at A=0, common al f
sh=shape(D,foot); z=np.digitize(D["gN"],X.ZG)-1; keep=np.flatnonzero(base.keep)
def PP(p):
    al,f=np.clip(p[0],0,2.5),np.clip(p[1]*.1,0,.9); P=np.zeros((base.nz,len(X.VB)-1))
    for i,b in enumerate(keep): P[b]=fine.prob(0.0,al,p[2+i]*.05,[f],0.0)[b]
    return P
r=minimize(lambda p:X.nll(n,np.where(base.keep[:,None],PP(p),1)),[1.4,.35/.1]+[20.2]*len(keep),method="Powell",options=dict(maxiter=20000,xtol=1e-3,ftol=1e-9)); P=PP(r.x)
def one(b,sc): 
    q=fine.prob(0.0,np.clip(r.x[0],0,2.5),sc,[np.clip(r.x[1]*.1,0,.9)],0.0)[b]; return X.nll(n[b],q)
print("free scale per bin: al %.2f f %.3f deviance %.1f"%(r.x[0],r.x[1]*.1,X.deviance(n[keep],P[keep])))
for i,b in enumerate(keep):
    sc=r.x[2+i]*.05; e=.02/np.sqrt(max(one(b,sc+.02)+one(b,sc-.02)-2*one(b,sc),1e-6)); m=z==b
    print("  bin %d  N %5d  <1+shape> %.3f  scale %.3f +- %.3f  dev %.1f"%(b,n[b].sum(),1+sh[m].mean(),sc,e,X.deviance(n[[b]],P[[b]])))
