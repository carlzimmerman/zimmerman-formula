# compare s39_round.menc with enclosed mass in SHO23's mass model
import os,sys; L=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0]=[L]; os.chdir(L)
import numpy as np, s39_try as Y, s39_round as D, s39_fit as F
a=[];
for n in F.names("A"):
    x=F.NM[n]; m=Y.model(n)
    if m is None: print("no model",n); continue
    M=m.Mg+.5*m.Md; cum=np.concatenate([[0],np.cumsum(2*M.sum(1))]); g=Y.W.G*np.interp(np.log(m.R),m.g.xf,cum)/m.R**2
    q=D.menc(x,2)/np.maximum(g,1e-9) if len(x["R"])==len(m.R) else None
    if q is None: print("len",n); continue
    r=x["R"]/x["Rd"]; a+=list(zip(r,q))
a=np.array(a)
for lo,hi in ((0,.5),(.5,1),(1,2),(2,3),(3,5),(5,20)):
    k=(a[:,0]>=lo)&(a[:,0]<hi); print(lo,hi,k.sum(),np.round(np.percentile(a[k,1],[5,16,50,84,95]),3))
