"""made-up speeds, own check. Uses the real radii, listed fractional errors; never the measured ripples."""
from ripfit import *
import sys,time,json
seed=int(sys.argv[1]); nm=int(sys.argv[2]); foot=sys.argv[3] if len(sys.argv)>3 else "canonical"
rng=np.random.default_rng(1000+seed); A=A0[foot]; G=load(); S=Sample(G,A); a=a0kms(A)
def mk(t,q,sw=0.02,sc=0.04,ell=0.3,extra=None):
    Y=[]
    for g in G:
        B=curves(g,a,np.exp(SM*rng.normal()),np.exp(SG*rng.normal()))
        s=np.sqrt(NU/rng.chisquare(NU)); x=np.log(g["r"]); n=len(x)
        N=np.diag((g["e"]/g["V"])**2+sw**2)+sc**2*np.exp(-abs(x[:,None]-x[None,:])/ell)
        Y.append(q*(B[0]+t*B[1])+s*np.linalg.cholesky(N+1e-12*np.eye(n))@rng.normal(size=n))
    return Y
out=[]
for i in range(nm):
    for t in (1.,0.):
        for q in (0.8,0.5):
            sw,sc,ell=[(0.02,0.04,0.3),(0.01,0.025,0.2)][i%2]
            t0=time.time(); S.setY(mk(t,q,sw,sc,ell)); F=fit(S,fast=True); R,_=summarize(S,F)
            out.append(dict(t=t,q=q,sw=sw,**{k+"_fit":v for k,v in R.items()}))
            print(t,q,sw,"| q %.2f t %.2f +- %.2f (hess %.2f) %s"%(R["q"],R["t"],R["se"],R["se_hess"],R["word"]),["%.3f"%v for v in R["noise"]],"%.0fs"%(time.time()-t0),flush=True)
            json.dump(out,open("mock_%s_%d.json"%(foot,seed),"w"))
