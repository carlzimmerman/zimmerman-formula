"""power with the noise the real curves turned out to have"""
from ripfit import *
import sys,json
seed=int(sys.argv[1]); nm=int(sys.argv[2]); kn=sys.argv[3]; R=json.load(open("real_%scanonical.json"%("m32_" if kn=="m32" else "")))["main"]
rng=np.random.default_rng(5000+seed); G=load(); S=Sample(G,A0["canonical"],kernel=kn); a=a0kms(A0["canonical"]); sw,sc,ell=R["noise"]; q=R["q"]; X0=np.log(R["noise"]); out=[]
for i in range(nm):
    for t in (1.,0.):
        Y=[]
        for g in G:
            B=curves(g,a,np.exp(SM*rng.normal()),np.exp(SG*rng.normal())); s=np.sqrt(NU/rng.chisquare(NU)); x=np.log(g["r"]); z=abs(x[:,None]-x[None,:])/ell
            C=np.exp(-z) if kn=="exp" else (1+3**.5*z)*np.exp(-3**.5*z)
            Y.append(q*(B[0]+t*B[1])+s*np.linalg.cholesky(np.diag((g["e"]/g["V"])**2+sw**2+1e-10)+sc**2*C)@rng.normal(size=len(x)))
        S.setY(Y); F=fit(S,fast=True,x0=X0); r,_=summarize(S,F); out.append(dict(t=t,qf=r["q"],tf=r["t"],se=r["se"],word=r["word"]))
        json.dump(out,open("mock2_%s_%d.json"%(kn,seed),"w"))
o=out
from collections import Counter
for t in (1.,0.):
    a=np.array([[r["qf"],r["tf"],r["se"]] for r in o if r["t"]==t]); print(kn,"truth",t,"q",round(q,2),"n",len(a),"fit q %.2f t mean %.2f med %.2f sd %.2f claimed %.2f"%(a[:,0].mean(),a[:,1].mean(),np.median(a[:,1]),a[:,1].std(ddof=1),np.median(a[:,2])),dict(Counter(r["word"] for r in o if r["t"]==t)))
