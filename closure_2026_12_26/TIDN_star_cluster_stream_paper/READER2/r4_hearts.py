"""Second reader, fourth look. Own fits on the second program's stored shapes (seen and asked). Nothing of its fit code is used, only its tables.
1. U for A, B, C with an own fit (robust weights, clusters drawn again). 2. The same with the step to MOND taken from one half of the made-up clusters and tested with the other half (a noisy step makes U too small; this way does not).
3. What does its attack 2 (steps dealt to the wrong clusters) read if a part U0 of MOND's own pattern is really there? 40 deals each. 4. Does the excess of heart and ring change with the direction of view?"""
import os,sys,pickle,json,numpy as np
os.environ.update(OMP_NUM_THREADS="2"); H=os.path.dirname(os.path.abspath(__file__)); B=os.path.join(H,"../../TID3_does_the_outside_pull_stretch_star_clusters/BLIND"); X=os.path.join(H,"../../../_external_data/tid3_blind"); sys.path.insert(0,B); os.chdir(B)
from chain import clusters,stretch,A0,R0
c,_=clusters(); z=pickle.load(open(X+"/read3.pkl","rb")); Y,V=z["Y"][:,:2],z["V"]; T=np.c_[z["Y"][:,2:4]]; g=lambda t,k:np.load(X+"/ask_%s_%s.npz"%(t,k))["A"][:,:2]
N=g("main","N"); P,E=g("P","N")-N,g("E","N")-N; sc=lambda k:(stretch(c.R.values,A0.get(k,A0["A"]))/stretch(R0,A0.get(k,A0["A"])))[:,None]; D={k:(g("main",k)-g("main","N2"))*sc(k) for k in "ABCQ"}; n=len(c); rng=np.random.default_rng(11)
def fit(Y,D,guard=False,Z=None,N=N,boot=0,free=True):
    """Z: another step used as instrument for D"""
    o,e=np.ones(n),np.zeros(n); st=lambda a:np.r_[a[:,0],a[:,1]]; col=lambda d:np.stack([st(d)]+([np.r_[e,o],st(P),st(E)] if free else [])+([np.r_[o,e]] if guard else []),1)
    x,q=col(D),col(D if Z is None else Z); y,v=st(Y-N),st(V); ok=np.isfinite(y+v+x.sum(1)+q.sum(1)); t=np.array([.03**2]*2); r=np.r_[np.zeros(n,int),np.ones(n,int)]; x,q,y=np.where(ok[:,None],x,0),np.where(ok[:,None],q,0),np.where(ok,y,0); v=np.where(ok,v,1)
    h=ok.astype(float)
    for _ in range(12):
        w=h/(v+t[r]); a=np.linalg.solve(q.T@(x*w[:,None]),q.T@(w*y)); d=y-x@a; s=np.abs(d)/np.sqrt(v+t[r]); h=ok*np.where(s<3,1,3/np.maximum(s,1e-9))
        for j in (0,1): k=ok&(r==j); t[j]=max(np.average(d[k]**2-v[k],weights=1/(v[k]+t[j])**2*h[k]),1e-5)
    if not boot: return a
    xx=np.einsum("ni,nj,n->nij",q,x,w); xy=q*(w*y)[:,None]; b=[]
    for _ in range(boot): m=np.tile(np.bincount(rng.integers(0,n,n),minlength=n),2); b.append(np.linalg.solve(np.tensordot(m,xx,1),m@xy))
    return a,np.std(b,0)
print("1. own fit: "+" | ".join("%s: K %.2f+-%.2f B %.2f+-%.2f C %.2f+-%.2f"%(k,*[q for gd,fr in((0,1),(1,1),(0,0)) for q in(lambda r:(r[0][0],r[1][0]))(fit(Y,D[k],gd,boot=300,free=fr))]) for k in D))
print("2. step from one half, tested with the other (mean of 6; the plain halves beside it)")
for k in "ABC":
    r=[];p=[]
    for s in (1,2,3):
        h=[(g("s%d%d"%(s,i),k)-g("s%d%d"%(s,i),"N2"))*sc(k) for i in(0,1)]
        for i in(0,1): r.append([fit(Y,h[i],gd,Z=h[1-i])[0] for gd in(0,1)]); p.append([fit(Y,h[i],gd)[0] for gd in(0,1)])
    r,p=np.array(r),np.array(p); print("   %s: K %.2f B %.2f (plain halves K %.2f B %.2f); correlation of the two halves' steps in the heart %.2f"%(k,*r.mean(0),*p.mean(0),np.corrcoef(h[0][:,0],h[1][:,0])[0,1]))
print("3. steps dealt to the wrong clusters, 40 deals")
perm=[rng.permutation(n) for _ in range(40)]; f=lambda Y,k,gd:np.array([fit(Y,D[k][p],gd)[0] for p in perm])
for k in "ABC":
    print("   %s real sky: dealt K %.2f scatter %.2f, B %.2f scatter %.2f"%(k,*[q for gd in(0,1) for q in(lambda a:(a.mean(),a.std(ddof=1)))(f(Y,k,gd))]))
    for u in(0,.2,1.):
        S=N+u*D[k]+rng.normal(size=N.shape)*np.sqrt(V+.03**2); print("      made: N + %.1f times MOND's own pattern: right clusters K %.2f B %.2f; dealt K %.2f B %.2f"%(u,fit(S,D[k])[0],fit(S,D[k],1)[0],f(S,k,0).mean(),f(S,k,1).mean()))
    S=N+np.array([.0044,.019])+rng.normal(size=N.shape)*np.sqrt(V+.03**2); print("      made: N + an even excess (0.0044 in hearts, 0.019 in rings): right K %.2f B %.2f; dealt K %.2f B %.2f"%(fit(S,D[k])[0],fit(S,D[k],1)[0],f(S,k,0).mean(),f(S,k,1).mean()))
print("4. excess over Newton against cos 2f: ",end="")
for j,nm in((0,"heart"),(1,"ring")):
    y=Y[:,j]-N[:,j]; k=np.isfinite(y+V[:,j]); w=1/(V[k,j]+.03**2); x=np.c_[np.ones(k.sum()),c.c2f.values[k]]; C=np.linalg.inv(x.T@(x*w[:,None])); a=C@(x.T@(w*y[k])); d=y[k]-x@a; e=np.sqrt(np.diag(C@((x*(w*d)[:,None]).T@(x*(w*d)[:,None]))@C)); m=[np.linalg.lstsq(x*np.sqrt(w)[:,None],D[q][k,j]*np.sqrt(w),rcond=None)[0] for q in "ABC"]; print("%s even %.4f+-%.4f, with cos 2f %.4f+-%.4f (MOND asks "%(nm,a[0],e[0],a[1],e[1])+" ".join("%.3f"%q[1] for q in m)+"); ",end="")
print()
