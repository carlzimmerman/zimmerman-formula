"""W2: candidate variables for the leftover from the round relation, and a fast cross-validation by galaxy. Set A only. Observed speeds are never used inside a variable: V below is the round relation's own speed.
Per galaxy the value, gradient and curvature of -2 ln L for ALL templates are taken at the null (round relation + ordinary gas effects, a0 and ripple factor q fitted); every split is then a small linear problem. w2_exact.py repeats the leaders with full fits.
w2_vars.py run SAMPLE | print"""
import os,sys,json,pickle
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,"..")); os.chdir(os.path.join(H,".."))
import numpy as np, s39_try as Y
F,W,O=Y.F,Y.W,Y.O; C=F.C; T=W.T; G=W.G; nu=W.nu; H0=67.4/1000        # km/s/kpc
SAM={"clean":O.CLEAN,"clean inside":O.SAM["clean inside"],"beyond":F.OUT}
clip=lambda q,a=-4,b=4:np.clip(q,a,b)
def menc(x,i):
    R=x["R"]; Re=np.concatenate([[0],np.sqrt(R[1:]*R[:-1]),[R[-1]]]); s=np.maximum(x["gas"],0)+np.exp(C.UN[i])*x["star"]
    return np.array([np.pi*(np.minimum(Re[1:],r)**2-np.minimum(Re[:-1],r)**2)@s for r in R])*1e6
def allvars(x):
    """dict name -> table (5,5,n)"""
    R=x["R"]; n=len(R); o={k:np.empty((5,5,n)) for k in NAMES}; h=np.load(os.path.join("cache","gas2_"+x["n"]+".npz"))["h10"]; w=max(.5*x["Rd"],.08*R[-1]); m0=np.maximum(x["gas"],0); dgas=O.gradln(x,x["gas"])
    for i in range(5):
        g=W.yb(x,i,2)[1]; S=m0+np.exp(C.UN[i])*x["star"]; M=menc(x,i); sl=clip(O.gradln(x,g,w)) if n>=4 else np.zeros(n)-1; m=np.exp(C.UN[i])/.5; dep=np.concatenate([np.cumsum((.5*(g[1:]+g[:-1])*np.diff(R))[::-1])[::-1],[0]])+g[-1]*R[-1]
        fs,fb,fg=x["d"]*m/R/g,x["b"]*m/R/g,x["g"]/R/g
        for j in range(5):
            y,_,a=W.yb(x,i,j); gt=nu(y)*g; V2=gt*R; V=np.sqrt(V2); dV=clip(.5*(1+O.gradln(x,gt,w)),-.4,1.) if n>=4 else np.zeros(n); kap=V/R*np.sqrt(2*(1+dV)); L=np.log(R/x["Rd"]); s=W.slope(y)
            v=dict(zip(NAMES,[clip(np.log(y),-6,5),clip(fg,-1,1),np.minimum(W.sheet(x,i)/g,3),sl,clip(np.log(np.pi*R*R*1e6*S/M)),L,R/R[-1],clip(np.log(10*kap/(np.pi*G*S*1e6)),-4,5),np.log(2*np.pi*R/V*H0),clip(np.log(h/R),-5,2),np.log(dep/V2),np.log(V/V[-1]),x["T"][i,j]*np.isfinite(x["T"][i,j]),
                clip(np.log(2*np.pi*G*S*1e6/a),-6,5),np.log(R),clip(np.log(G*M/R**2/g),-2,2),
                s*clip(fs,-1,1)*L,s*clip(fs,-1,1),s*clip(fb,-1,1),s*clip(fg,-1,1),100*clip(dgas,-8,3)/V2,L*(np.degrees(x["inc"])-60)/15,L*np.log(x["D"]/15),L*np.log(V[-1]/100)]))
            for k in NAMES: o[k][i,j]=np.nan_to_num(v[k])
    return o
PHYS=["ln gN/a0","gas share of pull","sheet's own pull / total","log slope of pull","ln local / mean surface density","ln R/Rd","R/R_last","ln Toomre ratio","ln orbital time x H0","ln layer thickness / R","ln potential depth / V^2","ln V/V_last","T (action's disc effect)","ln sheet pull / a0","ln R in kpc","ln enclosed-mass pull / gN"]
ORD=["stars' pull rises with radius","stars' mass-to-light offset","bulge mass-to-light offset","gas mass offset","random motion, size free","ln R/Rd x viewing angle","ln R/Rd x ln distance","ln R/Rd x ln flat speed"]
NAMES=PHYS+ORD; PAIR=[(a,b) for a in range(13) for b in range(a,13)]; LAB=NAMES+[f"[{NAMES[a]}] x [{NAMES[b]}]" for a,b in PAIR]
_c={}
def var(x):
    if x["n"] not in _c: _c[x["n"]]=allvars(x)
    return _c[x["n"]]
def norm(cut):
    """median and spread over the points of the sample, middle node"""
    z=[]; 
    for n in F.names("A"):
        x=F.NM[n]; k=C.used(x)&cut(x); z.append(np.array([var(x)[q][2,2][k] for q in NAMES]))
    z=np.concatenate(z,1); return np.median(z,1),z.std(1)
def stack(x,nm):
    v=np.array([(var(x)[q]-m)/s for q,m,s in zip(NAMES,*nm)]); p=np.array([v[a]*v[b] for a,b in PAIR]); return np.concatenate([v,p])
def scores(sm,gam=F.GAM,gal=None,blur=True):
    cut=SAM[sm]; nm=norm(cut); S=F.build(gal or F.names("A"),tabs=[T,O.ord_("10")],cut=cut,gam=gam,blur=blur); r=F.fit(S,A=[0.,1.],q=None); P0=r["p"]; K=len(LAB); g1=[];H1=[]
    for s in S:
        s.E=s.E+[e[:,:,s.k] for e in stack(s.x,nm)]; p=dict(la=P0["la"],A=[0.,1.]+[0.]*K,q=P0["q"]); free=[0]+list(range(3,3+K))+[3+K]                # columns: 0 a0, 1 T, 2 ordinary, 3.. templates, then q
        f,g,h=s.eval(p,free); keys=[("la",0)]+[("A",2+i) for i in range(K)]+[("q",0)]; g1.append(g+s.slope(p,free,keys)); H1.append(h)
    return dict(g=np.array(g1),H=np.array(H1),names=[s.x["n"] for s in S],norm=nm,f0=r["f"],q=P0["q"][0],a0=float(np.exp(P0["la"])*1e10),fit=r)
def solve(g,H): return -np.linalg.solve(H+1e-9*np.eye(len(g)),g)
def cv(g,H,ks,train):
    """held-back gain in -2 ln L of the template(s) ks over the null, both refitted on the training half. g (n,p), H (n,p,p)"""
    q=g.shape[1]-1; b=[0,q]; t=[0]+ks+[q]; gt,Ht=g[train].sum(0),H[train].sum(0); gs,Hs=g[~train].sum(0),H[~train].sum(0); o=[]
    for c in (b,t): d=solve(gt[c],Ht[np.ix_(c,c)]); o.append(gs[c]@d+.5*d@Hs[np.ix_(c,c)]@d)
    return o[0]-o[1]
def splits(n,m,seed=39):
    r=np.random.default_rng(seed); o=[]
    for _ in range(m): z=np.zeros(n,bool); z[r.permutation(n)[:n//2]]=1; o+=[z,~z]
    return np.array(o)
def cvall(g,H,Z):
    """all single templates at once: (splits, templates)"""
    K=g.shape[1]-2; q=K+1; k=np.arange(1,K+1); o=np.empty((len(Z),K))
    for iz,z in enumerate(Z):
        gt,Ht,gs,Hs=g[z].sum(0),H[z].sum(0),g[~z].sum(0),H[~z].sum(0); b=[0,q]; d=solve(gt[b],Ht[np.ix_(b,b)]); n0=gs[b]@d+.5*d@Hs[np.ix_(b,b)]@d
        def sub(h): A=np.empty((K,3,3)); A[:,0,0],A[:,2,2],A[:,1,1]=h[0,0],h[q,q],h[k,k]; A[:,0,2]=A[:,2,0]=h[0,q]; A[:,0,1]=A[:,1,0]=h[0,k]; A[:,1,2]=A[:,2,1]=h[k,q]; return A
        v=lambda x:np.stack([np.full(K,x[0]),x[k],np.full(K,x[q])],1); d=-np.linalg.solve(sub(Ht)+1e-9*np.eye(3),v(gt)[:,:,None])[:,:,0]; o[iz]=n0-((v(gs)*d).sum(1)+.5*np.einsum("ki,kij,kj->k",d,sub(Hs),d))
    return o
if __name__=="__main__":
    if sys.argv[1]=="run":
        sm=sys.argv[2]; s=scores(sm); g,H=s["g"],s["H"]; n=len(g); Z=splits(n,10); c=cvall(g,H,Z); K=len(LAB); q=K+1; full=[]
        for k in range(1,K+1):
            t=[0,k,q]; h=H[:,t][:,:,t]; d=solve(g[:,t].sum(0),h.sum(0)); full.append((d[1],-(g[:,t].sum(0)@d+.5*d@h.sum(0)@d)))
        r=np.random.default_rng(1); mx=[];ms=[]; mean=[]                                             # sign flips of whole galaxies: what the best of all templates reaches without any real effect
        for _ in range(400): e=r.choice([-1,1],n)[:,None]; m=cvall(g*e,H,Z).mean(0); mx.append(m.max()); ms.append(m[:len(NAMES)].max()); mean.append(m)
        mean=np.array(mean); os.makedirs(os.path.join(H_:=os.path.join("W2_from_the_shape"),"out"),exist_ok=True); json.dump(dict(n=n,a0=s["a0"],q=s["q"],lab=LAB,cv=c.mean(0).tolist(),win=(c>0).mean(0).tolist(),amp=[float(v[0]) for v in full],gain=[float(v[1]) for v in full],norm=[v.tolist() for v in s["norm"]],flip95=float(np.percentile(mx,95)),flip95s=float(np.percentile(ms,95)),p=[float((np.array(mx)>=v).mean()) for v in c.mean(0)],p1=[float((mean[:,k]>=c.mean(0)[k]).mean()) for k in range(K)]),open(f"{H_}/out/cv_{sm.replace(' ','')}.json","w")); pickle.dump(s,open(f"{H_}/out/scores_{sm.replace(' ','')}.pkl","wb"))
    else:
        for sm in SAM:
            r=json.load(open(f"W2_from_the_shape/out/cv_{sm.replace(' ','')}.json")); m=len(NAMES); print(f"\n{sm}: {r['n']} galaxies, a0 {r['a0']:.2f}, q {r['q']:.2f}; {len(LAB)} templates; best-of-all reaches {r['flip95']:.1f} (singles {r['flip95s']:.1f}) in 5% of sign-flipped samples"); c=np.array(r["cv"])
            for t,I in (("singles",np.argsort(-c[:m])),("products, best 12",m+np.argsort(-c[m:])[:12])):
                print(" ",t)
                for k in I: print(f"    {r['lab'][k]:72s} held-back gain {c[k]:+7.1f}, wins {100*r['win'][k]:3.0f}%, amp {r['amp'][k]:+.3f}, full gain {r['gain'][k]:6.1f}, p alone {r['p1'][k]:.3f}, p of all {r['p'][k]:.3f}")
