#!/usr/bin/env python3
"""SLC1, a second way to the main numbers of part A: the field galaxies' points as they are (no fit), the cluster's own part by throwing points, the rule's ratio straight from the snapshots as seen from random directions.
Then masses on spheres: the second program (LBL3, written blind) beside the runs as frozen (_way) and repaired (_feet).
python3 -I slc1_own_check.py [way|feet]
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, warnings
import numpy as np
warnings.filterwarnings("ignore", message=".*matmul.*")   # false alarms of this numpy on this machine
L=os.path.dirname(os.path.abspath(__file__))+"/"; B=L+"../../"; NAME=sys.argv[1] if len(sys.argv)>1 else "way"; print("runs of the rule: _"+NAME)
P=json.load(open(L+"points.json"))["A"]; h=.7; z=.25; fR=1e3/h/(1+z); fD=h*(1+z)**2
rng=np.random.default_rng(11)
def host_mc(M,Rs,R,n=4000000):
    # NFW by throwing points: 200 x mean, concentration from the same relation
    rm=.315*277.536*h*h*(1+z)**3; r2=(3*M/(800*np.pi*rm))**(1/3); c=1.12*10**(1.02-.109*(np.log10(M*h)-12))/(1+z); rs=r2/c
    mu=lambda x:np.log1p(x)-x/(1+x); g=np.geomspace(1e-3,40*c,20000); u=rng.uniform(0,mu(g[-1]),n); r=np.interp(u,mu(g),g)*rs; m=M/mu(c)*mu(g[-1])/n
    ct=rng.uniform(-1,1,n); ph=rng.uniform(0,2*np.pi,n); x=r*np.sqrt(1-ct*ct)*np.cos(ph); y=r*np.sqrt(1-ct*ct)*np.sin(ph); rr=np.hypot(x,y)
    # mean over circle: galaxy at distance Rs, all angles: use many places
    out=np.zeros(len(R)); N=0
    for D in np.linspace(Rs[0],Rs[1],12):
        for a in np.arange(8)*np.pi/4:
            d=np.hypot(x-D*np.cos(a),y-D*np.sin(a)); N+=1
            for i,q in enumerate(R): out[i]+=(m*np.count_nonzero(d<q)/(np.pi*q*q)-m*np.count_nonzero((d>q*.93)&(d<q*1.07))/(np.pi*q*q*(1.07**2-.93**2)))/1e6
    return out/N
T={"0.1-0.3":14.31,"0.3-0.5":14.33,"0.5-0.7":14.36}
for b,mc in T.items():
    a=np.array(P[b+" cluster"]); f=np.array(P[b+" field"]); R,D,E=a[:,0]*fR,a[:,1]*fD,a[:,2]*fD; r,d,e=f[:,0]*fR,f[:,1]*fD,f[:,2]*fD
    r1,r2=[float(x)*fR for x in b.split("-")]; hi=min(200,.25*(r1+r2)); k=(R>12)&(R<hi); H=host_mc(10**mc/h,(r1,r2),R[k],400000)
    C=np.exp(np.interp(np.log(R[k]),np.log(r),np.log(np.maximum(d,.3)))); Ce=np.interp(np.log(R[k]),np.log(r),e/np.maximum(d,.3))*C
    for lo,hh,n in ((12,60,"30"),(60,hi,"100")):
        q=(R[k]>=lo)&(R[k]<hh); w=1/E[k][q]**2; F=np.sum(w*(D[k]-H)[q]*C[q])/np.sum(w*C[q]**2); print(b,"window",n,"factor",round(float(F),2),"+-",round(float(1/np.sqrt(np.sum(w*C[q]**2))),2),"cluster part",np.round(H[q],1),"measured",np.round(D[k][q],1),"field",np.round(C[q],1))
# the rule straight: mean over snapshots with the projected weight; bits of the cluster taken off by turning them about the cluster's middle
def ds(x,m,R,u):
    R2=(x*x).sum(1)-(x@u)**2; return np.array([(m[R2<q*q].sum()/(np.pi*q*q)-m[(R2>(.93*q)**2)&(R2<(1.07*q)**2)].sum()/(np.pi*q*q*(1.07**2-.93**2)))/1e6 for q in R])
R=np.array([30.,100.]); res={}
for g in ("3e10","1e11"):
    al=[]
    for t in range(1,6):
        s=np.load(B+f"_external_data/lbl1/runs/P_{g}_alone_d1_orig_t{t}.npz"); x=s["x"].astype(float); m=s["m"].astype(float)
        for _ in range(60): v=rng.normal(size=3); al.append(ds(x,m,R,v/np.linalg.norm(v)))
    al=np.mean(al,axis=0); per=[]
    for o in ("round500","o1000_150"):
        num=np.zeros(2); W=0; n=0
        for dr in (1,2):
            for t in range(1,6):
                s=np.load(B+f"_external_data/wds1/runs/P_{g}_{o}_d{dr}_{NAME}_t{t}.npz"); x=s["x"].astype(float); m=s["m"].astype(float); c=s["cen"]; st=s["st"]; r=np.linalg.norm(c); w=math.sqrt(max(1-(114.3/r)**2,0))-math.sqrt(max(1-(342.9/r)**2,0)); n+=1
                if w<=0: continue
                a=[]
                for _ in range(40):
                    v=rng.normal(size=3); v/=np.linalg.norm(v); y=ds(x,m,R,v); q=x[st>=2]+c; l=np.linalg.norm(q,axis=1); e=rng.normal(size=q.shape); e/=np.linalg.norm(e,axis=1)[:,None]; a.append(y-ds(e*l[:,None]-c,m[st>=2],R,v))
                num+=w*np.mean(a,axis=0)/al; W+=w
        per.append((num/n,W/n))
    res[g]=(per[0][0]+per[1][0])/(per[0][1]+per[1][1]); print(g,"lone DS at 30,100",np.round(al,1),"rule's factor inside the runs",np.round(res[g],3))
u=(math.log10(4.314e10)-math.log10(3e10))/(math.log10(1e11)-math.log10(3e10)); y=res["3e10"]*(1-u)+res["1e11"]*u; fo=.06; k=(1-fo)*.85; print("bin 0.1-0.3, stars 4.3e10: inside the runs",np.round(y,3),"with galaxies not in the runs",np.round(k*y+1-k,3))
# masses on spheres, log10 over the lone galaxy of the same program and draw
def J(f): f=B+"_external_data/"+f; return json.load(open(f))["out"] if os.path.exists(f) else None
def late(q): return np.mean([z["all"] for z in q if z["t"]>4.45],axis=0)
def mean15(q,a): return np.mean([np.log10(np.array(z["all"])/np.array(min(a,key=lambda y:abs(y["t"]-z["t"]))["all"])) for z in q if z["t"]>.95],axis=0)
print("\nMASSES ON SPHERES of 10, 30, 100 kpc over the lone galaxy, log10, draws 1 and 2: mean of the last half billion years | mean from 1 to 5 billion years")
S={}
for g in ("3e10","1e11"):
    al={"way":{1:J(f"lbl1/runs/P_{g}_alone_d1_orig.json"),2:J(f"wds1/runs/P_{g}_alone_d2_orig.json")}}; al["feet"]=al["way"]; al["LBL3"]={d:J(f"lbl3/runs/way_{g}_alone_N10000_d{d}.json") for d in (1,2)}
    for o in ("round500","o1000_150"):
        print(f"  {g} {o}")
        for n,f in (("LBL3","lbl3/runs/way_{g}_{o}_N10000_d{d}.json"),("way","wds1/runs/P_{g}_{o}_d{d}_way.json"),("feet","wds1/runs/P_{g}_{o}_d{d}_feet.json")):
            a=[];b=[]
            for d in (1,2):
                q=J(f.format(g=g,o=o,d=d))
                if q is None or al[n][d] is None or max(z["t"] for z in q)<4.95: a.append("not there"); continue
                x=np.log10(late(q)/late(al[n][d]))[1:4]; y=mean15(q,al[n][d])[1:4]; a.append(" ".join(f"{v:+.2f}" for v in x)); b.append(" ".join(f"{v:+.2f}" for v in y)); S.setdefault(n,[]).append((x,y))
            print(f"    {n if n=='LBL3' else '_'+n:6s} "+" / ".join(a)+" | "+" / ".join(b))
for n,v in S.items(): x=np.mean([z[0] for z in v],axis=0); y=np.mean([z[1] for z in v],axis=0); print(f"  mean of {len(v)} runs, {n if n=='LBL3' else '_'+n}: "+" ".join(f"{z:+.2f}" for z in x)+" | "+" ".join(f"{z:+.2f}" for z in y))
