"""SHO23: both routes with the disc field, bootstrap, every item of PLAN section 5, ladder against flow (section 7). Writes sho23_fit.json."""
import json
import numpy as np, sho23_core as K
c=K.c; raw=K.load(); base=K.prepare(raw); sel=K.selA(raw); R={}
def AB(emaxB=.10,mA="base",mB="f",s=None,**kw):
    g=K.prepare(raw,**kw); return [float(K.fitA(g,s or sel,mA)),float(K.fitB(K.Pack(g,emaxB),mB)[0])]
al=[dict(x,keep=np.ones(len(x["R"]),bool)) for x in raw]; ga=K.prepare(al,field="round")          # SHO15's own numbers through this code
R["sho15_repro"]=[float(K.fitA(ga,K.selA(al))),float(K.fitB(K.Pack(ga))[0])]
R["dropped"]=[int(sum((~x["keep"]).sum() for x in raw)),int(sum(len(x["keep"]) for x in raw))]
R["base"]=AB(); R["round_same_points"]=AB(field="round"); P=K.Pack(base); R["fB"]=float(K.fitB(P)[1]); R["nB"]=[P.N,len(P.R)]; R["nA"]=[len(sel),int(sum(v.sum() for v in sel.values()))]
L,nm,D,S2=K.gridA(base,sel,full=True); gR=K.prepare(raw,field="round"); LR=K.gridA(gR,sel)[0]; R["s_int_A"]=float(c.SI[np.unravel_index(np.argmin(L.sum(0)),L.sum(0).shape)[1]])
f=np.linspace(.02,.10,17); la=np.log(10)*np.linspace(-10.6,-9.5,56)
def grid(g):
    P=K.Pack(g); K.fitB(P); return P,np.array([[P.m2(a,P.sig("f",q)) for q in f] for a in la]).transpose(2,0,1)
P,GB=grid(base); PR,GR=grid(gR); R["gridB"]=float(c.peak(GB.sum(0),la))
names=sorted(set(P.names)|set(nm)); iA=[names.index(n) for n in nm]; iB=[names.index(n) for n in P.names]; rng=np.random.default_rng(15); B=[]
for _ in range(2000):
    w=np.bincount(rng.integers(0,len(names),len(names)),minlength=len(names)).astype(float); B.append([c.peak(np.tensordot(w[iA],L,1),K.LA),c.peak(np.tensordot(w[iB],GB,1),la)])
B=np.array(B); q=np.percentile(B,[2.5,16,50,84,97.5],axis=0); R["boot_pct"]=q.tolist(); R["stat"]=((q[3]-q[1])/2).tolist(); R["corr"]=float(np.corrcoef(B.T)[0,1]); np.savez_compressed("bootstrap.npz",lna0=B.astype(np.float32))
print("base",R["base"],"stat",R["stat"],flush=True)
b=np.array(R["base"]); sy={}
def two(l,a,z): sy[l]=dict(v=((np.array(a)-np.array(z))/2).tolist(),runs=[a,z]); print(l,sy[l]["v"],flush=True)
def one(l,a): sy[l]=dict(v=(np.array(a)-b).tolist(),runs=[a]); print(l,sy[l]["v"],flush=True)
lad=lambda x:x["fD"] in (2,3,5); flo=lambda x:x["fD"]==1
sub=lambda F,**k:{x["name"]:s[x["name"]] for s in [K.selA(raw,**k)] for x in raw if x["name"] in s and F(x)}
two("stellar mass-to-light x1.2/x0.8",AB(stars=1.2),AB(stars=.8)); one("helium and metals 1.38",AB(gas=1.38/1.33)); two("gas flux scale x1.07/x0.93",AB(gas=1.07),AB(gas=.93))
one("molecular gas 7% of stars",AB(stars=1.07)); two("distance scale x1.03/x0.97",AB(dist=1.03),AB(dist=.97)); two("inclination +-1/3 quoted error",AB(incshift=1/3),AB(incshift=-1/3))
one("pressure support 8 km/s",AB(sigma=8.0)); e1=[AB(mA="equal",mB="abs5"),AB(mA="median",mB="none")]; s=np.array(e1)-b; sy["error model"]=dict(v=[float(s[np.argmax(abs(s[:,k])),k]) for k in (0,1)],runs=e1)
one("quality cut",AB(emaxB=.20,s=K.selA(raw,emax=.10))); one("law shape (usual relation)",AB(law="usual")); one("external field 0.03 a0",AB(e_ext=.03))
two("star thickness x2/x0.5",AB(field="zs2"),AB(field="zs05")); two("gas thickness x2/x0.5",AB(field="zg2"),AB(field="zg05")); two("gas beyond the data, length x2/x0.5",AB(field="t1"),AB(field="t025"))
one("gas rings unsmoothed",AB(field="raw")); one("quasi-linear equation",AB(field="Tq"))
one("distance method (ladder only)",[float(K.fitA(base,sub(lad))),float(K.fitB(K.Pack(base,sub=lad))[0])]); R["sys"]=sy
X={}; pk=lambda F,Q=2:K.Pack(base,sub=F,Qmax=Q)
for l,F in (("ladder distances",lad),("Hubble-flow distances",flo),("Ursa Major",lambda x:x["fD"]==4),("quality 1 only",lambda x:x["Q"]==1),("no bulges",lambda x:x["b"].max()==0),("mass model within 10 % (median)",lambda x:np.median(abs(x["recon"]))<.1)):
    s=sub(F); X[l]=[float(K.fitA(base,s)) if len(s)>3 else None,float(K.fitB(pk(F))[0]),len(s),pk(F).N]
for l,k in (("A: gas share 0.5",dict(fgas=.5)),("A: gas share 0.7",dict(fgas=.7)),("A: gN < 2e-11",dict(gmax=2e-11)),("A: all radii",dict(rin=0))): s=K.selA(raw,**k); X[l]=[float(K.fitA(base,s)),None,len(s),0]
R["beside"]=X; R["H0_73"]=AB(H0=73.0); R["all_onesided"]=AB(gas=1.38/1.33,stars=1.07,sigma=8.0,e_ext=.03)
# ---- ladder against flow
meta={x["name"]:x for x in raw}; rng=np.random.default_rng(23); W={}
for lab,G,ax,ns in (("A round",LR,K.LA,nm),("A disc",L,K.LA,nm),("B round",GR,la,PR.names),("B disc",GB,la,P.names)):
    G=np.array(G); fd=np.array([meta[n]["fD"] for n in ns]); m=np.isin(fd,(1,2,3,5)); G=G[m]; ns=[n for n,z in zip(ns,m) if z]; t=np.isin(fd[m],(2,3,5)); N=len(t)
    p=lambda T:c.peak(T,ax); gap=lambda t:p(G[t].sum(0))-p(G[~t].sum(0)); g0=gap(t); i1,i0=np.flatnonzero(t),np.flatnonzero(~t)
    bs=np.array([p(G[rng.choice(i1,len(i1))].sum(0))-p(G[rng.choice(i0,len(i0))].sum(0)) for _ in range(1000)]); e=float(np.diff(np.percentile(bs,[16,84]))[0]/2)
    per=[]; keep=[]
    for _ in range(5000):
        z=np.zeros(N,bool); z[rng.permutation(N)[:len(i1)]]=True; h=gap(z); per.append(h)
        if abs(h)>=abs(g0) and len(keep)<200: keep.append(z)
    def greedy(t):
        g0=gap(t); act=np.ones(N,bool); S1,S0=G[t].sum(0),G[~t].sum(0); out=[]; who=[]
        for _ in range(5):
            v=[(np.sign(g0)*((p(S1-G[i])-p(S0)) if t[i] else (p(S1)-p(S0-G[i]))),i) if act[i] else (9e9,i) for i in range(N)]; h,i=min(v); act[i]=False
            if t[i]: S1=S1-G[i]
            else: S0=S0-G[i]
            out.append(float(h*np.sign(g0))); who.append(ns[i])
        return out,who
    o,who=greedy(t); fr=np.array([greedy(z)[0] for z in keep[:60 if lab[0]=="B" else 200]])
    med=lambda k,z:float(np.median([meta[ns[i]][k] for i in z])); dep=lambda z:float(np.median([np.median((meta[ns[i]]["g"]+.5*meta[ns[i]]["d"]+.7*meta[ns[i]]["b"])/meta[ns[i]]["R"]*c.ACC) for i in z]))
    W[lab]=dict(n=[len(i1),len(i0)],gap=float(g0),err=e,p=float(np.mean(np.abs(per)>=abs(g0))),perm_sd=float(np.std(per)),greedy=o,who=[(w,bool(meta[w]["fD"]!=1)) for w in who],
        chance3=float(np.mean(np.abs(fr[:,2])<=abs(o[2]))) if len(fr) else None,nchance=len(fr),D=[med("D",i1),med("D",i0)],eD=[float(np.median([meta[ns[i]]["eD"]/meta[ns[i]]["D"] for i in z])) for z in (i1,i0)],gN=[dep(i1),dep(i0)])
    print(lab,W[lab],flush=True)
R["ladder_flow"]=W
def flowscale(route):                                                          # common factor on flow distances that closes the gap
    from scipy.optimize import brentq
    def h(q):
        m=[dict(x,D=x["D"]*q,eD=x["eD"]*q,R=x["R"]*q,g=x["g"]*q,d=x["d"]*q,b=x["b"]*q,h=x["h"]*q) if flo(x) else x for x in raw]; g=K.prepare(m)
        f=(lambda F:K.fitA(g,sub(F))) if route=="A" else (lambda F:K.fitB(K.Pack(g,sub=F))[0]); return f(lad)-f(flo)
    v=[(q,h(q)) for q in np.geomspace(.4,1.5,12)]
    for (a,x),(d,y) in zip(v,v[1:]):
        if x*y<0: return float(a+(d-a)*x/(x-y))
    return None
R["flow_factor"]={r:flowscale(r) for r in "AB"}; print(R["flow_factor"])
R["per_galaxy_A"]=[[n,int(sel[n].sum()),float(K.LA[np.argmin(np.abs(d))]),float(s**.5),meta[n]["fD"]] for n,d,s in zip(nm,D,S2)]
json.dump(R,open("sho23_fit.json","w"),indent=1); print("fits done")
