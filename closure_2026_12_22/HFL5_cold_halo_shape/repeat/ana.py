"""python3 ana.py : measurement of every finished halo (cached) and the tables"""
from meas import *; import pickle,glob,re
O=os.path.join(os.path.dirname(os.path.abspath(__file__)),"out"); ZO=[.3,.5,.7]; RUNS=["N_can","U_can","U_alt","B_can","B_alt"]; TAG=sys.argv[1] if len(sys.argv)>1 else ""
def meas_halo(s):
    c=f"{O}/meas_{s}{TAG}.pkl"
    if os.path.exists(c): return pickle.load(open(c,"rb"))
    R=pickle.load(open(f"{O}/D_{s}.pkl","rb")); L=(1.713e12/R["M"])**(1/3); n=len(R["x4"]); half=np.random.default_rng(s).random(n)<.5; F={}; E={}
    for z in ZO:
        x=R["snap"][z].astype(float)*L; cc=R["cen"][z]*L; m=R["m"]*L**3; F["D",z]=measure(x,cc,m,z,half)
        for A in ("can","alt"): F["LIT_"+A,z]=measure(x,cc,m,z,half,*B_shells(z,A0[A]),outcut=R3(z),tfac=tt(z))
        for q in RUNS:
            d=pickle.load(open(f"{O}/{q}_{s}{TAG}.pkl","rb")); X,g,_=d["snap"][z]; X=X.astype(float); g=g.astype(float); mode,A=q.split("_")
            if mode=="N": kw=dict(zip(("rm","mm"),stars_shells(Mb(z))))
            elif mode=="U": kw={}
            else: rm,mm=B_shells(z,A0[A]); kw=dict(rm=rm,mm=mm,outcut=R3(z),tfac=tt(z))
            F[q,z]=measure(X,g,d["m"],z,half,**kw); HH=halos(X,d["m"],z,nmax=8); inn=[h_ for h_ in HH if np.linalg.norm(h_[0]-g)<h_[2]] or [min(HH,key=lambda h_:np.linalg.norm(h_[0]-g))]; cc_=inn[0][0]
            if mode=="U": F["Ucold_"+A,z]=measure(X,cc_,d["m"],z,half)
            r=np.linalg.norm(X-g,axis=1); mc=(r<104.5).sum()*d["m"]
            E[q,z]=(np.linalg.norm(g-cc_),mc/(mc+float(M3(104.5,Mb(z),A0[A] if mode!="N" else 1e-30))),mc/(mc+Mb(z)),m200(X,g,d["m"],z)[0])
        E["D",z]=m200(x,cc,m,z)[0]
    pickle.dump((F,E),open(c,"wb")); return F,E
S=sorted(s for s in (int(re.findall(r"B_alt_(\d+)"+TAG+".pkl",f)[0]) for f in glob.glob(f"{O}/B_alt_*{TAG}.pkl") if re.fullmatch(r"B_alt_\d+"+TAG+r"\.pkl",os.path.basename(f))))
A=[meas_halo(s) for s in S]; n=len(S); print("halos",n,S)
keys=[(z,b) for z in range(3) for b in range(3)]; w=np.array([WB[k] for k in keys]); names=["D"]+RUNS+["LIT_can","LIT_alt","Ucold_can","Ucold_alt"]
def tab(q,q2=None,dirn=False):   # per halo, per bin
    o=np.zeros((n,9))
    for i,(F,_) in enumerate(A):
        for k,(zb,b) in enumerate(keys):
            f=F[q,ZO[zb]][:,b]; g=F["D",ZO[zb]][:,b]; o[i,k]=(f[0]*f[1].conj()).real.mean() if not dirn else .5*(f[0]*g[1].conj()+f[1]*g[0].conj()).real.mean()
    return o
P={q:tab(q) for q in names}; X={q:tab(q,dirn=True) for q in names}
def agg(v): return np.r_[(v*w).sum()/w.sum(),[(v[b::3]*w[b::3]).sum()/w[b::3].sum() for b in range(3)],[(v[3*z:3*z+3]*w[3*z:3*z+3]).sum()/w[3*z:3*z+3].sum() for z in range(3)]]
def Rst(q,i): return agg(np.sqrt(np.clip(P[q][i].mean(0),0,None)/P["D"][i].mean(0)))
def Rdr(q,i): return agg(X[q][i].mean(0)/P["D"][i].mean(0))
rng=np.random.default_rng(5); I=[rng.integers(0,n,n) for _ in range(2000)]; al=np.arange(n)
f3=lambda v,e:" ".join(f"{a:.3f}+-{b:.3f}" for a,b in zip(v,e))
print("columns: all | mass 0 1 2 | z .3 .5 .7"); 
print("strength D",f3(agg(np.sqrt(P["D"].mean(0))),np.std([agg(np.sqrt(np.clip(P["D"][i].mean(0),0,None))) for i in I],0)))
for q in names[1:]: print("R   ",q,f3(Rst(q,al),np.std([Rst(q,i) for i in I],0)))
for q in names[1:]: print("dir ",q,f3(Rdr(q,al),np.std([Rdr(q,i) for i in I],0)))
print("bin by bin R (z.3 m0..2, z.5, z.7)"); [print("  ",q,np.sqrt(np.clip(P[q].mean(0),0,None)/P["D"].mean(0)).round(3)) for q in names[1:]]
print("per halo strength D (all bins)",[round(float(np.sqrt(max(agg(P['D'][i])[0],0))),3) for i in range(n)])
for q in names[1:]: print("  per-halo R",q,[round(float(np.sqrt(max(agg(P[q][i])[0],0)/max(agg(P['D'][i])[0],1e-9))),2) for i in range(n)])
if n>5:
  print("leave-one-out range"); [print("  ",q,"%.3f .. %.3f"%(min(v),max(v))) for q in names[1:] for v in [[Rst(q,np.delete(al,i))[0] for i in al]]]
for q in RUNS:
    print("offset kpc",q,[("z%.1f"%z,"median %.1f max %.1f"%(np.median(v),max(v))) for z in ZO for v in [[a[1][q,z][0] for a in A]]],"cold share <104.5 (all pull / stars only):",[(round(np.mean([a[1][q,z][1] for a in A]),3),round(np.mean([a[1][q,z][2] for a in A]),3)) for z in ZO],"M200 med",["%.2e"%np.median([a[1][q,z][3] for a in A]) for z in ZO])
print("M200 D med",["%.2e"%np.median([a[1]["D",z] for a in A]) for z in ZO])
