"""which discs carry the word; h 0.1. Same arguments as fitA.py"""
"""usage: fitA.py <SYN14 repeat> <SYN15 repeat> footing [mock]"""
import sys,re,os; sys.path.insert(0,sys.argv[1]); from common import *; import fit as F
np.seterr(all="ignore"); foot=sys.argv[3]; here=os.path.dirname(os.path.abspath(__file__)); RN=["own","either","group"]
s=np.load(DATA+"/sources.npz"); own,rows,dD,Mb,gid,cnt=(s[k] for k in "own rows dD Mb gid cnt".split()); m=np.load(DATA+"/measurement/measurement/new_w1.npz")
Rd=m["th50"][rows].astype(float)/206264.806*dD/0.941; q=GM*Mb[own]/Rd**2/A0[foot]; psf=np.clip(m["S2_mf_fid"]/m["S2_mf_nopsf"],0,1.5)[rows]
B={}
for l in open(sys.argv[2]+"/table.out"):
    r=re.match(r"q (\S+) h (\S+) ampl.* B (\S+) sym",l)
    if r: B[float(r[2]),float(r[1])]=float(r[3])
for l in open(here+"/low.out"):
    r=re.match(r"q (\S+) h (\S+) unshielded, 2-D load (\S+),",l)
    if r: B[float(r[2]),float(r[1])]=float(r[3])
def Bq(h): k=sorted(x[1] for x in B if x[0]==h); return -np.exp(np.interp(np.log(q),np.log(k),[np.log(-B[h,x]) for x in k]))
D=[np.load(here+"/cov_%s_%d.npz"%(foot,p)) for p in range(3)]; n=len(own); H=np.zeros((n,3,24,3)); NC=np.zeros((n,3,24),int)
for d in D: H[d["idx"]]=d["h"]; NC[d["idx"]]=d["nc"]
N=GM*Mb[own]*(1-4*np.exp(-3))/(3*Rd)**2; law3=N/2+np.sqrt(N*N/4+N*A0[foot])
w,e=m["w1_mf_r"][rows],m["w1_mf_err_r"][rows]; th=m["th50"][rows]; b4=np.digitize(th,np.percentile(th,[25,50,75])); T=np.linalg.norm(H,axis=3); med=np.median(T,2)
(lambda *a,**k:0)(here+"/part_%s.npz"%foot,**{foot+"_"+r:med[:,a] for a,r in enumerate(RN)},**{foot+"_"+r+"_along":H[:,a,:,1].mean(1) for a,r in enumerate(RN)},**{foot+"_"+r+"_ncov":(NC[:,a]>0).mean(1) for a,r in enumerate(RN)})
(lambda *a:0)("==",foot,"q 16/50/84",np.round(np.percentile(q,[16,50,84]),3),"beyond B table:",(q<.01).sum(),(q>100).sum(),"; below 0.3:",(q<.3).sum())

rng=np.random.default_rng(99); c=Bq(.1)*psf; print("==",foot)
def go(g,f,sp):
    x,se,sf=F.run(w[g],e[g],f[g],sp[g],b4[g],150,rng); S=max(se,sf); return "A %+.3f +- %.3f  0.55/err %.1f  (0.55-A)/err %.1f"%(x[0],S,.55/S,(.55-x[0])/S)
for a,r in enumerate(RN):
    cov=NC[:,a]>0; cf=cov.mean(1); al=H[:,a,:,1]/A0[foot]; f=c*al.mean(1); sp=np.abs(c)*al.std(1); good=med[:,a]<.2*law3
    mc=np.array([np.median(T[i,a][cov[i]]) if cov[i].any() else 0 for i in range(n)]); info=f*f/(1.3e-3**2+e**2+(.55*sp)**2)*good; o=np.argsort(-info)
    print("--",r,": information shares of the first 1,3,10,30 discs",np.round(np.cumsum(info[o])[[0,2,9,29]]/info.sum(),2),"; effective number %.1f"%(info.sum()**2/(info**2).sum()))
    for i in o[:6]: print("    disc %4d q %.3f covered %.2f median pull/law3Rd %.3f (when covered %.3f) forecast %+.4f +- %.4f measured %+.4f +- %.4f"%(i,q[i],cf[i],med[i,a]/law3[i],mc[i]/law3[i],f[i],sp[i],w[i],e[i]))
    g2=mc<.2*law3; print("   cut on pull when covered (left out %d, covered-half left %d): "%((~g2).sum(),(g2&(cf>=.5)).sum()),go(g2,f,sp))
    for k in (1,3,10): g=good.copy(); g[o[:k]]=False; print("   without the %d discs that count most: "%k,go(g,f,sp))
    print("   q below 0.3 read as 0.3: ",go(good,f*np.minimum(1,(q/.3)**.6),sp*np.minimum(1,(q/.3)**.6)),flush=True)
