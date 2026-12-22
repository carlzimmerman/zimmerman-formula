"""SYN16's blind second fit (repeat/fitA.py, another author) for CLF2: halos end at R_3, tail at mu_K, CLF1's two cuts on strong pulls; the weaker word counts. usage: fit2.py <SYN14 repeat> <SYN15 repeat> footing index_of_mu nparts"""
import sys,re,os; sys.path.insert(0,sys.argv[1]); from common import *; import fit as F
np.seterr(all="ignore"); foot=sys.argv[3]; here=os.path.dirname(os.path.abspath(__file__)); RN=["own"]; k=sys.argv[4]; NP=int(sys.argv[5]); SC=os.environ["CLF2_SCRATCH"]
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
MU=(0,2,6.3)[int(k)]; D=[np.load(SC+"/cov2_%s_%d.npz"%(foot,p)) for p in range(NP)]; n=len(own); H=np.zeros((n,3,24,3)); NC=np.zeros((n,3,24),int)
for d in D: H[d["idx"]]=d["h"]; H[d["idx"],0]+=d["tail"][:,:,int(k)]; NC[d["idx"]]=d["nc"]
N=GM*Mb[own]*(1-4*np.exp(-3))/(3*Rd)**2; law3=N/2+np.sqrt(N*N/4+N*A0[foot])
w,e=m["w1_mf_r"][rows],m["w1_mf_err_r"][rows]; th=m["th50"][rows]; b4=np.digitize(th,np.percentile(th,[25,50,75])); T=np.linalg.norm(H,axis=3); med=np.median(T,2)
np.savez(SC+"/second2_%s_%s.npz"%(foot,k),med=np.array([np.median(x[y]) if y.any() else 0 for x,y in zip(T[:,0],NC[:,0]>0)]),ncov=(NC[:,0]>0).mean(1))
print("==",foot,"q 16/50/84",np.round(np.percentile(q,[16,50,84]),3),"beyond B table:",(q<.01).sum(),(q>100).sum(),"; below 0.3:",(q<.3).sum())
rng=np.random.default_rng(1616); ORD=["NO POWER","NOT DECIDED","STRAINED","RULED OUT"]; ws=[]; cv=NC[:,0]>0; g=T[:,0]; lim=.2*law3
mc=np.maximum(np.array([np.median(x[y]) if y.any() else 0 for x,y in zip(g,cv)]),np.median(g,1)); fine=g<lim[:,None]; print("mu_K",MU,": covered in >=half of draws",int((cv.mean(1)>=.5).sum()),"in any",int(cv.any(1).sum()),"; median pull per covered draw/a0 %.4f"%np.median(g[cv]/A0[foot]))
for nm,m,good in (("cut (i)",np.ones_like(fine),mc<lim),("cut (ii)",fine,fine.mean(1)>=.5)):
    best=None
    for h in (.1,.2,.3):
        c=(Bq(h)*psf)[:,None]*H[:,0,:,1]/A0[foot]; nn=np.maximum(m.sum(1),1); f=(c*m).sum(1)/nn; sp=np.sqrt((np.where(m,c-f[:,None],0)**2).sum(1)/nn)
        x,se,sf=F.run(w[good],e[good],f[good],sp[good],b4[good],400,rng); S=np.nanmax([se,sf]); A=x[0]; p,dd=.55/S,(.55-A)/S; wd="NO POWER" if p<3 else "RULED OUT" if dd>=5 else "STRAINED" if dd>=3 else "NOT DECIDED"
        print("  %s h %.1f A %+.3f +- %.3f (lik %.3f flips %.3f) 0.55/err %.1f (0.55-A)/err %.1f %s; discs taken out %d"%(nm,h,A,S,se,sf,p,dd,wd,(~good).sum()),flush=True); best=(dd,wd) if best is None or dd<best[0] else best
    ws.append(best[1])
print("SECOND PROGRAM WORD %s mu_K %s: %s  (%s)"%(foot,MU,min(ws,key=ORD.index),ws))
