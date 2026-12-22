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
np.savez(here+"/part_%s.npz"%foot,**{foot+"_"+r:med[:,a] for a,r in enumerate(RN)},**{foot+"_"+r+"_along":H[:,a,:,1].mean(1) for a,r in enumerate(RN)},**{foot+"_"+r+"_ncov":(NC[:,a]>0).mean(1) for a,r in enumerate(RN)})
print("==",foot,"q 16/50/84",np.round(np.percentile(q,[16,50,84]),3),"beyond B table:",(q<.01).sum(),(q>100).sum(),"; below 0.3:",(q<.3).sum())
rng=np.random.default_rng(1616)
for a,r in enumerate(RN):
    cf=(NC[:,a]>0).mean(1); half=cf>=.5; good=med[:,a]<.2*law3; mm=med[half,a]/A0[foot]
    cp=T[:,a][NC[:,a]>0]/A0[foot]
    print("-- %s: covered in >=half of draws %d, in any %d, mean per draw %.0f; median pull of covered/a0 %.4f (16/84 %.4f %.4f) = %.3g m/s2; per covered draw %.4f; ditto over law at 3Rd %.3f; taken out %d; covered left %d"%(r,half.sum(),(cf>0).sum(),(NC[:,a]>0).sum(0).mean(),np.median(mm),*np.percentile(mm,[16,84]),np.median(mm)*A0[foot],np.median(cp),np.median((med[:,a]/law3)[half]),(~good).sum(),(half&good).sum()))
    pal,pas=H[:,a,:,1].mean(1)/A0[foot],H[:,a,:,1].std(1)/A0[foot]; W=[]
    for h in (.1,.2,.3):
        c=Bq(h)*psf; f,sp=c*pal,np.abs(c)*pas; gg=good
        def go(gg,f,sp,nf):
            x,se,sf=F.run(w[gg],e[gg],f[gg],sp[gg],b4[gg],nf,rng); S=np.nanmax([se,sf]); return x[0],S,se,sf
        A,S,se,sf=go(good,f,sp,400); p,dd=.55/S,(.55-A)/S
        word="NO POWER" if p<3 else "RULED OUT" if dd>=5 else "STRAINED" if dd>=3 else "SEEN" if A/S>=5 and .55<=A<=1.8 else "NOT DECIDED"; W.append((p,dd,word))
        print("  h %.1f A %+.3f +- %.3f (lik %.3f flips %.3f) 0.55/err %.1f (0.55-A)/err %.1f %s  max|f| %.3g"%(h,A,S,se,sf,p,dd,word,np.abs(f[good]).max()),flush=True)
        if h==.1:
            af=np.abs(f); nz=good&(af>0); x=go(good&~(nz&(af>np.percentile(af[good],99))),f,sp,200); print("     top 1%% out: A %+.3f +- %.3f, (0.55-A)/err %.1f"%(x[0],x[1],(.55-x[0])/x[1]))
            tp=H[:,a,:,0]/A0[foot]; x=go(good,c*tp.mean(1),np.abs(c)*tp.std(1),200); print("     turned 90: %+.3f +- %.3f"%x[:2]); k=rng.permutation(n); x=go(good,f[k],sp[k],200); print("     wrong disc: %+.3f +- %.3f"%x[:2],flush=True)
            for At in (0.,1.):
                R=[]
                for _ in range(40):
                    y=w[good]*rng.choice([-1,1],good.sum())+At*(f[good]+sp[good]*rng.normal(size=good.sum())); x,se,_=F.run(y,e[good],f[good],sp[good],b4[good]); R.append((x[0],se))
                R=np.array(R); print("     mock %g: mean %+.3f +- %.3f scatter %.3f stated(lik) %.3f"%(At,R[:,0].mean(),R[:,0].std()/40**.5,R[:,0].std(ddof=1),np.mean(R[:,1])),flush=True)
