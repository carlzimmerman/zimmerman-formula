"""usage: main_fit.py footing mock|real [nflip]. mock: measured w1 with random signs, A = 0, 1 put in, before the real fit is opened."""
import sys,os; from bend import *; import fit as F
foot,mode=sys.argv[1:3]; NF=int(sys.argv[3]) if len(sys.argv)>3 else 1000; out=os.environ["SYN14R_OUT"]
h=np.zeros((len(own),0,3)); D=[np.load(out+"/dA_%s_%d.npz"%(foot,p)) for p in (0,1)]; h=np.zeros((len(own),)+D[0]["h"].shape[1:])
for d in D: h[d["idx"]]=d["h"]
cf=out+"/resp_%s.npy"%foot
if not os.path.exists(cf): np.save(cf,response(foot)[0])
C=np.load(cf); psf=np.clip(m["S2_mf_fid"]/m["S2_mf_nopsf"],0,1.5)[rows]
rr=np.geomspace(1e-5,3,3000); hold=np.array([(GM*Mcold(i,rr)/rr**2).max() for i in range(len(own))])   # most the halo can pull
aa=h*(1-FB)[:,None,None]; over=(np.abs(aa[:,:,1])>hold[:,None]); dA,dS=h[:,:,1].mean(1),h[:,:,1].std(1)
f,sp=C*psf*dA,np.abs(C*psf)*dS; good=np.abs(dA)*(1-FB)<hold; tot=np.linalg.norm(h,axis=2).mean(1)
w=m["w1_mf_r"][rows]; e=m["w1_mf_err_r"][rows]; cnt=s["cnt"][s["gid"][own]]; th=m["th50"][rows]
b4=np.digitize(th,np.percentile(th,[25,50,75])); pc=lambda x:"16/50/84 %.3g %.3g %.3g"%tuple(np.percentile(x,[16,50,84]))
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)),"repeat_%s.npz"%foot),idx=np.arange(len(own)),dAv=dA,dAs=dS,w1=f,w1_spread=sp)
print("==",foot,mode,"discs",len(own),"draws",h.shape[1])
print("|dA along the axis| m/s^2:",pc(np.abs(dA)),"; whole |dA|:",pc(tot),"; spread over draws:",pc(dS))
print("  groups>=5:",pc(np.abs(dA[cnt>=5])),"; lone:",pc(np.abs(dA[cnt==1])))
print("w1 per 1e-12 m/s^2 of dA:",pc(C*1e-12),"; with image loss:",pc(C*psf*1e-12)); print("|forecast w1|:",pc(np.abs(f)),"; its spread:",pc(sp))
print("dA beyond what the halo can hold: mean dA in %d discs (taken out); in some draw: %d discs"%((~good).sum(),over.any(1).sum()))
sel={"all":good,"groups of 5 or more":good&(cnt>=5),"groups of 2 to 4":good&(cnt>1)&(cnt<5),"lone":good&(cnt==1)}
rng=np.random.default_rng(1214)
if mode=="mock":
    for n in ("all","groups of 5 or more","lone"):
        g=sel[n]; k=30
        for A in (0.,1.):
            R=[]
            for _ in range(k):
                y=w[g]*rng.choice([-1,1],g.sum())+A*(f[g]+sp[g]*rng.normal(size=g.sum())); x,se,_=F.run(y,e[g],f[g],sp[g],b4[g]); R.append((x[0],se))
            R=np.array(R); print("mock %-20s put in %.0f: mean A %.3f +- %.3f, scatter %.3f, stated error %.3f, scatter/stated %.2f"%(n,A,R[:,0].mean(),R[:,0].std()/k**.5,R[:,0].std(ddof=1),R[:,1].mean(),R[:,0].std(ddof=1)/R[:,1].mean()),flush=True)
else:
    def show(n,g,f,sp,nf=NF,w=w,e=e):
        x,se,sf=F.run(w[g],e[g],f[g],sp[g],b4[g],nf,rng); S=max(se,sf) if nf else se
        print("REAL %-28s n %4d  A %.3f +- %.3f (likelihood %.3f, flips %s)  b %.2e  widths %s  outliers %.3f width %.2e"%(n,g.sum(),x[0],S,se,"%.3f"%sf if nf else "-",x[1]*1e-3,np.round(np.exp(x[2:6])*1e-3,6),1/(1+np.exp(-x[6])),np.exp(x[7])*1e-3),flush=True)
    for n,g in sel.items(): show(n,g,f,sp)
    ff=np.abs(f); show("top 1% of |forecast| out",good&(ff<np.percentile(ff[good],99)),f,sp,0)
    du=h[:,:,0]; show("turned 90 deg (along disc)",good,C*psf*du.mean(1),np.abs(C*psf)*du.std(1),0)
    q=rng.permutation(len(f)); show("forecast of a wrong disc",good,f[q],sp[q],0)
    show("i band",good&np.isfinite(m["w1_mf_i"][rows]+m["w1_mf_err_i"][rows]),f,sp,0,m["w1_mf_i"][rows],m["w1_mf_err_i"][rows])
