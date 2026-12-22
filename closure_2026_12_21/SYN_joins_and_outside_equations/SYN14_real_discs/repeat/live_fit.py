"""usage: live_fit.py footing forecast|mock|real [n mocks or flips]. Cases: slope 0.5 live, slope 1 rigid and live (round main route),
and the same two live cases from the flat-disc response (live2d.py)."""
from bend import *; import bend, fit as F, sys
foot,mode=sys.argv[1:3]; N=int(sys.argv[3]) if len(sys.argv)>3 else 100; out=os.environ["SYN14R_OUT"]; here=os.path.dirname(os.path.abspath(__file__)); tag="" if NREACH==8 else "_n%d"%NREACH
D=[np.load(out+"/dA%s_%s_%d.npz"%(tag,foot,p)) for p in (0,1)]; h=np.zeros((len(own),)+D[0]["h"].shape[1:])
for d in D: h[d["idx"]]=d["h"]
L=np.load(out+"/live_%s.npz"%foot); FL=[np.load(out+"/flat_%d.npz"%p) for p in (0,1)]; k=0 if foot=="canonical" else 2
flat={}
for g in ("g0.5","g1"):
    q=np.zeros((len(own),7)); 
    for d in FL: q[d["ix"]]=d[g]
    flat[g]=q
psf=np.clip(m["S2_mf_fid"]/m["S2_mf_nopsf"],0,1.5)[rows]; dA,dS=h[:,:,1].mean(1),h[:,:,1].std(1)
rr=np.geomspace(1e-5,3,3000); mu1=lambda x:np.log1p(x)-x/(1+x)
hold={"05":np.array([(GM*Mcold(i,rr)/rr**2).max() for i in range(len(own))]),"1":np.array([(GM*M200[i]*mu1(rr/rs[i])/mu1(R200[i]/rs[i])/rr**2).max() for i in range(len(own))])}
C={"rigid_05":L["g0.5"][:,0],"live_05":L["g0.5"][:,1],"rigid_1":L["g1"][:,0],"live_1":L["g1"][:,1],"flat_05":flat["g0.5"][:,k],"flat_1":flat["g1"][:,k]}
def bal(a): return (a[:,4]-a[:,6])/(1-a[:,6])
good={}
for c in C:
    s_="05" if c.endswith("05") else "1"; g=np.abs(dA)*(1-FB)<hold[s_]; G="g0.5" if s_=="05" else "g1"
    if c.startswith("live"): g&=np.abs(bal(L[G])-1)<.01
    if c.startswith("flat"): g&=np.abs(flat[G][:,4]-1)<.03
    good[c]=g&np.isfinite(C[c])
pack={"idx":np.arange(len(own))}
for c in C: pack["w1_"+c]=C[c]*psf*dA; pack["s_"+c]=np.abs(C[c]*psf)*dS; pack["used_"+c]=good[c]
w=m["w1_mf_r"][rows]; e=m["w1_mf_err_r"][rows]; cnt=s["cnt"][s["gid"][own]]; th=m["th50"][rows]; b4=np.digitize(th,np.percentile(th,[25,50,75]))
if os.environ.get("SYN14R_TRIM"):                    # control: top 1 per cent of |forecast| out, per case
    for c in C: ff=np.abs(pack["w1_"+c]); good[c]=good[c]&(ff<np.percentile(ff[good[c]],99))
sel={"all":cnt>0,"groups of 5 or more":cnt>=5,"lone":cnt==1}; rng=np.random.default_rng(77); pc=lambda a:"%.3g / %.3g / %.3g"%tuple(np.percentile(a,[16,50,84]))
only=sys.argv[4].split(",") if len(sys.argv)>4 else None
cases=("live_05","rigid_1","live_1","flat_05","flat_1","rigid_05") if NREACH==8 else ("live_05","flat_05")
if only: cases=only
if mode=="forecast":
    if NREACH==8: np.savez(os.path.join(here,"repeat_live_%s.npz"%foot),**pack)
    print("==",foot,"n",NREACH,"draws",h.shape[1],"median |dA axis| %.3g"%np.median(np.abs(dA)))
    for c in C:
        r=C[c]/C["rigid_05" if c.endswith("05") else "rigid_1"]; g=good[c]; print("%-9s live/rigid bend"%c,pc(r[g]),"; larger than rigid in",(r[g]>1).sum(),"; negative in",(C[c][g]<0).sum(),"; left out",(~g).sum(),"(halo cannot hold:",(np.abs(dA)*(1-FB)>=hold["05" if c.endswith("05") else "1"]).sum(),"); |forecast w1|",pc(np.abs(pack["w1_"+c][g])))
elif mode=="mock":
    for c in cases:
        for n,q in sel.items():
            g=q&good[c]; f,sp=pack["w1_"+c][g],pack["s_"+c][g]
            for A in (0.,1.):
                R=[]
                for _ in range(N):
                    y=w[g]*rng.choice([-1,1],g.sum())+A*(f+sp*rng.normal(size=g.sum())); x,se,_=F.run(y,e[g],f,sp,b4[g]); R.append((x[0],se))
                R=np.array(R); sd=R[:,0].std(ddof=1); print("mock %-8s %-20s put in %.0f: mean A %.4f +- %.4f, scatter %.4f, stated %.4f, scatter/stated %.2f +- %.2f"%(c,n,A,R[:,0].mean(),sd/N**.5,sd,R[:,1].mean(),sd/R[:,1].mean(),sd/R[:,1].mean()/(2*N)**.5),flush=True)
else:
    for c in cases:
        for n,q in sel.items():
            g=q&good[c]; x,se,sf=F.run(w[g],e[g],pack["w1_"+c][g],pack["s_"+c][g],b4[g],N,rng); fl=F.run.flips
            print("REAL n%d %-8s %-20s n %4d  A %.4f +- %.4f (likelihood %.4f, flips %.4f; flips, middle 68 per cent %.4f)  (0.55-A)/error %.1f"%(NREACH,c,n,g.sum(),x[0],max(se,sf),se,sf,(np.percentile(fl,84)-np.percentile(fl,16))/2,(.55-x[0])/max(se,sf)),flush=True)
