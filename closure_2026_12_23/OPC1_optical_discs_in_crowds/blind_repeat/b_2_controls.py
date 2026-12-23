"""Controls of section 5 on shuffled misses only. No real slope is printed."""
from b_common import *
import sys,json
foot=sys.argv[1]; a0=A0[foot]; Q=samples(); rng=np.random.default_rng(77); base={}
for nm,q in Q.items():
    o=prep(nm,q["t"],raw(nm,q["t"],a0)); base[nm]=o; m=q["use"]&o.keep
    print(foot,nm,"after the cut: used %d lone %d companions %d; middle spread %.3f"%(m.sum(),(m&q["lone"]).sum(),(m&q["comp"]).sum(),np.median(o.sig[m])))
def one(mode,cub=None):
    f={}
    for nm,q in Q.items():
        o=base[nm]; g=decile(o.D); p=shuf(g,rng); fake=o.fit+o.sig*(o.r/o.sig)[p]; use=q["use"]
        y=np.where(use,q["y"],0)
        if mode=="slope": fake=fake+(F_OPT if nm=="optical" else F_RAD)*y
        if mode=="step": fake=fake-0.02*(q["comp"]&use)
        s=prep(nm,q["t"],fake)
        f[nm]=(fit(s,use&q["lone"],[q["y"]],None,60),fit(s,use&(q["lone"]|q["comp"]),[q["comp"]*1.,q["y"]],None,60),fit(s,use,[q["y"]],None,60))
    br=join([f["fashi"][0],f["alfalfa"][0]]); bo=f["optical"][0]; P=join([br,bo],0,[F_RAD,F_OPT])
    return [br.val[0],bo.val[0],P.val[0],join([f["fashi"][1],f["alfalfa"][1]]).val[0],f["optical"][1].val[0],join([f["fashi"][2],f["alfalfa"][2]]).val[0],f["optical"][2].val[0]]
nam=["b radio","b optical","P","step radio","step optical","a radio","a optical"]; res={}
want={"none":[0]*7,"slope":[F_RAD,F_OPT,1,0,0,F_RAD,F_OPT],"step":[None,None,None,-.02,-.02,None,None]}
for mode in ("none","slope","step"):
    st=rng.bit_generator.state if mode=="none" else st; rng.bit_generator.state=st     # same shuffles for each mode
    R=np.array([one(mode) for _ in range(40)]); res[mode]=dict(mean=R.mean(0).tolist(),sd=R.std(0,ddof=1).tolist()); R0=R if mode=="none" else R0
    for i,n in enumerate(nam):
        if want[mode][i] is None: continue
        me=R[:,i].std(ddof=1)/40**.5; x=R[:,i].mean(); w=want[mode][i]; ex="" if w==0 else " back/planted %.3f; with the same shuffles without plant taken off %.3f"%(x/w,(R-R0)[:,i].mean()/w)
        print(f"{foot} {mode:6s}{n:13s} mean {x:+.4f} +- {me:.4f} (scatter {R[:,i].std(ddof=1):.4f}) want {w}{ex}")
json.dump(res,open(os.path.join(HERE,f"b_2_controls_{foot}.json"),"w"),indent=1)
