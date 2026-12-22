"""SHO40: the tipped cloud on the 33 galaxies outside SPARC gathered by lane R5 (R5_new_galaxies/, sample and cuts frozen there before any speed was fitted). Same mass models, fit and samples as r5_fit.py; one more law.
s40_new.py check | run     check = three SPARC galaxies of set A through R5's route against this lane's own tables (no new galaxy touched). run is refused unless the criteria are committed."""
import sys,os,json,numpy as np, s40_core as C; sys.path.insert(0,os.path.join(C.L,"R5_new_galaxies"))
import r5_fit as R, sho23_field as SF
F,O,H,FL=C.F,C.O,C.H,C.FLOOR; m_=sys.argv[1]; _t={}
def table(x):
    if x["n"] not in _t:
        f=os.path.join(H,"cache","new_"+x["n"]+".npz")
        if not os.path.exists(f): m=SF.Model(dict(R=x["R"],sb=x["sb"],Rd=x["Rd"],b=x["bb"],g=x["vg"],d=np.ones(len(x["R"])),h=x["h"],S0=x["S0"],MHI=x["MHI"])); np.savez(f,**C.solve(m,x["Rd"]))
        _t[x["n"]]=dict(np.load(f))
    return _t[x["n"]]
VAR=("tipped","rate"); TABS=[R.act,R.settle]+[(lambda x,v=v:table(x)[v]) for v in VAR]+[R.ordi]; LAW=dict(round=[0.,0.,0.,0.,1.],action=[1.,0.,0.,0.,1.],settling=[0.,1.,0.,0.,1.],tipped=[0.,0.,1.,0.,1.],rate=[0.,0.,0.,1.,1.])
def judge(X,z,la=None):
    S=F.build([x["n"] for x in X],tabs=TABS,cut=R.ZON[z],blur=False); o=dict(each={},a0={}); 
    for l,A in LAW.items(): r=F.fit(S,A=A,q=None,la=la,nb=2); o["each"][l]=[float(v) for v in r["each"]]; o["a0"][l]=float(np.exp(r["p"]["la"])*1e10); o.update(names=r["names"],pts=r["pts"])
    return o
if m_=="check":
    raw={x["name"]:x for x in SF.rows()}; NN=[n for n in F.names("A") if len(raw[n]["R"])>15][:3]; X=[]
    for n in NN:
        r=raw[n]; x=dict(name=n+"_chk",n=n+"_chk",smp="things",D=r["D"],sD=F.NM[n]["sD"],inc=F.NM[n]["inc"],ei=F.NM[n]["ei"],Rd=r["Rd"],R=r["R"],V=r["V"],e=r["e"],dat=np.ones(len(r["R"]),bool),sb=r["sb"],vg=r["g"],bb=r["b"],MHI=r["MHI"],h=r["h"],S0=r["S0"],lh=F.NM[n]["lh"],dd=r["d"]); y=R.ready(x)
        C._one(n); a=C.tab("tipped")(F.NM[n]); b=table(y)["tipped"]; print(n,"largest difference in ln g between the two routes:",f"{np.nanmax(abs(a-b)):.1e}")
else:
    C.guard("X"); X=R.sample(); out={}
    from s40_test import st,fmt
    for z in R.ZON:
        for nm,la in (("free",None),("can",F.L0),("alt",F.LALT)):
            o=judge(X,z,la); out[f"{z}|{nm}"]=o; print(f"{z}, a0 {nm}: {len(o['names'])} gal {o['pts']} pts | tipped over settling {fmt(st(o,'settling','tipped'))} | tipped over round {fmt(st(o,'round','tipped'))} | tipped over action {fmt(st(o,'action','tipped'))} | settling over round {fmt(st(o,'round','settling'))} | rate over round {fmt(st(o,'round','rate'))} | a0 {o['a0']['tipped']:.2f} | best over round {', '.join(st(o,'round','tipped')['best'])}",flush=True)
    json.dump(out,open(os.path.join(H,"parts","new.json"),"w"))
