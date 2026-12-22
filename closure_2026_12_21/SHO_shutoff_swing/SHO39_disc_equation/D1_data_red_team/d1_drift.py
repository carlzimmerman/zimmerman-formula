"""D1: headline numbers with the random-motion term off where the published curve already contains it (DRIFT_TABLE.tsv); UGC 731 and CamB by hand. python3 d1_drift.py"""
import json,os,sys,d1_core as D,d1_effects as E,numpy as np
F=D.F; off=D.O.ord_("10",1.,0.); YES=E.DRIFT_YES; MAY=E.DRIFT_MAYBE; ZERO=lambda x:np.zeros_like(x["T"])
def head(offs,gal=None,sams=D.SAM,V=None):
    o={}
    for z in sams:
        tab=lambda x:off(x) if x["n"] in offs else D.ORD(x); S=F.build(gal or D.N,tabs=[D.T,tab],cut=D.SAM[z],V=V); q=dict(q=None); a=F.fit(S,A=[None,1.],nb=600,**q); r=F.fit(S,A=[0.,1.],nb=2,**q); c=F.fit(S,A=[1.,1.],nb=2,**q); d=np.array(c["each"])-np.array(r["each"]); i=np.argsort(-d); o[z]=dict(A=[a["val"][1],a["err"][1]],a0=float(np.exp(a["p"]["la"])*1e10),q=a["p"]["q"][0],gain=c["f"]-r["f"],n=a["n"],pts=a["pts"],best=a["f"],top=[(a["names"][k],round(float(d[k]),1)) for k in list(i[:4])+list(i[-3:])])
    return o
if __name__=="__main__":
    R={}; no=lambda *q:[n for n in D.N if n not in q]
    for nm,k in (("as quoted",dict(offs=())),("random-motion term off for the 6 already corrected",dict(offs=YES)),("off for the 6 and UGCA 442",dict(offs=YES+MAY)),("same, CamB dropped",dict(offs=YES+MAY,gal=no("CamB"))),("same, UGC 731 dropped",dict(offs=YES+MAY,gal=no("UGC00731"))),("same, CamB and UGC 731 dropped",dict(offs=YES+MAY,gal=no("CamB","UGC00731"))),("off for every galaxy",dict(offs=tuple(D.N)))):
        o=R[nm]=head(**k); print(nm)
        for z,v in o.items(): print(f"   {z:13s} A {v['A'][0]:+.2f} +- {v['A'][1]:.2f}  round over action {v['gain']:+.1f}  a0 {v['a0']:.2f} q {v['q']:+.2f}  {v['n']} gal {v['pts']} pts  largest and smallest: {v['top']}",flush=True)
        D.log([(z,*v["A"],f"round over action {v['gain']:.1f}, a0 {v['a0']:.2f}, {v['n']} gal") for z,v in o.items()],"random-motion term by galaxy",nm)
    json.dump(R,open(os.path.join(D.HERE,"parts","drift.json"),"w"),indent=1)
