"""D1: real set A with all deterministic effects at their published size taken out together, and with the adverse set. python3 d1_all.py"""
import json,os,d1_core as D,d1_effects as E,d1_real as Q,d1_false as X
P=E.tot(*X.PUB[:7]); U=[n for n in D.N if n!="UGC00731"]; o={}
for nm,A in (("published sizes, round",0.),("published sizes, action",1.)):
    V=Q.corr(P,A)
    for g,l in ((None,""),(U,", without UGC 731")): r=o[nm+l]=D.ana(V=V,gal=g,sams=D.SAM,nb=600); print(f"{nm+l:44s}"+"  ".join(f"{z} {v['A'][0]:+.2f} +- {v['A'][1]:.2f} a0 {2.71828**v['la'][0]*1e10:.2f}" for z,v in r.items()),flush=True); D.log([(z,*v["A"],f"-2lnL {v['f']:.1f}") for z,v in r.items()],"real set A, all together",nm+l)
json.dump(o,open(os.path.join(D.HERE,"parts","all.json"),"w"))
