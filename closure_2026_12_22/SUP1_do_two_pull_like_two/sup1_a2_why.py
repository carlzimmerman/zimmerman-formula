import os,sys,numpy as np
import os.path as p; T=p.join(p.dirname(p.abspath(__file__)),"..","..","_external_data","sup1_a2","") ; L="/closure_2026_12_22/SUP1_do_two_pull_like_two"; R={}
for m in("old","new"):
    os.chdir(T+m+"_pool"+L); sys.path.insert(0,os.getcwd()); sys.modules.pop("sup1_grade",None); import sup1_grade as G; sys.path.pop(0); s=G.Sums("2"); R[m]=(G,s,s.w(range(5)))
Go,so,wo=R["old"]; Gn,sn,wn=R["new"]
key=lambda C:[(round(a,7),round(b,7)) for a,b in zip(C["ra"],C["dec"])]
ko,kn=key(Go.C),key(Gn.C); io=np.array([k in set(kn) for k in ko]) if 0 else np.isin(np.array([hash(k) for k in ko]),np.array([hash(k) for k in kn])); jn=np.isin(np.array([hash(k) for k in kn]),np.array([hash(k) for k in ko]))
print("pairs in both",io.sum(),jn.sum(),"only old",(~io).sum(),"only new",(~jn).sum())
q=lambda G,s,w,a,b:( (s.pair(a)@w)/(s.summ(b)@w))
for nm,(G,s,w),c in(("old",R["old"],io),("new",R["new"],jn)):
    x=q(G,s,w,c,c); print(nm,"common pairs only Q %.3f +- %.3f"%(x[0],G.je(x[1:])), "pair %.3f sum %.3f (weighted)"%((s.pair(c)@w)[0]/w.sum(),(s.summ(c)@w)[0]/w.sum()), "all: pair %.3f sum %.3f"%((s.pair(G.ALL)@w)[0]/w.sum(),(s.summ(G.ALL)@w)[0]/w.sum()))
# per-draw sums, by member mass
for m in("old","new"):
    G,s,w=R[m]; print(m,"sum by draw",np.round([(s.summ(G.ALL,[i for i in range(20*d,20*d+20)])@w)[0]/w.sum() for d in range(5)],2))
so_=np.unique(Go.C["sid"]); sn_=np.unique(Gn.C["sid"]); print("singles in both %d, only old %d, only new %d"%(len(np.intersect1d(so_,sn_)),len(np.setdiff1d(so_,sn_)),len(np.setdiff1d(sn_,so_))))
