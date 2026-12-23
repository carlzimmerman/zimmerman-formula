import sys; sys.path.insert(0,'.'); sys.dont_write_bytecode=True
import blq1_score as S, blq1_data as D, numpy as np
O=D.load(); Fq=S.fresh(); T={"f":"0.5*(a+b+sqrt((a+b)**2+4*abs(c0)*(A/(A+B))**c1*(a+b)))","c":[2.0,0.5]}
for p in (0.6,1.0,1.5):
    z=[]
    for s in range(4):
        W=D.twin(O,100+s,p); X=S.pack(D.twin(Fq,900+s,p)); a=S.pack([o for o in W if D.half(o["n"])==0]); h=S.pack([o for o in W if D.half(o["n"])==1]); g=[]
        for F in (S.STD["S2 the same, a times c1"],T):
            c=S.fit(F,a); r=S.res(F,c,X); g.append(np.concatenate([S.loss(F,c,h),abs(r-np.median(r))]))
        d=g[0]-g[1]; z.append(d.mean()/(d.std(ddof=1)/len(d)**.5))
    print("power",p,"true rule over S2, errors on both held-back sets:",np.round(z,1),flush=True)
