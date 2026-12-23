from a1 import *
r=Run('logmean',{'sig':0.04}); r.S={k:r.setup(k) for k in r.models}; o={}
for k in r.models:
    for h in ('mad','1684','95'): o['_'.join(filter(None,k))+'|'+h]=[float(spread(r.S[k]['y'][i],h)) for i in r.idx]
    print('/'.join(filter(None,k)).ljust(14),' '.join(f"{a:.3f}/{b:.3f}/{c:.3f}" for a,b,c in zip(*[o['_'.join(filter(None,k))+'|'+h] for h in ('mad','1684','95')])))
json.dump(o,open('spreadtab.json','w'))
s=A1('logmean',emax=0.08)
for k in [('lensing',None),('count',None),('moster',None)]:
    q=int(np.argmin(s.C[k])); p=np.where(s.smin[k][q]>s.sp[k][q],(s.smin[k][q]-s.sp[k][q])**2/s.er2(s.sp[k][q]),0); print(k[0],'penalty by step at e',s.EG[q],np.round(p,1))
