"""Put the pieces together once; choices are explained in NOTE.md."""
import json, numpy as np
from pop import local, survey, HOLD, rng
n=200000; N=lambda m,s: rng.normal(m,s,n)
#        stack outer flattening, its scatter/doubt ; blur correction ; turning-error correction
IN={'10.0-10.5':(.147,.09,1.09,1.10),'10.5-11.0':(.158,.09,1.06,1.10),'11.0-11.5':(.205,.12,1.04,1.07)}
out={}
for c,(S,sS,bl,tu) in IN.items():
    el=local(c); es,_,_=survey(c,.08); cut=lambda e: e[e<.7].mean()
    u=rng.random(n)                                        # 0 = SDSS fits, 1 = lensing survey
    e1=(1-u)*el.mean()+u*es.mean(); e2=(1-u)*(el**2).mean()+u*(es**2).mean(); ec=(1-u)*cut(el)+u*cut(es)
    m=S*np.exp(N(0,sS))*N(bl,.03)*np.exp(N(np.log(tu),.08))*N(.97,.02)*N(1,.04)   # <e_out> along the inner axis
    m=m*N(1,.07)                                           # redshift / isolation / type mix
    w=N(.6,.25).clip(0,1); A=m/ec; B=m*e1/e2; F=w*A+(1-w)*B
    lo,md,hi=np.percentile(F,[16,50,84]); out[c]={'F':round(md,2),'lo':round(lo,2),'hi':round(hi,2)}
    print(c,'m %.3f  F if outer scales with inner: %.2f ; if unrelated: %.2f'%(np.median(m),np.median(A),np.median(B)),out[c],
      'corr with u %.2f w %.2f m %.2f'%tuple(np.corrcoef(F,v)[0,1] for v in (u,w,m)))
    print('   u=0: %.2f/%.2f  u=1: %.2f/%.2f'%(np.median(m)/cut(el),np.median(m)*el.mean()/(el**2).mean(),np.median(m)/cut(es),np.median(m)*es.mean()/(es**2).mean()))
json.dump(out,open('F.json','w'),indent=1)
