"""a0 with the feedback response of Di Cintio 2014; how many of the choices land near the sky."""
from rev1c import *; from lik import dc14; import json
for rel in list(REL)+['mandelbaum16_blue']:
    lM=np.interp(ls,sgrid,halo_of_star(rel)[0]); lc=np.interp(lM,lm,cmodel('diemer19'))
    x=np.concatenate([(v+dc14(q,m,k,s-m))/q for v,q,m,k,s in zip(vb,r,lM,lc,ls)])*ACC; a,sc=fit_a0(b,x); print('DC14 %-18s a0 %.2e ratio %.2f rms about form B %.3f'%(rel,a,a/1.132e-10,sc))
R_=json.load(open('rev1.json')); q=[x for x in R_ if x['how']=='count' and x['U']==.5 and x['c']=='diemer19']
for con in(0,1): z=[x['ratio'] for x in q if x['con']==con]; print('contraction',con,sorted(np.round(z,2)),'within 10 per cent of the sky:',sum(abs(np.array(z)-1)<.1),'of',len(z))
