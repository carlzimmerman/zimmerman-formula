import sys,json; from lib2 import *
tag=sys.argv[1]; LA,LB=13.6,11.3; Mo=Model(tag); base=tag=='o199'
W=[np.einsum('nij,nj->ni',R_,Z[k])/vc[:,None] for k in 'ABCDEFGH']
print(tag,'all inside the finder and 3.5:',[int(accept(w).sum()) for w in W])
ex=[f'{l}_{p}' for l in ('can','alt') for p in (-6,-3,3,6)] if base else []
R=Mo.run(W,extra=ex); word=lambda x:'REJECTED' if x>LA else 'ALLOWED'
for k,r in zip('ABCDEFGH',R):
    c=ceiling(r['D'],LB); print(k,'ceiling %.3f | canonical %.1f %s | alt %.1f %s | gap %.3f'%(c,r['can'],word(r['can']),r['alt'],word(r['alt']),r['gap']))
    if base: print('   misfit at 1.00, 1.16, 1.32, 1.40:',np.round(np.interp([1,1.16,1.32,1.4],GRID,r['D']),1)); print('   masses -6 -3 +3 +6 per cent: ceiling',np.round([c/(1+p/100) for p in (-6,-3,3,6)],3),'canonical',np.round([r[f'can_{p}'] for p in (-6,-3,3,6)],1),'alt',np.round([r[f'alt_{p}'] for p in (-6,-3,3,6)],1))
