import numpy as np,sys
sys.argv=sys.argv
from lib import *
s=int(sys.argv[1]) if len(sys.argv)>1 else 1
g,e=load(s); b=background(g,e); ok=b['n']>=20; p=patches(g)
print('set',s,'galaxies',len(ok),'with >=20 empties',ok.sum(),'red',(ok&g['red']).sum(),'patch sizes min/max',np.bincount(p).min(),np.bincount(p).max())
print('mean exposure at galaxies',g['tx'][ok].mean(),'share of empties flagged per ring',np.round(b['fe'].mean(0),5),'share of all galaxies flagged',np.round(b['fg'][ok].mean(0),5))
for col in(True,False):
  for nm,qq in GROUPS:
    sel=ok&np.isin(g['q'],qq); w=weights(g['m'],g['red'],sel)*(g['red']==col); k=np.where(w>0)[0]; W=w[k][:,None]; C,E,fl=g['C'][k],g['E'][k],b['fg'][k]
    Xa=C-b['Ba'][k]; Xb=(C-b['Bb'][k]); t=g['tx'][k]; pp=p[k]
    print('\n','RED' if col else 'BLUE',nm,'n',len(k),'sum w %.1f'%W.sum(),'<z> %.3f <logM> %.3f <t> %.1f s'%tuple(np.average(v,weights=w[k]) for v in(g['z'][k],g['m'][k],t)),'mean bkg counts per ring',np.round(np.average(b['Ba'][k],axis=0,weights=w[k]),3))
    def fa(m): return (W*Xa)[m].sum(0)/W[m].sum()
    def fr(m): u=~fl[m]; return (W[m]*Xb[m]*u).sum(0)/(W[m]*u).sum(0)
    tm=np.average(t,weights=w[k]); al=np.ones(len(k),bool)
    a,ea=fa(al),jk(fa,pp); r,er=fr(al),jk(fr,pp)
    pois=np.sqrt((W**2*C).sum(0))/W.sum()
    print('  (a) all   ',' '.join('%8.4f+-%.4f'%x for x in zip(a,ea)),' | per 135 s',' '.join('%8.4f+-%.4f'%x for x in zip(a*135/tm,ea*135/tm)),'| pure Poisson err',np.round(pois,4))
    print('  (b) rest  ',' '.join('%8.4f+-%.4f'%x for x in zip(r,er)),' | per 135 s',' '.join('%8.4f+-%.4f'%x for x in zip(r*135/tm,er*135/tm)))
    phi=(W*fl).sum(0)/W.sum(); fe=np.array([ (w[e['i']]*b['fe'][:,j]).sum()/w[e['i']].sum() for j in range(4)])
    print('  (b) apart: n',fl.sum(0),'weight share',np.round(phi,5),'share among own empties',np.round(fe,5),'summed counts',(C*fl).sum(0).astype(int),'summed bkg',np.round((b['Bb'][k]*fl).sum(0),1))
