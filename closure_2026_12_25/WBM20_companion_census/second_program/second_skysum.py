"""WBM20, second program: what the made-up skies give back. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import glob, numpy as np, second_fit as F, os, collections
G=collections.defaultdict(list)
for f in sorted(glob.glob(os.path.join(F.DAT,'second_sky_*.npz'))):
    p=os.path.basename(f)[11:-4].split('_'); z=np.load(f); G[p[0],'_'.join(p[2:-1]),p[1]].append((z['t'],z['er']))
print('made-up skies: footing, case, truth: beta back (mean +- its error), scatter of one sky, error stated by the fit; fs back; mean A; c')
for k in sorted(G):
    t=np.array([a[0] for a in G[k]]); e=np.array([a[1] for a in G[k]]); n=len(t); print('%-3s %-12s truth %s n=%2d: beta %6.3f +- %.3f, scatter %.3f, stated %.3f; fs %s; A %.3f; c %.3f'%(k[0],k[1],k[2],n,t[:,0].mean(),t[:,0].std(ddof=1)/np.sqrt(n) if n>1 else 0,t[:,0].std(ddof=1) if n>1 else 0,e[:,0].mean(),t[:,6:10].mean(0).round(2),t[:,1:5].mean(),t[:,14].mean()))
