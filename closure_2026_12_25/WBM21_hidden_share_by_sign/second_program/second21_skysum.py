"""WBM21, second program: what the made-up skies give back. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import glob, os, collections, numpy as np, second21_fit as S
G=collections.defaultdict(list)
for f in sorted(glob.glob(os.path.join(S.DAT,'second21_sky_*.npz'))):
    p=os.path.basename(f)[13:-4].split('_'); z=np.load(f); G[p[0],'_'.join(p[2:-1]),p[1]].append((z['t'],z['er'],z['chk']))
print(__doc__.strip()); print('footing, hidden stars the sky was made with, truth: beta back, scatter of one sky, stated; mean A; r; d1; d3')
for k in sorted(G):
    t=np.array([a[0] for a in G[k]]); e=np.array([a[1] for a in G[k]]); n=len(t); s=t[:,0].std(ddof=1) if n>1 else 0; print('%-3s %-11s truth %s n=%2d: beta %6.3f +- %.3f, scatter %.3f, stated %.3f; A %.3f; r %s; d1 %.2f; d3 %.2f'%(k[0],k[1],k[2],n,t[:,0].mean(),s/np.sqrt(n),s,e[:,0].mean(),t[:,1:5].mean(),t[:,10:12].mean(0).round(2),t[:,13].mean(),t[:,17].mean()))
