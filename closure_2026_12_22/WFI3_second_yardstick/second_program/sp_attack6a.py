"""WFI3 second program: what is masses.stellar_30kpc in this catalogue? Galaxy stars within 30 kpc, or every star within 30 kpc?"""
from sp_sims import *
import sys
C=sys.argv[1]; d=np.load(C+'/simba.npz'); a=.8389059983807089; L=147058.82352941175
ms,m3=d['ms'],np.maximum(d['ms30'],1); q=np.log10(m3/np.maximum(ms,1)); l=np.log10(np.maximum(ms,1)); cen=d['cen']
T=cKDTree(d['pos']%L,boxsize=L); big=np.where(ms>10**9)[0]; Tb=cKDTree(d['pos'][big]%L,boxsize=L); dd,ii=Tb.query(d['pos']%L,k=2); nb=np.where(ii[:,0]==0,0,0); 
self_=big[np.minimum(ii[:,0],len(big)-1)]==np.arange(len(ms)); near=np.where(self_,dd[:,1],dd[:,0])*a; jn=big[np.minimum(np.where(self_,ii[:,1],ii[:,0]),len(big)-1)]
print('log10(M within 30 kpc / galaxy mass): percentiles 5 16 50 84 95')
for lo,hi in ((9.5,10),(10,10.5),(10.5,11),(11,11.5),(11.5,13)):
    for nm,k in (('central',cen),('satellite',~cen)):
        k=k&(l>lo)&(l<=hi); print('%4.1f-%4.1f %-9s n %5d'%(lo,hi,nm,k.sum()),np.round(np.percentile(q[k],[5,16,50,84,95]),3),' share with more inside 30 kpc than the galaxy holds: by any %.2f, by over 0.1 dex %.2f'%((q[k]>1e-4).mean(),(q[k]>.1).mean()))
k=(l>9.5)&(near<30); print('galaxies above 10^9.5 with another above 10^9 within 30 kpc:',k.sum(),' median log ratio',np.median(q[k]).round(3))
k2=k&(ms[jn]>3*ms); print('  of these, neighbour over 3 times heavier:',k2.sum(),' median of log10(M30 of the light one / M30 of the heavy neighbour)',np.median(np.log10(m3[k2]/m3[jn[k2]])).round(3),' median M30 / own mass',np.median(10**q[k2]).round(2))
k=(l>9.5)&(near>100); print('isolated (no other within 100 kpc): share with more than own mass inside 30 kpc by over 0.02 dex %.3f, by over 0.1 dex %.3f, n %d'%((q[k]>.02).mean(),(q[k]>.1).mean(),k.sum()))
print('nonzero minimum of M30',m3[m3>1].min(),'zero M30 among >10^9.5:',((d['ms30']<=0)&(l>9.5)).sum())
gr=d['g']-d['r']; ok=(d['g']<90)
for lo,hi in ((10.4,10.7),(10.7,11.1),(11.1,11.7)):
    k=cen&ok&(l>lo)&(l<=hi); s=np.quantile(gr[k],.25); print('centrals %.1f-%.1f: median log ratio, bluest quarter %.3f, the rest %.3f'%(lo,hi,np.median(q[k&(gr<=s)]),np.median(q[k&(gr>s)])),' minus companions near: with M capped at own mass %.3f %.3f'%(np.median(np.minimum(q,0)[k&(gr<=s)]),np.median(np.minimum(q,0)[k&(gr>s)])))
