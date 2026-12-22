"""WFI3 second program: tiny galaxies promoted by the 30 kpc aperture, and the row repeated without them."""
from sp_attack_common import *
import sp_sims
d=np.load(C+'/simba.npz'); a_=.8389059983807089; L=147058.82352941175; ms,m3=np.maximum(d['ms'],1),np.maximum(d['ms30'],1); l,l3=np.log10(ms),np.log10(m3)
k=l3>9.83; print('objects above 10^9.83 inside 30 kpc: %d; of these with own mass more than 0.3 dex smaller: %d, more than 0.6 dex smaller: %d'%(k.sum(),(k&(l3-l>.3)).sum(),(k&(l3-l>.6)).sum()))
big=np.where(l>11.0)[0]; T=cKDTree(d['pos'][big]%L,boxsize=L); D,I=T.query(d['pos']%L); D*=a_; h=big[I]; dv=np.sqrt(((d['vel']-d['vel'][h])**2).sum(1)/3)
for nm,q in (('promoted by over 0.3 dex',k&(l3-l>.3)),('not promoted',k&(l3-l<=.3)&(D>0))):
    q=q&(D<500); print('   %-26s within 500 kpc of a galaxy above 10^11: n %d, median distance %.0f kpc, share inside 100 kpc %.2f, one-line speed about it (median) %.0f km/s, median own mass %.2f'%(nm,q.sum(),np.median(D[q]),(D[q]<100).mean(),np.median(dv[q]),np.median(l[q])))
lp=l3-l; med=np.array([np.median(lp[(abs(l-x)<.15)]) for x in np.arange(9,12.6,.1)])
np.savez(C+'/simba_b.npz',**{**{n:d[n] for n in d.files},'mcap':np.minimum(ms,m3),'mclean':np.where(lp>.3,ms*10**np.interp(l,np.arange(9,12.6,.1),med),m3)})
def load(mass):
    s=load_simba(C); e=np.load(C+'/simba_b.npz'); s.m=np.log10(np.maximum(e[mass],1e6)); return s
for mass,nm in (('mcap','smaller of galaxy mass and mass within 30 kpc'),('mclean','within 30 kpc, promoted ones put back')):
    s=load(mass); B=build(s,sky,nkeep=3); a=row(nm+', g-r',s,B,colour(B,-s.gr)); 
    for t,(n,*_) in zip(a['T'],SAMPLES):
        o=numbers(t,full=True); c=o[2][0]; S_=np.exp(o[1][0,:,0]); print('      %-5s blue company'%n,np.round(c[:3],3),'speeds',np.round(S_[:3]).astype(int),'| red company',np.round(c[3:],2),'speeds',np.round(S_[3:]).astype(int))
    row(nm+', star formation',s,B,colour(B,s.ssfr))
