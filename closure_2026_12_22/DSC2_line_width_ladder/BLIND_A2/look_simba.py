import numpy as np, pandas as pd
d=np.load('simba_cols.npz'); c=d['central']; ph=d['ph']
ms=d['ms']; mhi=d['mhi']; dm=d['dm30']; m25=d['h_m2500c'][ph]*d['h_hdm'][ph]/d['h_htot'][ph]; M25=d['h_m2500c'][ph]
k=c&(ms>10**8.8); print('central >8.8',k.sum(),'mhi=0',(k&(mhi<=0)).sum(),'m2500=0',(k&(M25<=0)).sum(),'dm30=0',(k&(dm<=0)).sum())
print('dup halo', len(ph[k])-len(set(ph[k])))
k&=(mhi>0)&(M25>0)&(dm>0)
h,Om,z=0.68,0.3,0.19202866820626086
rhoc=2.7754e2*h*h*(Om*(1+z)**3+1-Om) # Msun/kpc^3
print('rhoc',rhoc)
r25=(3*M25[k]/(4*np.pi*2500*rhoc))**(1/3)
al=np.log(m25[k]/dm[k])/np.log(r25/30)
lm=np.log10(ms[k]); lh=np.log10(mhi[k])
for a in np.arange(9,12,.25):
    q=(lm>a)&(lm<a+.25); g=q&(lh>9.3)
    if g.sum()<5: continue
    print('%.2f n %d gasrich %d r25 %s al %s  al(|ln|>.2) %s fdm %s ldm %s'%(a,q.sum(),g.sum(),np.percentile(r25[g],[10,50,90]).round(1),np.percentile(al[g],[5,16,50,84,95]).round(2),np.percentile(al[g&(abs(np.log(r25/30))>.2)],[5,16,50,84,95]).round(2) if (g&(abs(np.log(r25/30))>.2)).sum()>3 else '', np.median((d['h_hdm'][ph]/d['h_htot'][ph])[k][g]).round(3), np.percentile(np.log10(dm[k][g]),[16,50,84]).round(2)))
