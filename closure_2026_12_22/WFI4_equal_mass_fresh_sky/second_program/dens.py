from bl import *
D=loadsky(); lm=D['lm1']; vol=lambda a,b,ar: ar*(np.pi/180)**2/3*(DC(b)**3-DC(a)**3); d=np.load(R+'wfi4/density.npz'); nn=lambda t: np.interp(t,d['t'],d['n'])
print('number per volume over DESI (0.02 to 0.11), above 10.6 / 10.9 / 11.2, by redshift, area 5600 and 2200')
for a,b in ((.02,.03),(.03,.04),(.04,.05),(.05,.06),(.06,.07),(.07,.08),(.08,.09),(.09,.1),(.1,.11),(.11,.12),(.12,.13),(.13,.14),(.02,.08),(.08,.11),(.02,.11)):
    r=[[ ((D['sky']==w)&(D['z']>=a)&(D['z']<b)&(lm>t)).sum()/vol(a,b,AREA[w])/nn(t) for t in (10.6,10.9,11.2)] for w in (1,2)]; print('%.2f-%.2f fresh %.2f %.2f %.2f  old %.2f %.2f %.2f  fresh/old %.2f %.2f %.2f'%(a,b,*r[0],*r[1],*(np.array(r[0])/np.array(r[1]))))
for w in (1,2): print(w,'all galaxies per sq deg',(D['sky']==w).sum()/AREA[w])
# close pairs on both skies: angular pair counts, spectroscopic, all redshifts
ra=np.radians(D['ra']); de=np.radians(D['dec']); X=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]
for w in (1,2):
    q=D['sky']==w; T=cKDTree(X[q]); n=[T.count_neighbors(T,2*np.sin(np.radians(t/3600.)/2)) - q.sum() for t in (5,20,40,55,65,75,90,120)]; e=np.array([5,20,40,55,65,75,90,120.]); m=np.diff(n)/(np.pi*np.diff(e**2)/3600.**2)/q.sum()/(q.sum()/AREA[w]); print(w,'pairs over random by angle (5-20,20-40,40-55,55-65,65-75,75-90,90-120 arcsec)',m.round(2))
