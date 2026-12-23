import numpy as np
print("== discs early: S, 1e10, gathered at 1.5 Gyr; pull over the law's at fixed radii, and rest value x + D0(z) where the push has let go")
for z in (2,1):
  for f in ('9.3603e-11','1.1312e-10'):
    for q in (20,60):
      for l in (1,2):
        d=np.loadtxt('../../_external_data/heq4b/z%d_%s_%d_%d.txt'%(z,f,q,l));a0=float(f)*3.15576e16**2/3.08568e19
        D0=.13/1.13*((1+z)**.8 if l==1 else np.sqrt(.316*(1+z)**3+.684)); o=[];p=[]
        for r in (5,8,12,16,20,30):
            x=4.49852e-6*1e10*(1/(r+4/2.41421))**2/a0;y=.5*(x+np.sqrt(x*x+4*x));o.append(np.interp(r,d[:,0],d[:,4])/y);p.append(max(1,(x+D0)/y))
        print('z',z,'a0',f,'supply',q,['','RISING','HUBBLE'][l],'at 5 8 12 16 20 30 kpc:',' '.join('%.2f'%k for k in o),'| rest:',' '.join('%.2f'%k for k in p))
