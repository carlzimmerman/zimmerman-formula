from ana import *; import warnings; warnings.filterwarnings('ignore'); bl=~red; k0='9.3603e-11'; z0=np.argmin(abs(NG))
# single-ring amplitudes and the lens fraction / redshift facts
for nm,cr,cb in (('all',red,bl),('cleaned',red&~rm,bl&~rm)):
    w=match(cr,cb); 
    for q,c in (('red',cr),('blue',cb)):
        s=St(c,w); print(nm,q,'A ring by ring',(s.d/s.m[k0][z0]).round(3),'+-',(s.e/s.m[k0][z0]).round(3),'corr',(s.C/np.outer(s.e,s.e))[np.triu_indices(3,1)].round(2),'weighted <z> %.3f'%np.average(l['z'][c],weights=w[c]))
print('fraction removed: red weighted %.3f'%np.average(rm[red],weights=match(red,bl)[red]),'blue %.3f'%rm[bl].mean())
print('sd of count: lenses red %.2f, random %.2f'%(nb[red].std(),np.nanstd(np.load(D+'nr_all.npy'))))
i=np.where(F['has'])[0]; print('with zspec: removed red %.3f blue %.3f ; without: red %.3f blue %.3f'%(rm[F['has']&red].mean(),rm[F['has']&bl].mean(),rm[~F['has']&red].mean(),rm[~F['has']&bl].mean()))
