"""look at the asked shapes and compare measures, on made-up clusters only"""
import time; from core import *
c,P=clusters(); print(c[['nu','nub','t','mlim','c2f','n','rh']].describe(percentiles=[.05,.5,.95]).round(2).to_string())
o=pd.read_pickle(EXT+'/open.pkl'); rh=hists(o.id.values,o.r.values,c); print('real places outward ',rh.mean(0).round(3))
t0=time.time(); L=Lib('newton'); print('snapshots',len(L.q),'%.0f s'%(time.time()-t0)); sp=L.spread(np.ones(12),1.); print('spread of made-up at 0.9 suns',np.nanpercentile(sp[:,2],[5,25,50,75,95]).round(3),'mass left',np.percentile(L.q[:,0],[5,50,95]).round())
g=np.arange(0,len(c),4); cc=c.iloc[g].reset_index(drop=True); t0=time.time()
cw=lost(L,c,P,rh,'far'); print('share listed',cw.round(2),'%.0f s'%(time.time()-t0)); t0=time.time(); A,S,h=ask(L,cc,P[g],cw,hist=True); print('%.0f s'%(time.time()-t0))
print('spread real over made-up',np.nanpercentile(cc.rh/A[:,6],[5,25,50,75,95]).round(3))
for j,s in enumerate(STATS): print(s,'mean %.4f one-sky spread %.4f, power summed over clusters %.2f'%(np.nanmean(A[:,j]),np.nanmean(S[:,j]),np.sqrt(np.nansum((A[:,j]/S[:,j])**2))))
for nm,f in(('small',cc.rh<.17),('large',cc.rh>.28),('light',cc.MassJ<250),('heavy',cc.MassJ>1000),('inner',cc.R<8),('outer',cc.R>10.5),('c2f>.5',cc.c2f>.5),('c2f<-.5',cc.c2f<-.5)): print(nm,np.nanmean(A[f],0).round(3))
