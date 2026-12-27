"""first look at the difference between the sets; made-up clusters only"""
import time; from chain import *
print('stretch asked at 5.5, 8.2, 13 kpc',stretch(np.array([5.5,8.178,13]),9.3603e-11).round(3)); c,P=clusters(); print(len(c),np.bincount(grp(c)))
o=pd.read_pickle(EXT+'/open.pkl'); rh=hists(o.id.values,o.r.values,c); i=np.arange(0,len(c),4); c=c.iloc[i].reset_index(drop=True); P=P[i]; rh=rh[i]; g=grp(c)
for k in('N1','N2','A','B'):
    t=time.time(); L=Lib3(k); a,cw=full(L,c,P,rh,g,usenu=k=='N1'); print(k,'snapshots',len(L.q),dict(zip(ST,a.mean(0).round(4))),'side on',a[c.c2f>.5,:2].mean(0).round(4),'end on',a[c.c2f<-.5,:2].mean(0).round(4),'%.0f s'%(time.time()-t),flush=True)
