"""AFTER THE READING, exploratory, no word rests on it. Clusters weighed anew from the DR4 star lists (no motion used); writes _external_data/tid1/newmass.csv."""
# after the reading: how wrong could the listed masses and sizes be? Count them anew from the DR4 member lists (no motion used) and compare; then see what such errors do to the slopes.
import sys; import os; LANE=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'); sys.path.insert(0,LANE)
from tid1_flow import *
c,m=flowload(); T=table(); c['av']=np.nan_to_num(T['AV50'][c.o.values],nan=.5); m=m.merge(c[['id','av']],on='id'); m['MG']=m.phot_g_mean_mag-5*np.log10(m.distance_50/10)-.83*m.av; m['ms']=mass_of(m.MG)
def kmass(lo,a=.1,b=4.):   # share of a Kroupa cluster's mass in stars above lo
    x=np.geomspace(a,b,4000); f=np.where(x<.5,x**-1.3,.5**1.0*x**-2.3); w=f*x*x; I=np.r_[0,np.cumsum(.5*(w[1:]+w[:-1])*np.diff(np.log(x)))]; return 1-np.interp(lo,x,I/I[-1])
U=c[(c.age>8)&(c.distance_50<2000)].copy(); k=m[(m.rho<m.RJ)&(m.phot_g_mean_mag<17.5)]; s=k.groupby('id').ms.sum(); ml=mass_of(17.5-5*np.log10(U.distance_50/10)-.83*U.av); U['Mnew']=s.reindex(U.id).values/kmass(np.minimum(ml,2.)); 
q=np.log10(U.Mnew/U.M); small=U.NJ<=250
for lab,z in (('small',small),('big',~small)): print(lab,'new over old mass, log10: middle %+.2f scatter(16-84)/2 %.2f; slope with old mass %+.2f'%(q[z].median(),(q[z].quantile(.84)-q[z].quantile(.16))/2,np.polyfit(np.log10(U.M[z]),np.nan_to_num(q[z],nan=0),1)[0]))
r=m[(m.rho<m.RJ)].groupby('id').rho.median(); ql=np.log10(r.reindex(U.id).values/U.R.values); print('size new over old, log10: middle %+.2f scatter %.2f'%(np.nanmedian(ql),(np.nanquantile(ql,.84)-np.nanquantile(ql,.16))/2)); U['Rnew']=r.reindex(U.id).values
U[['id','Mnew','Rnew']].to_csv(os.path.join(BIG,'newmass.csv'),index=False)
