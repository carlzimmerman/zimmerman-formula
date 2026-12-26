# written by an independent reader of the page (26 December 2026); only the folder names were changed when it was copied here
import os as _o; _L = _o.path.dirname(_o.path.dirname(_o.path.abspath(__file__))); _X = _o.path.join(_o.path.dirname(_o.path.dirname(_L)), '_external_data') + '/'
# own short reading of claim B's rules on the real list, written from FROZEN_CRITERIA.md section 3
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np, time
from scipy.spatial import cKDTree
t0=time.time(); C=299792.458
z=np.load(_X + 'cir1/bgs.npz')
k=(z['m']>10.08)&(z['z']>.005)&(z['z']<.16); u,zz,m,old,desi=(z[q][k] for q in ('u','z','m','old','desi'))
g=np.linspace(0,.3,6001); f=1/np.sqrt(.3089*(1+g)**3+.6911); dc=np.r_[0,np.cumsum((f[1:]+f[:-1])/2*np.diff(g))]*C/67.74
DA=np.interp(zz,g,dc)/(1+zz)
T=cKDTree(u); h=np.where((m>11)&(m<11.5)&(zz>.01)&(zz<.15))[0]
R=[];RA=[]
for i,l in zip(h,T.query_ball_point(u[h],2*np.sin(np.minimum(1/DA[h],.6)/2))):
    l=np.array(l); l=l[l!=i]; dv=C*(zz[l]-zz[i])/(1+zz[i]); q=abs(dv)<1000; l,dv=l[q],dv[q]
    if len(l)<2: continue
    e=np.array([-u[i,1],u[i,0],0]); e/=np.linalg.norm(e); n=np.cross(u[i],e); w=u[l]-u[i]; x,y=w@e*DA[i]*1e3,w@n*DA[i]*1e3; r=np.hypot(x,y)
    if ((m[l]>m[i])&(r<1000)).any() or ((m[l]>m[i]-.4)&(r<500)).any(): continue
    c=np.where((r>100)&(r<1000)&(abs(dv)>35.4))[0]
    if len(c)<2: continue
    c=c[np.argsort(-m[l[c]],kind='stable')]; pa=np.arctan2(x,y)
    a,b=c[0],c[1]; d=abs((pa[a]-pa[b]+np.pi)%(2*np.pi)-np.pi); nw=zz[i]>.065 or not(old[i]&old[l[a]]&old[l[b]])
    R.append((i,180-np.degrees(d),dv[a],dv[b],nw,desi[i],desi[l[a]]&desi[l[b]],zz[i],m[i],m[l[a]],m[l[b]],r[a],r[b],len(c)))
R=np.array(R,float); np.save(_X + 'cir1/reader_realB.npy',R)
s=R[:,2]*R[:,3]>0; n=R[:,4]==1; a=R[:,1]; lo=np.minimum(abs(R[:,2]),abs(R[:,3]))
def p(nm,k): v=s[k].mean(); print('%-46s %.4f +- %.4f (%d)'%(nm,v,(v*(1-v)/k.sum())**.5,k.sum()))
print('systems',len(R),'new',n.sum())
p('new, within 90',n&(a<90)); p('new, 60-120',n&(a>=60)&(a<120)); p('new, beyond 90',n&(a>=90))
for nm,k in (('within 90',a<90),('beyond 90',a>=90)):
    p('new, %s, slower of two below 300'%nm,n&k&(lo<300)); p('new, %s, slower of two above 300'%nm,n&k&(lo>=300)); print('   part above 300: %.3f'%((n&k&(lo>=300)).sum()/(n&k).sum()))
D=(R[:,5]==1)&(R[:,6]==1)
p('new, within 90, all three from DESI',n&(a<90)&D); p('new, within 90, one or more from SDSS',n&(a<90)&~D)
p('new, beyond 90, all three from DESI',n&(a>=90)&D); p('new, beyond 90, one or more from SDSS',n&(a>=90)&~D)
print('%.0fs'%(time.time()-t0))
