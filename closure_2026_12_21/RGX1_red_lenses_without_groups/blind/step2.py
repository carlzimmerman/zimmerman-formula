from lib import *; from mask import Map; import time
M=Map(); l=dict(np.load(D+'lens.npz')); n=len(l['ra']); rng=np.random.default_rng(20261222)
# signs, on lenses only
c,o=loadsrc(); ed=[60,100,160,250]; t=time.time()
for ras in (1.,-1.):
  for e2s in (1.,-1.):
    if ras*e2s>0 and ras<0: continue
    r=shear(c,o['e1'],o['e2'],o['w'],o['zb'],o['chi'],l['ra'],l['dec'],l['z'],ed,e2s=e2s,ras=ras).sum(0)
    er=np.sqrt(r[:,4])/r[:,0]; print('ra sign',ras,'e2 sign',e2s,'DS_t',(r[:,1]/r[:,0]).round(3),'DS_x',(r[:,2]/r[:,0]).round(3),'shape err',er.round(3),'pairs',r[:,3],'%.1fs'%(time.time()-t))
# randoms: uniform on usable sky, NR per lens carrying the redshift of their parent, parent hemisphere-blind
NR=20; need=NR*n; out=[]; A=np.array(M.area())
box=[(128.,240.,-5.,4.),(-31.,55.,-36.,-27.)]
aa=np.array([(b[1]-b[0])*(np.sin(np.radians(b[3]))-np.sin(np.radians(b[2]))) for b in box]); 
got=0; RA=[];DE=[]
while got<need:
    m=4000000; h=rng.random(m)<aa[1]/aa.sum(); u=rng.random(m); v=rng.random(m); ra=np.empty(m); de=np.empty(m)
    for k,b in enumerate(box):
        s=h==(k==1); ra[s]=b[0]+(b[1]-b[0])*u[s]; s0,s1=np.sin(np.radians(b[2])),np.sin(np.radians(b[3])); de[s]=np.degrees(np.arcsin(s0+(s1-s0)*v[s]))
    k=M(ra,de); RA.append(ra[k]); DE.append(de[k]); got+=k.sum()
ra=np.concatenate(RA)[:need]; de=np.concatenate(DE)[:need]; par_=np.tile(np.arange(n),NR)
np.savez(D+'rand.npz',ra=ra,dec=de,parent=par_); print('randoms',need,'south frac %.3f lens south %.3f'%((de<-10).mean(),(l['dec']<-10).mean()))
