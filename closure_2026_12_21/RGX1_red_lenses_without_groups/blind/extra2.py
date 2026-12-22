from ana import *; import ana, warnings; warnings.filterwarnings('ignore'); from model import LR
from scipy.cluster.vq import kmeans2; from scipy.spatial import cKDTree
bl=~red; k0='9.3603e-11'; ed=np.percentile(nb[red],[25,50,75]); E_=[-1e9,*ed,1e9]; rd=np.load(D+'rand.npz'); c,o=loadsrc(); ed3=[60,100,160,250]; T=mo['T0']
def sums(e1,e2,z=l['z'],dz=.2):
    f=lambda a,b,z_: shear(c,e1,e2,o['w'],o['zb'],o['chi'],a,b,z_,ed3,dz=dz,e2s=-1.)
    return dict(SL=f(l['ra'],l['dec'],z),SR=np.concatenate([f(rd['ra'][i:i+400000],rd['dec'][i:i+400000],z[parent[i:i+400000]]) for i in range(0,len(parent),400000)]).astype('f4'))
def item(nm,**kw):
    _,a=pair(red,bl,'',show=False,ks=(k0,),**kw); _,b=pair(red&~rm,bl&~rm,'',show=False,ks=(k0,),**kw); v=lambda r,q:'%.3f+-%.3f'%r[q,k0][:2]
    print(f'{nm:30s} all red {v(a,"red")} blue {v(a,"blue")} d {v(a,"d")} | cleaned red {v(b,"red")} blue {v(b,"blue")} d {v(b,"d")} | change {b["d",k0][0]-a["d",k0][0]:.3f}+-{jk(b["d",k0][2]-a["d",k0][2]):.3f}',flush=True)
print('--- source cut'); 
for dz in (.3,.4): item(f'Z_B > z+{dz}',sums=sums(o['e1'],o['e2'],dz=dz))
print('--- lens spectroscopic redshifts (lenses with one): distance and mass moved to z_spec')
zs=np.load(D+'zs.npy'); h=np.isfinite(zs)&(zs>.08)&(zs<.6); z2=np.where(h,zs,l['z']); lm2=l['lm']+np.where(h,2*np.log10(np.maximum(chi(z2)*(1+z2),1)/(chi(l['z'])*(1+l['z']))),0); S2=sums(o['e1'],o['e2'],z=z2)
print('mass shift red mean %.4f sd %.4f ; blue mean %.4f sd %.4f'%((lm2-l['lm'])[h&red].mean(),(lm2-l['lm'])[h&red].std(),(lm2-l['lm'])[h&bl].mean(),(lm2-l['lm'])[h&bl].std()))
for nm,x,LMx in (('photo-z',S0,l['lm']),('spec-z',S2,lm2)):
    s=h&(LMx>=10.9)&(LMx<11.3) if nm=='spec-z' else h; w=match(red&s,bl&s,lm=LMx); a=St(red&s,w,sums=x,lm=LMx); b=St(bl&s,w,sums=x,lm=LMx); A,B=a.A(k0),b.A(k0); print(nm,a.n,b.n,'red %.3f+-%.3f N %.2f [%s,%s] blue %.3f+-%.3f N %.2f [%s,%s] d %.3f+-%.3f'%(A[0],A[1],*a.N(k0)[:3],B[0],B[1],*b.N(k0)[:3],A[0]-B[0],jk(A[2]-B[2])))
print('--- other patch sets')
u=lambda ra,dec: np.c_[np.cos(np.radians(dec))*np.cos(np.radians(ra)),np.cos(np.radians(dec))*np.sin(np.radians(ra)),np.sin(np.radians(dec))]
xr=u(rd['ra'],rd['dec']); xl=u(l['ra'],l['dec']); keep=dict(S0); 
for seed in (1,2,3):
    cen,_=kmeans2(xr[::20],40,minit='++',seed=seed,iter=60); t=cKDTree(cen); ana.S0=dict(SL=keep['SL'],SR=keep['SR'],pl=t.query(xl)[1],pr=t.query(xr)[1]); item(f'patch seed {seed}',sums=ana.S0)
ana.S0=keep
print('--- planted N=4 red, 1 blue, 12 shape-noise realisations, no boost'); 
g=plant(c,o['zb'],o['chi'],l['ra'],l['dec'],l['z'],l['lm']+np.log10(np.where(red,4.,1.)),T,LM[0],.02,LR[0],LR[1]-LR[0],10.,1500.,-1.,1.); rng=np.random.default_rng(3); Q=[]
sets=[('all',red,bl),('cleaned',red&~rm,bl&~rm)]+[(f'q{i+1}',red&(nb>=E_[i])&(nb<E_[i+1]),bl&(nb>=E_[i])&(nb<E_[i+1])) for i in range(4)]; W=[match(a,b) for _,a,b in sets]
for r in range(12):
    ph=rng.random(len(c.ra))*2*np.pi; cs,sn=np.cos(ph),np.sin(ph); S=sums(np.ascontiguousarray((o['e1']*cs-o['e2']*sn+g[0]).astype('f4')),np.ascontiguousarray((o['e1']*sn+o['e2']*cs+g[1]).astype('f4')))
    Q.append([[ (x:=St(cl,w,sums=S,boost=False)).A(k0)[:2]+(x.N(k0)[0],) for cl in (a,b)] for (_,a,b),w in zip(sets,W)])
Q=np.array(Q)
for i,(nm,_,_) in enumerate(sets): print(nm,'red A mean %.3f sd %.3f mean jk err %.3f N mean %.2f | blue A mean %.3f sd %.3f mean jk err %.3f N mean %.2f'%(Q[:,i,0,0].mean(),Q[:,i,0,0].std(ddof=1),Q[:,i,0,1].mean(),Q[:,i,0,2].mean(),Q[:,i,1,0].mean(),Q[:,i,1,0].std(ddof=1),Q[:,i,1,1].mean(),Q[:,i,1,2].mean()))
ch=(Q[:,1,0,0]-Q[:,1,1,0])-(Q[:,0,0,0]-Q[:,0,1,0]); print('planted: change of A(red)-A(blue) 1->2 mean %.3f sd %.3f'%(ch.mean(),ch.std(ddof=1)),' expected A for N=4: 2.147, N=1: 1.000')
