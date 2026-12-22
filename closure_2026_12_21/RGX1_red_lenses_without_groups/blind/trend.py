# tests of a false trend with the neighbour count, and planted signals
from ana import *; import warnings; warnings.filterwarnings('ignore'); from model import LR
bl=~red; k0='9.3603e-11'; ed=np.percentile(nb[red],[25,50,75]); E_=[-1e9,*ed,1e9]; cc=np.load(D+'counts.npz'); nr=cc['nr']; m=len(nr); SR=S0['SR']; pr=S0['pr']; w1=match(red,bl)
def dsr(sel,wt):   # random points, own mean of all randoms subtracted
    out=[]
    for j in [-1,*range(NP)]:
        k=sel&(pr[:m]!=j); g=pr!=j; g=g.copy(); W=wt[:m][k][:,None]; a=(W*SR[:m][k][:,:,1]).sum(0)/(W*SR[:m][k][:,:,0]).sum(0); Wg=wt[g][:,None]; b=(Wg*SR[g][:,:,1]).sum(0)/(Wg*SR[g][:,:,0]).sum(0); out.append(a-b)
    o=np.array(out); return o[0],o[1:]
print('--- RANDOM POINTS split at the red quartile edges (weights of the parent red lens)'); so=St(red,w1); wt=w1[parent]*red[parent]; mz=so.m[k0][np.argmin(abs(NG))]; Ci=np.linalg.inv(so.C); fa=lambda d: d@Ci@mz/(mz@Ci@mz)
for i in range(4):
    s=(nr>=E_[i])&(nr<E_[i+1])&(wt[:m]>0); d,J=dsr(s,wt); print('quarter',i+1,'n',s.sum(),'mean count %.2f'%nr[s].mean(),'DS',d.round(3),'+-',np.array([jk(J[:,q]) for q in range(3)]).round(3),'as A: %.3f +- %.3f'%(fa(d),jk(np.array([fa(x) for x in J]))))
s=(nr>=7)&(wt[:m]>0); d,J=dsr(s,wt); print('count>=7   n',s.sum(),'mean count %.2f'%nr[s].mean(),'DS',d.round(3),'as A: %.3f +- %.3f'%(fa(d),jk(np.array([fa(x) for x in J]))))
print('--- lens properties by quarter')
sp=np.load(D+'flags.npz'); 
from scipy.spatial import cKDTree
zs=np.load(D+'zs.npy')
for q,c in (('red',red),('blue',bl)):
    for i in range(4):
        s=c&(nb>=E_[i])&(nb<E_[i+1]); h=s&np.isfinite(zs); dz=(l['z'][h]-zs[h])/(1+zs[h]); W=match(red&(nb>=E_[i])&(nb<E_[i+1]),bl&(nb>=E_[i])&(nb<E_[i+1]))
        print(q,i+1,'n',s.sum(),'<z> %.3f sd %.3f'%(l['z'][s].mean(),l['z'][s].std()),'<logM> %.3f'%l['lm'][s].mean(),'colour %.3f'%l['col'][s].mean(),'zspec',h.sum(),'bias %.4f nmad %.4f out(.05) %.3f out(.1) %.3f'%(np.median(dz),1.4826*np.median(abs(dz-np.median(dz))),(abs(dz)>.05).mean(),(abs(dz)>.1).mean()),'usable disc %.3f'%cc['fi'][s].mean())
print('--- planted, same N for every lens')
c,o=loadsrc(); T=mo['T0']; ed3=[60,100,160,250]; rd=np.load(D+'rand.npz')
def sums(e1,e2):
    f=lambda a,b,z: shear(c,e1,e2,o['w'],o['zb'],o['chi'],a,b,z,ed3,e2s=-1.)
    return dict(SL=f(l['ra'],l['dec'],l['z']),SR=np.concatenate([f(rd['ra'][i:i+400000],rd['dec'][i:i+400000],l['z'][parent[i:i+400000]]) for i in range(0,len(parent),400000)]).astype('f4'))
rng=np.random.default_rng(77); ph=rng.random(len(c.ra))*np.pi; cs,sn=np.cos(2*ph),np.sin(2*ph); er1=o['e1']*cs-o['e2']*sn; er2=o['e1']*sn+o['e2']*cs
def expA(s,w,N,C):   # A expected for that N
    m1=s.m[k0][np.argmin(abs(NG))]; mN=np.array([np.interp(np.log10(N),NG,s.m[k0][:,q]) for q in range(3)]); Ci=np.linalg.inv(C); return m1@Ci@mN/(m1@Ci@m1)
def run(nm,Nlens,noise):
    g=plant(c,o['zb'],o['chi'],l['ra'],l['dec'],l['z'],l['lm']+np.log10(Nlens),T,LM[0],.02,LR[0],LR[1]-LR[0],10.,1500.,-1.,1.); 
    e1=np.ascontiguousarray((g[0]+(er1 if noise else 0)).astype('f4')); e2=np.ascontiguousarray((g[1]+(er2 if noise else 0)).astype('f4')); S=sums(e1,e2)
    for lab,cr,cb in [('all',red,bl),('cleaned',red&~rm,bl&~rm)]+[(f'quarter {i+1}',red&(nb>=E_[i])&(nb<E_[i+1]),bl&(nb>=E_[i])&(nb<E_[i+1])) for i in range(4)]:
        w=match(cr,cb)
        for q,cl in (('red',cr),('blue',cb)):
            s=St(cl,w,sums=S,boost=noise); C=St(cl,w).C; Nq=Nlens[cl][0]
            if not noise: s.C=C
            A=s.A(k0); N=s.N(k0); print(f'{nm} {lab:10s} {q:4s} planted N={Nq:.1f} (A {expA(s,w,Nq,s.C):.3f}) found A={A[0]:.3f} +- {A[1]:.3f} N={N[0]:.2f} [{N[1]},{N[2]}]',flush=True)
run('noise-free',np.full(len(red),3.),False); run('noisy',np.where(red,4.,1.),True)
