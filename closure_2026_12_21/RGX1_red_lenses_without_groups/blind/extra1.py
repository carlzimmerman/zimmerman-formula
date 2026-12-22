# full random set counted, split at red quartile edges
import io,contextlib
src=open('step3.py').read().split("L=count(l['ra']")[0]; exec(src)
from ana import *; import warnings; warnings.filterwarnings('ignore'); from scipy.stats import chi2
k0='9.3603e-11'; bl=~red; N_=len(parent); nr=np.empty(N_)
for i in range(0,N_,200000):
    s=slice(i,i+200000); a,s_,fi,fa_,g=count(rd['ra'][s],rd['dec'][s],l['z'][parent[s]]); e=a+s_; nr[s]=np.where(fa_>.05,e[:,0]-e[:,1]*g,np.nan)
np.save(D+'nr_all.npy',nr); print('all randoms: mean excess %.4f +- %.4f'%(np.nanmean(nr),np.nanstd(nr)/np.sqrt(N_)),'n',N_)
ed=np.percentile(nb[red],[25,50,75]); E_=[-1e9,*ed,1e9]; w1=match(red,bl); so=St(red,w1); wt=w1[parent]*red[parent]; mz=so.m[k0][np.argmin(abs(NG))]; Ci=np.linalg.inv(so.C); fA=lambda d: d@Ci@mz/(mz@Ci@mz); SR=S0['SR']; pr=S0['pr']
def dsr(sel):
    pa=lambda k: np.array([[np.bincount(pr[k],wt[k]*SR[k][:,q,c],minlength=NP) for q in range(3)] for c in (0,1)]); a=pa(sel); b=pa(wt>0); f=lambda x: x[1].sum(-1)/x[0].sum(-1)
    return f(a)-f(b),np.array([f(np.delete(a,j,2))-f(np.delete(b,j,2)) for j in range(NP)])
for nm,s in [(f'random quarter {i+1}',(nr>=E_[i])&(nr<E_[i+1])&(wt>0)) for i in range(4)]+[('random count>=7',(nr>=7)&(wt>0))]:
    d,J=dsr(s); print(nm,'n',s.sum(),'mean count %.2f'%nr[s].mean(),'DS',d.round(2),'+-',np.array([jk(J[:,q]) for q in range(3)]).round(2),'as A: %.3f +- %.3f'%(fA(d),jk(np.array([fA(x) for x in J]))))
print('--- cross shear in more detail'); one=np.ones(len(red))
for nm,s,w in (('red all, no matching',red,one),('red+blue, no matching',red|bl,one),('red north',red&(l['dec']>-10),w1),('red south',red&(l['dec']<-10),w1),('red z<.35',red&(l['z']<.35),w1),('red z>.35',red&(l['z']>=.35),w1)):
    x=St(s,w,cross=True); print(nm,x.d.round(2),'+-',x.e.round(2),'chi2 %.2f p %.3f'%((q:=x.d@np.linalg.inv(x.C)@x.d*HF),chi2.sf(q,3)))
