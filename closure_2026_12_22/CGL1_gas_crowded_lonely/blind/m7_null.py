import sys; sys.path.insert(0,'.')
from lib import *; from scipy.stats import chi2 as X2; import warnings; warnings.filterwarnings('ignore')
if __name__=='__main__':
    d=load(); G=np.load(H+'gal.npz'); aux=np.load(H+'aux.npz'); i=G['i']; pat,ok=aux['pat'],aux['ok']; R0,R1=np.load(H+'ran0.npz'),np.load(H+'ran1.npz')
    keep=np.zeros(len(d['z']),bool); keep[i[ok]]=True; keep|=~d['red']; W={g:weights(d,GROUPS[g],keep)[0][i] for g in GROUPS}
    r0,r1=np.nanmean(R0['y'],1),np.nanmean(R1['y'],1); rb=(np.nansum(R0['y'],1)+np.nansum(R1['y'],1))/(R0['n']+R1['n'])[:,None,None]
    e,_,_,ne=measure(*randoms(R1['ra'][:,0],R1['dec'][:,0],10,303),d['z'][i],nkeep=4); en=np.nanmean(e,1); g=ok&(ne>=3)
    c2=lambda T,C:T[:4]@np.linalg.inv(C[:4,:4])@T[:4]
    for k in('LONELY','CROWDED'):
        for m in(0,1):
            T,C,_=stack(W[k]*g,np.where(g[:,None],np.nan_to_num(R1['y'][:,0,m]-en[:,m]),0),pat); a=c2(T,C); T,C,_=stack(W[k],np.where(ok[:,None],r1[:,m]-r0[:,m],0),pat); b=c2(T,C)
            print(k,m,'empties as galaxies chi2/4 rings %.2f p %.2f | set 2 - set 1 chi2 %.2f p %.2f'%(a,X2.sf(a,4),b,X2.sf(b,4)))
    def js(w,v): return np.array([(w[pat!=p,None]*v[pat!=p]).sum(0)/w[pat!=p].sum() for p in range(40)]),(w[:,None]*v).sum(0)/w.sum()
    for m in(0,1):
        v=np.where(ok[:,None],G['y'][:,m]-rb[:,m],0)
        for a,b in(('CROWDED','LONELY'),('LONELY','Q3'),('Q1','Q2')):
            A,Ta=js(W[a],v);B,Tb=js(W[b],v);D=A-B;E=np.sqrt(39/40*((D-D.mean(0))**2).sum(0)); print(["dust-cleaned","standard"][m],a,'minus',b,' '.join(f'{x/1e-8:7.2f}+-{y/1e-8:5.2f}' for x,y in zip(Ta-Tb,E)))
