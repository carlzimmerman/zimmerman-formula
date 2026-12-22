import sys; sys.path.insert(0,'.')
from lib import *
np.set_printoptions(linewidth=170,suppress=True)
d=load(); G=np.load(H+'gal.npz'); i=G['i']; N=len(d['z'])
R0=np.load(H+'ran0.npz'); R1=np.load(H+'ran1.npz')
ok=G['good']&(R0['n']>=3)&(R1['n']>=3); keep=np.zeros(N,bool); keep[i[ok]]=True; keep|=~d['red']
pat=patches(d['ra'][i],d['dec'][i],40); print('patches',len(np.unique(pat)),'galaxies per patch min/median/max',np.bincount(pat).min(),np.median(np.bincount(pat)),np.bincount(pat).max())
rm=[np.nanmean(x['y'],axis=1) for x in (R0,R1)]
A={}
for g,qs in GROUPS.items():
    w,info=weights(d,qs,keep); w=w[i]; u=w>0; neff=w.sum()**2/(w**2).sum()
    M=lambda x:(w*x).sum()/w.sum()
    print(f"\n{g}: red {u.sum()} blue {sum(b for _,b in info)} sum of weights {w.sum():.1f} n_eff {neff:.0f} mean z {M(d['z'][i]):.3f} mean logM {M(d['mid'][i]):.3f} mean lam {M(d['lam'][i]):.2f}")
    print('  red/blue per star-mass cell',info)
    for m,mn in enumerate(('dust-cleaned','standard')):
        for s,nm in ((0,'set 1'),(1,'set 2')):
            T,C,n=stack(w,G['y'][:,m]*0+np.where(ok[:,None],G['y'][:,m]-rm[s][:,m],0),pat); e=np.sqrt(np.diag(C))
            A[f'{g}_{m}_{s}_T']=T; A[f'{g}_{m}_{s}_C']=C
            if s==0 or g in('LONELY','CROWDED'): print(f'  {mn:12s} {nm} y/1e-8 (4 rings, then 2000-3000):',' '.join(f'{a/1e-8:7.2f}+-{b/1e-8:5.2f}' for a,b in zip(T,e)))
        if m==0: c=C[:4,:4]; print('  correlation (4 rings, set 2):',np.round(c/np.sqrt(np.outer(np.diag(c),np.diag(c))),2).tolist())
        T,C,n=stack(w,np.where(ok[:,None],G['y'][:,m],0),pat); print(f'  {mn:12s} galaxies alone, no random subtraction  :',' '.join(f'{a/1e-8:7.2f}+-{b/1e-8:5.2f}' for a,b in zip(T,np.sqrt(np.diag(C)))))
np.savez(H+'stacks.npz',**A); np.savez(H+'aux.npz',pat=pat,ok=ok)
