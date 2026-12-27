"""how much error the limited number of made-up clusters puts on U: the clusters are split in two by lot, three times, and U is found with each half. No direction of a real star is used: the stand-in shapes are Newton's asked ones, and MOND's, plus the noise of the angles."""
import json; from chain import *
c,P=clusters(); o=pd.read_pickle(EXT+'/open.pkl'); V=np.array([noise(q.values) for _,q in o.groupby('id').r]); V=pd.DataFrame(V,index=sorted(o.id.unique())).loc[c.id].values
get=lambda t,k:np.load(EXT3+'/ask_%s_%s.npz'%(t,k))['A'][:,:2]
N=get('main','N'); PP,EE=get('P','N')-N,get('E','N')-N; sc=lambda k:(stretch(c.R.values,A0[k])/stretch(R0,A0[k]))[:,None]; rng=np.random.default_rng(3); res={}
for k in 'ABC':
    D=(get('main',k)-get('main','N2'))*sc(k); d={q:[] for q in 'KBHRAC'}; un=[]
    for u in(0,1):
        Y=N+u*D+rng.normal(size=N.shape)*np.sqrt(V+.03**2)
        for sp in(1,2,3):
            f=[fits(Y,V,get('s%d%d'%(sp,h),'N'),(get('s%d%d'%(sp,h),k)-get('s%d%d'%(sp,h),'N2'))*sc(k),PP,EE,B=20) for h in(0,1)]
            for q in d: d[q].append(f[0][q][0]-f[1][q][0])
        e=fits(Y,V,N,D,PP,EE); un.append(' '.join('%s %.2f+-%.2f'%(q,*e[q][:2]) for q in 'KBH'))
    res[k]={q:float(np.sqrt(np.mean(np.square(d[q])))/2) for q in d}; print(k,'mean step heart %.4f ring %.4f'%tuple(np.nanmean(D,0)),'| error of U from the made-up clusters',{q:round(v,3) for q,v in res[k].items()},'| stand-in with U=0 and U=1:',un)
json.dump(res,open('liberr.json','w'))
