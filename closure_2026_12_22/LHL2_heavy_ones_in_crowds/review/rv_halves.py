"""LHL2 review: what makes the near half fast? Own statistic (rv_stat). Pairs with and without an SDSS redshift, crowds always built from all measured galaxies; paired left-out patches for differences; which patches and cells carry it."""
import numpy as np, rv_stat as S
B=np.load(S.O+'box_main.npy'); T=dict(np.load(S.O+'desi_old.npz')); p=S.patch(T['u']); z=T['z']; sd=(T['fh']!=0)|(T['fj']!=0); W=S.rms
v=T['cl']<3
for nm,k in (('near',z<.12),('far',z>=.12)):
    print(nm,'share of pairs with an SDSS redshift by ring',[round(sd[k&v&(T['ring']==i)].mean(),3) for i in range(4)],'companion only',[round((T['fj']!=0)[k&v&(T['ring']==i)].mean(),3) for i in range(4)])
    for lab,q in (('DESI pairs',~sd),('SDSS pairs',sd)): print('   rms<1000',lab,np.exp(S.rms(S.dh(T,p,k&q).sum(0)))[:,:3].round().tolist(),'numbers',S.dh(T,p,k&q).sum((0,-1))[:,:3].astype(int).tolist())
sets={'near':z<.12,'far':z>=.12,'near, DESI pairs':(z<.12)&~sd,'far, DESI pairs':(z>=.12)&~sd,'all, DESI pairs':~sd,'all, host DESI':T['fh']==0,'all, host SDSS':T['fh']!=0,'near, without 50-100':(z<.12),'far, without 50-100':(z>=.12)}
def tt(H,w,P,r=(0,1,2,3)): return S.fit(W(H)[:,:3],P,w,r)[0]
for W in (S.rms,S.s68):
    P=S.curves(B.sum(1),W); J={}
    for n,k in sets.items():
        H=S.dh(T,p,k); d=np.array([W(H.sum(0)-H[q])[:,:3] for q in range(40)]); m=H.sum(0)[:,:3].sum(-1); w=1/np.sqrt((m*S.jv(d)**2).sum()/m.size/m)**2; r=(1,2,3) if 'without' in n else (0,1,2,3); t=tt(H.sum(0),w,P,r); j=np.array([tt(H.sum(0)-H[q],w,P,r) for q in range(40)]); J[n]=(t,j); print(W.__name__,f'{n:24s} t {t:5.2f} +- {S.jv(j):.2f}')
    for a,b in (('near','far'),('near','near, DESI pairs'),('far','far, DESI pairs'),('near, DESI pairs','far, DESI pairs')): d=J[a][1]-J[b][1]; print('   difference',a,'less',b,f'{J[a][0]-J[b][0]:.2f} +- {S.jv(d):.2f}')
    j=J['near'][1]; print('   near: t with one patch left out runs from',j.min().round(2),'to',j.max().round(2))
# shuffle test: how often do two random halves of the hosts (same sizes) differ this much?
rng=np.random.default_rng(3); W=S.rms; P=S.curves(B.sum(1),W); u,ix=np.unique(T['h'],return_inverse=True); near=np.zeros(len(u),bool); near[ix[z<.12]]=True; f=near.mean(); H=S.dh(T,p); m=H.sum(0)[:,:3].sum(-1); w=m.astype(float); o=[]
def two(a): return tt(S.dh(T,p,a[ix]).sum(0),w,P)-tt(S.dh(T,p,~a[ix]).sum(0),w,P)
d0=two(near); o=np.array([two(rng.random(len(u))<f) for _ in range(300)]); print(f'shuffle of hosts, rms: near less far {d0:.2f}; made-up halves scatter {o.std():.2f}; as large or larger in {np.mean(abs(o)>=abs(d0)):.3f}')
