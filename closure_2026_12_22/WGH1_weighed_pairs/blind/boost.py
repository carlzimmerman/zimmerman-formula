from an import *
from pairs import R
z=np.load(R+'fsk1/sky.npz');U=np.unpackbits(z['U'])[:12500*1400].reshape(12500,1400).astype(bool)
u=lambda ra,de:U[np.floor((ra-120)*100).astype(int),np.floor((de+7)*100).astype(int)]
ua,ub=u(p['raA'],p['deA']),u(p['raB'],p['deB']);print('members in fine mask',ua.mean(),ub.mean())
# local coverage: U share within 0.1 deg box
c=np.cumsum(np.cumsum(np.pad(U.astype(int),((1,0),(1,0))),0),1)
def cov(ra,de,h=5):
    i=np.floor((ra-120)*100).astype(int);j=np.floor((de+7)*100).astype(int);a,b,d,e=np.clip(i-h,0,12500),np.clip(i+h+1,0,12500),np.clip(j-h,0,1400),np.clip(j+h+1,0,1400);return (c[b,e]-c[a,e]-c[b,d]+c[a,d])/(2*h+1)**2
r=np.load('rand.npz');cr=cov(r['ra'],r['de']);cl=cov(np.r_[p['raA'],p['raB']],np.r_[p['deA'],p['deB']])
print('fine coverage near members %.3f, near randoms %.3f'%(cl.mean(),cr.mean()),'by group members',[cl[np.tile(G,2)==g].mean().round(3) for g in range(3)])
both=ua&ub
rng=np.random.default_rng(2)
for nm,s in (('all',ALL),('both in U',both),('not both in U',~both)):
    for g in range(3):
        k=np.where(s&(G==g))[0];b=prof(g,k,c=1)[2];bs=np.std([prof(g,rng.choice(k,len(k)),c=1)[2] for _ in range(200)],0);print(nm,g,len(k),b.round(3),'+-',bs.round(3))
