from D import *
f=np.load('D_main.npz');D,e=f['D'],f['e']
r=np.load('res4.npy',allow_pickle=True).item();r.update(np.load('res3.npy',allow_pickle=True).item())
base=np.load('res_replay.npy',allow_pickle=True).item()
for q in ('can0','can0.95','can3.5'):
    p=base[q]/base['none'];t=np.array([.98,.955,.90,.81]);r['diluted '+q]=t*p+1-t
for n,p in r.items(): print('%-26s'%n,np.round(p,3),'S %.2f lnA %.2f'%grade(D,e,p),'rings 1-3: %.2f'%grade(D[:3],e[:3],p[:3])[0])
# sky split and pair separations
d=np.load('dp_main.npz');s=np.load('sp_main.npy')
g=d['dec']>np.median(d['dec']);
for nm,k in (('dec hi',g),('dec lo',~g),('NGC',(d['ra']>90)&(d['ra']<280)),('SGC',~((d['ra']>90)&(d['ra']<280))),('both quiesc',d['q1']&d['q2']),('any blue',~(d['q1']&d['q2']))):
    a=rings(d['R'][k],d['dv'][k],d['mt'][k]);print(nm,k.sum(),'s',np.round(a[:,0],0),'floor',np.round(a[:,1],2))
w=weights(s[:,2],d['mt'])
for ax in range(3):
    k=s[:,8]==ax;print('sim axis',ax,np.round(rings(s[k,0],s[k,1],s[k,2],w[k])[:,0],0))
# median cap m per ring
from replay import *
P=np.load('P.npy',allow_pickle=True).item();dd=np.linalg.norm(P['x'],axis=1)
M1=Menc(dd,P['M1'],P['r1']);M2=Menc(dd,P['M2'],P['r2'])
for ft in ('can','alt'):
  a0=a0u(ft);m1=np.minimum(mheld(P['b1'],a0),dd*np.sqrt(a0/(G*np.maximum(M2-P['b2'],1e5))))
  print(ft,'median held m of galaxy 1 at d 50-100-200-350-500-1000-4000',[round(float(np.median(m1[(dd>=l)&(dd<h)])),1) for l,h in zip([.05,.1,.2,.35,.5,1],[.1,.2,.35,.5,1,4])])
