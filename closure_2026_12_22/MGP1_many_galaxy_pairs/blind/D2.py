from D import *
H=lambda *a:go(*a,nb=60)
from fit import *
out={}
import os
# second unmeasured draw
out['main2']=H('main','main2')
out['v1500']=go('v1500','v1500',vc=1500.,nb=60)
if os.path.exists('sp_t06.npy'): out['t06']=H('t06','t06')
out['z10']=H('z10','main');out['both']=H('both','main')
p=np.load('res_replay.npy',allow_pickle=True).item()
for k,(D,e,A,B) in out.items(): print(k,'none S %.2f'%grade(D,e,np.ones(4))[0],{m:round(float(grade(D,e,p[m]/p['none'])[0]),2) for m in p if m not in('none','start')})
# alternatives on main: fixed narrow cut, median |dv|
d=np.load('dp_main.npz');s=np.load('sp_main.npy');w=weights(s[:,2],d['mt'])
for vc in (400,500,700):
    k=abs(d['dv'])<vc;q=abs(s[:,1])<vc
    a=rings(d['R'][k],d['dv'][k],d['mt'][k],None,vc);b=rings(s[q,0],s[q,1],s[q,2],w[q],vc);print('cut',vc,'D',np.round(a[:,0]/b[:,0],3),'floors',np.round(a[:,1],2),np.round(b[:,1],2))
for lo,hi in zip(ED[:-1],ED[1:]):
    k=(d['R']>=lo)&(d['R']<hi)&(abs(d['dv'])<500);q=(s[:,0]>=lo)&(s[:,0]<hi)&(abs(s[:,1])<500)
    print(lo,'rms|dv|<500: ',round(float(np.sqrt(np.mean(d['dv'][k]**2))),1),round(float(np.sqrt(np.average(s[q,1]**2,weights=w[q]))),1),'quiescent share desi',np.round((d['q1'][k].mean()+d['q2'][k].mean())/2,3),'floor-free |dv|>500 share',np.round((abs(d['dv'][(d['R']>=lo)&(d['R']<hi)])>500).mean(),3),np.round(np.average(abs(s[(s[:,0]>=lo)&(s[:,0]<hi),1])>500,weights=w[(s[:,0]>=lo)&(s[:,0]<hi)]),3))
