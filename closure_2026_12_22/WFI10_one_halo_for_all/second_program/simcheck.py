from model import *
import time; t0=time.time()
H=dict(np.load('sky_hosts.npz'))
print('pool: matched mass at the pool edge',[match(k,np.ones(len(orph),bool))[hi].min().round(3) for k in LZ+tuple(x[:2] for x in SH)])
S,LM=[],[]
for c,(cls,z) in enumerate(zip(CLS,LZ)):
    k=(H['m']>=cls[0])&(H['m']<cls[1])&(H['z']>z[0])&(H['z']<z[1])&H['lone']; o=hosts(z,cls); r=calc(o,0,H['m'][k],np.ones(k.sum())); S.append(r['S'])
    print(cls,'sim lone hosts',len(o['M']),'lone share',round(o['share'],3),'satellites',round(1-o['cen'].mean(),4),'<log Mh>',r['lMh'].round(3),'scatter',round(o['sg'],3),'S',r['S'].round(2),'neighbours only',(weights(o,0,H['m'][k],np.ones(k.sum()))@0 if 0 else ''),time.time()-t0,flush=True)
    for x in (-.5,.5,1.): q=calc(o,x,H['m'][k],np.ones(k.sum())); print('   k',x,'d<lMh>',(q['lMh']-r['lMh']).round(3),'signal ratio',(q['S'][:7]/r['S'][:7]).round(3))
S=np.array(S); Rm=np.sqrt(.5*(RING[1:]**2+RING[:-1]**2)); lR=np.linspace(np.log(.055),np.log(1.02),400); T=np.exp(np.array([np.interp(lR,np.log(Rm),np.log(s)) if 0 else np.polyval(np.polyfit(np.log(Rm),np.log(s),3),lR) for s in S]))
# area-weighted ring means of the planted curve
E=[]
for t in T:
    e=[]
    for a,b in zip(RING[:-1],RING[1:]): R=np.sqrt(np.linspace(a*a,b*b,401)); R=.5*(R[1:]+R[:-1]); e.append(np.interp(np.log(R),lR,t).mean())
    E.append(e)
np.savez('plant_T.npz',T=T,lR=lR,E=np.array(E),S=S)
