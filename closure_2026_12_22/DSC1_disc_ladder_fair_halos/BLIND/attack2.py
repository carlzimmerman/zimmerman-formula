# fair second chance for halos; same freedom for the law
from ext import *
import sys
a=pd.read_pickle(sys.argv[2] if len(sys.argv)>2 else 'clean.pkl'); R={}; foot=sys.argv[1]
W=dict(shift=1.0,slope=1.0,curv=1.0,dc=0.3,kg=1.0,nu=1.0,la=1.0,lst=1.0,lR=0.5)
law0=Fit(a,mk('law',foot)).fit()['L']; print(foot,'law -2lnL',round(law0,1),len(a))
def rep(tag,L,p,q): R[tag]=dict(G=round(L-law0,1),p=p,own=q['sc'].round(3).tolist()); print('%-48s G %6.1f'%(tag,L-law0),{k:round(float(v),2) for k,v in p.items()},'own',q['sc'].round(3),flush=True)
def one(tag,mkf,names,x0=None):
    L,p,q,F=freefit(a,mkf,names,W,x0); rep(tag,L,p,q); return F,q
def zero(tag,M): F=Fit(a,M); q=F.fit(); rep(tag,q['L'],{},q)
for m in MODELS[1:]: zero(m+' as frozen',mk(m,foot))
print('-- other honest readings of the published relations')
for m in('moster','behroozi','lensing'): zero(m+' mean of log M',mk(m,foot,mode='log'))
for n,rel,s in(('moster',ms_moster,0.15),('behroozi',ms_behroozi,0.218)):
    for e in(0.15,):
        zero(n+' mean log M, star mass error %.2f folded in'%e,XModel(n,rel=mean_halo(rel,np.hypot(s,e),'log')))
g,v=mean_halo(ms_behroozi,0.218,'log'); zero('behroozi mean log M, Mvir to M200c (-0.07)',XModel('behroozi',rel=(g,v-0.07)))
print('-- free halo relation (prior 1 dex, 1 per dex; conc 0.3 dex)')
for m in MODELS[1:]:
    one(m+' free mass',lambda p:XModel(m,p=p),['shift']); one(m+' free mass+slope',lambda p:XModel(m,p=p),['shift','slope'])
    one(m+' free mass+slope+conc',lambda p:XModel(m,p=p),['shift','slope','dc'])
print('-- halo mass a power law of ordinary mass, conc Dutton-Maccio')
F,q=one('power law of Mb',lambda p:XModel('moster',p=p,bymass=True),['shift','slope'])
one('power law of Mb + conc',lambda p:XModel('moster',p=p,bymass=True),['shift','slope','dc'])
one('power law of Mb + curvature + conc',lambda p:XModel('moster',p=p,bymass=True),['shift','slope','curv','dc'])
print('-- gas-rich in lighter halos')
for m in('moster','lensing','count'): one(m+' gas term',lambda p:XModel(m,p=p),['kg']); one(m+' free mass+slope+gas',lambda p:XModel(m,p=p),['shift','slope','kg'])
print('-- cores / contraction')
for m in MODELS[1:]:
    zero(m+' DC14 cores',XModel(m,core='dc14',p={})); 
for m in('moster','lensing','count'):
    zero(m+' contraction 0.8',XModel(m,core='nu',p=dict(nu=0.8))); one(m+' contraction/expansion free',lambda p:XModel(m,core='nu',p=p),['nu'])
one('moster DC14 free mass+slope+gas',lambda p:XModel('moster',core='dc14',p=p),['shift','slope','kg'])
print('-- same freedom for the law')
mkl=lambda p:XModel('law',a0=A0[foot],p=p)
one('law a0 free',mkl,['la']); one('law a0 and star mass free',mkl,['la','lst']); 
one('Mb^1/4 only, a0 free',lambda p:XModel('btfr',a0=A0[foot],p=p),['la'])
json.dump(R,open('attack2_%s.json'%foot,'w'),indent=0,default=float)
