import lib as L, time, math, json
from lib import *
np.set_printoptions(precision=3,suppress=True,linewidth=180)
P0=np.log([206,205,183,184,159,155])
def parts(e,t):
    q=fit(Data(e,t),lambda p:free(p),P0,[.02]*6); rw=q[3]; return rw['D1'],sum(v for k,v in rw.items() if k[0]=='H'),q
def bis(fn,a,b,target,n=22):
    for _ in range(n):
        c=.5*(a+b)
        if fn(c)>target: a=c
        else: b=c
    return .5*(a+b)
e,t=2.4,.05
for it in range(6):
    e2=bis(lambda z:parts(z,t)[0],0,10,15.); t2=bis(lambda z:parts(e2,z)[1],0,.4,7.)
    d=abs(e2-e)+abs(t2-t)*20; e,t=e2,t2
    if d<1e-4: break
a,b,q=parts(e,t); print('eps %.3f km/s tau %.4f  D1 %.3f H %.3f'%(e,t,a,b),'free V',np.exp(q[0]),'tot',q[2],{k:round(v,2) for k,v in q[3].items()})
json.dump(dict(eps=e,tau=t,free=list(np.exp(q[0])),free_err=list(np.exp(q[0])*np.sqrt(np.diag(q[1]))),free_chi2=q[2],free_rows=q[3]),open(WK+'epstau.json','w'))
out={}
VAR=[('base',dict(),{})]+[('drop '+k,dict(drop=(k,)),{}) for k in DN]+[('tau 0',dict(tau=0.),{}),('tau x2',dict(tau=2*t),{}),('eps x2',dict(eps=2*e),{}),('H6 131+-13',dict(k6=(131.,13.)),{}),('PD plane',{},dict(reading='PD'))]
def mk(o): z=dict(eps=e,tau=t); z.update(o); return Data(**z)
for f in FT:
    D=mk({}); n=fitN(D,f); aN=n[2]+6
    print('\n====',f,'NFW2 chi2 %.2f'%n[2],'s %.3f lgM %.3f c %.2f'%(n[0][0],n[0][1],10**n[0][2]),{k:round(v,2) for k,v in n[3].items()})
    out[f]=dict(nfw=dict(chi2=n[2],s=n[0][0],lgM=n[0][1],c=10**n[0][2],rows=n[3]),var={})
    for nm,o,kw in VAR:
        D=mk(o); r=lane(D,f,**kw); nn=fitN(D,f); r['dNFW']=r['chi2']+2-(nn[2]+6); r['vsN']='WORSE' if r['dNFW']>6 else ('BETTER' if r['dNFW']<-6 else 'LEVEL WITH IT'); out[f]['var'][nm]=r
        print('%-11s s %.3f(%.3f) chi2 %.1f (prior %.1f) N %d p %.2g %s | b %+.4f+-%.4f (%.1f) %s | lnA %+.4f+-%.4f (%.1f) %s s_ab %.2f chi2ab %.1f | dNFW %+.1f %s | %s'%(nm,r['s'],r['es'],r['chi2'],r['prior'],r['N'],r['p'],r['overall'],r['b'],r['eb'],r['nb'],r['shape'],r['lnA'],r['elnA'],r['nl'],r['level'],r['s_ab'],r['chi2_ab'],r['dNFW'],r['vsN'],r['word']))
    r=out[f]['var']['base']; print('rows',{k:round(v,2) for k,v in r['rows'].items()})
json.dump(out,open(WK+'fits.json','w'),indent=1)
