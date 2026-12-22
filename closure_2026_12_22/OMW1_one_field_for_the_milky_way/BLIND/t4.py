import lib as L, time, math, json
from lib import *
ET=json.load(open(WK+'epstau.json')); E,T=ET['eps'],ET['tau']
D=Data(E,T); out={}
GR=dict(e=np.concatenate([[0],np.geomspace(.001,.5,28)]),rend=np.geomspace(18,400,60),s=np.linspace(.5,2.2,60),a0=np.linspace(.6,2.2,60),mgas=np.concatenate([np.linspace(0,3,46)]))
def prof(f,name,fixed=None,prior=True):
    """chi2 profile over one number, star mass fitted (with prior) unless name=='s'"""
    ch=[];ss=[]
    for v in GR[name]:
        if name=='s': c=sum(rows(D,formB(f,s=v,**(fixed or {}))).values()); s=v
        else:
            kw=dict(fixed or {}); kw[name]=v; x,_,c,_=fitB(D,f,prior=PRI if prior else None,**kw); s=x[0]
        ch.append(c);ss.append(s)
    return np.array(ch),np.array(ss)
def summ(g,ch,base):
    i=int(np.argmin(ch)); fine=np.linspace(g[max(i-2,0)],g[min(i+2,len(g)-1)],400); cs=np.interp(fine,g,ch) if i in(0,len(g)-1) else CubicSpline(g,ch)(fine); j=int(np.argmin(cs)); mn=min(cs[j],ch[i])
    gg=np.linspace(g[0],g[-1],20000); ok=gg[np.interp(gg,g,ch)<=mn+1]; o2=gg[np.interp(gg,g,ch)<=mn+4]
    return dict(best=float(fine[j]),lo1=float(ok.min()) if len(ok) else None,hi1=float(ok.max()) if len(ok) else None,lo2=float(o2.min()),hi2=float(o2.max()),chi2=float(mn),gain=float(base-mn))
for f in FT:
    b0=fitB(D,f)[2]; print('===',f,'base %.2f'%b0); out[f]={}
    for n,nm in (('e','a outside pull/a0'),('rend','b cloud ends kpc'),('s','c star mass free'),('a0','d a0 x footing'),('mgas','e gas 1e11 in 250 kpc')):
        ch,ss=prof(f,n); r=summ(GR[n],ch,b0); r['s']=float(ss[int(np.argmin(ch))]); r['p']=float(chi2d.sf(r['chi2'],30)); out[f][n]=r
        print('%-24s best %.4g  1sig [%.4g,%.4g] 2sig [%.4g,%.4g] gain %.1f chi2 %.1f p %.2g s %.3f'%(nm,r['best'],r['lo1'],r['hi1'],r['lo2'],r['hi2'],r['gain'],r['chi2'],r['p'],r['s']))
    for n,nm in (('e','a+c'),('rend','b+c')):
        ch,ss=prof(f,n,prior=False); r=summ(GR[n],ch,b0); r['s']=float(ss[int(np.argmin(ch))]); r['p']=float(chi2d.sf(r['chi2'],30)); out[f][nm]=r
        print('%-24s best %.4g  1sig [%.4g,%.4g] gain %.1f chi2 %.1f p %.2g s %.3f'%(nm,r['best'],r['lo1'],r['hi1'],r['gain'],r['chi2'],r['p'],r['s']))
    x,c,ch,rw=fit(D,lambda x:formB(f,s=x[0],e=max(x[1],0),a0=x[2]),[1.,.03,1.3],[.05,.01,.05],PRI,lo=[.3,0,.4],hi=[2.5,1,4])
    out[f]['a+d']=dict(s=x[0],e=x[1],a0=x[2],chi2=ch,gain=b0-ch,p=float(chi2d.sf(ch,30)),ee=c[1,1]**.5,ea0=c[2,2]**.5)
    print('a+d',out[f]['a+d'],{k:round(v,1) for k,v in rw.items()})
    # is the outside pull within the record?
    er={'canonical':.0127,'alt':.0105}[f]; print('record e=%.4f: chi2 %.1f'%(er,fitB(D,f,e=er)[2]), 'gas 1.0: %.1f'%fitB(D,f,mgas=1.)[2])
json.dump(out,open(WK+'mend.json','w'),indent=1)
