# attacks on the sample without the galaxy with broken light (UGC1750); canonical first, alt where asked
from ext import *
import sys
R={}
S=load_S();P=load_P();A=load_A()
raw=pd.concat([S,P,A],ignore_index=True); raw=raw[raw.name!='AHCJ021623.5+320013'].reset_index(drop=True)
a=budget(raw); a.to_pickle('clean.pkl')
def G4(a,foot='canonical',**k):
    l=Fit(a,mk('law',foot),**k).fit(); o={'law_own':l['sc'].round(3).tolist()}
    for m in MODELS[1:]:
        h=Fit(a,mk(m,foot),**k).fit(); o[m]=round(h['L']-l['L'],1); o[m+'_own']=h['sc'].round(3).tolist()
    return o
def pr(tag,o): R[tag]=o; print(tag,{k:v for k,v in o.items() if not k.endswith('_own')},'law own',o.get('law_own'),'halo own',[o.get(m+'_own') for m in MODELS[1:]],flush=True)
print('--- error budget (canonical)')
pr('as frozen',G4(a))
for f in A0: 
    for r in 'SPA': pr('only %s %s'%(r,f),G4(a[a.rung==r].reset_index(drop=True),f))
    pr('no S %s'%f,G4(a[a.rung!='S'].reset_index(drop=True),f))
for kw in(dict(vfloor=7),dict(vfloor=10),dict(ditilt=2),dict(ditilt=8),dict(use_listed_tilt=True),dict(sst=0.05),dict(sst=0.10),dict(sst=0.20),dict(sst=0.25),dict(sgas=0.10),dict(sst=0.25,vfloor=7,ditilt=8)):
    pr(str(kw),G4(budget(raw,**kw)))
print('--- same own scatter forced on both')
def common(a,foot='canonical'):
    o={}
    L=Fit(a,mk('law',foot)); l=L.fit()
    for m in MODELS[1:]:
        H=Fit(a,mk(m,foot)); h=H.fit(); 
        w=[]
        for sc in(l['sc'],h['sc']):
            w.append(round(H.chi(H.y,sc)[0]-L.chi(L.y,sc)[0],1))
        # equal TOTAL error per galaxy as well (law's budget, then halo's)
        s2=(L.s2.copy(),H.s2.copy())
        for u,sc in((s2[0],l['sc']),(s2[1],h['sc'])):
            L.s2=H.s2=u; w.append(round(H.chi(H.y,sc)[0]-L.chi(L.y,sc)[0],1))
        L.s2,H.s2=s2; o[m]=w
    return o
for f in A0: R['common '+f]=common(a,f); print(f,'[own scatter: laws, halos; whole error: laws, halos]',R['common '+f])
print('--- plain numbers: rms of misses after taking out one mean per rung, and after mean+slope with ordinary mass')
def rmsrow(a,F):
    o=[]
    for r in 'SPA':
        k=(a.rung==r).values; y=F.y[k]; x=np.log10(a.ms+a.mg)[k].values; p=np.polyfit(x,y,1); mad=1.4826*np.median(abs(y-np.median(y))); q=np.polyval(p,x)
        o+=[round(y.std(ddof=1),3),round(mad,3),round((y-q).std(ddof=2),3),round(p[0],3)]
    return o
print('      S: rms, robust, rms after slope, slope | P | A')
for m,k in(('law',{}),('count',{}),('moster',{}),('behroozi',{}),('lensing',{})):
    R['rms '+m]=rmsrow(a,Fit(a,mk(m,'canonical'))); print(m,R['rms '+m])
F=Fit(a,XModel('btfr',a0=A0['canonical'])); R['rms btfr']=rmsrow(a,F); print('Mb^1/4 only',R['rms btfr'])
json.dump(R,open('attack1.json','w'),indent=0,default=float)
