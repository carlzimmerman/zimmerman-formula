"""Blind check: does N change with star mass as a constant, a smooth rise or a step? Fine bins, model evaluated lens by lens.
Also the systematic variants of the primary bins."""
import json
from stacklib import *
from scipy.optimize import minimize
from astropy.io import fits
from scipy.spatial import cKDTree
LMg=law.LM; rg=np.random.default_rng(5); out={}
class Set:
    def __init__(s,S,m,base,edges,**kw):
        s.st=[]
        for a,b in zip(edges[:-1],edges[1:]):
            q=base&np.isfinite(m)&(np.nan_to_num(m)>=a)&(np.nan_to_num(m)<b)
            if (q&S.meas).sum()<60: continue
            t=S.stack(q,m=m,**kw); t.lo,t.hi=a,b; t.ic=t.icov(); t.d=t.ds[RING].copy(); s.st.append(t)
        s.L=[np.linalg.cholesky(np.linalg.inv(t.ic)) for t in s.st]
    def pred(s,f,key):
        x=np.broadcast_to(f(LMg),LMg.shape); T=np.exp(np.array([np.interp(LMg+x,LMg,TAB[key][:,k]) for k in RING])); return np.array([(t.H[RING]*T).sum(1) for t in s.st])
    def chi(s,f,key,D=None):
        p=s.pred(f,key); D=[t.d for t in s.st] if D is None else D; return sum((d-q)@t.ic@(d-q) for t,d,q in zip(s.st,D,p))
    def fits(s,key,D=None,edges=None,full=False):
        r={}
        g=np.arange(-1.5,2.2,.02)
        # tables of chi2 per bin for constant N; step edges lie on bin edges so this is exact
        P=np.array([s.pred(lambda x:np.full_like(x,v),key) for v in g]) if not hasattr(s,'_P'+key) else getattr(s,'_P'+key); setattr(s,'_P'+key,P)
        D=np.array([t.d for t in s.st]) if D is None else np.asarray(D)
        C=np.array([[ (D[b]-P[i,b])@t.ic@(D[b]-P[i,b]) for b,t in enumerate(s.st)] for i in range(len(g))])
        c=C.sum(1); r['const']=(c.min(),dict(N=10**g[c.argmin()]))
        best=None; prof=[]
        for e in range(1,len(s.st)):
            a=C[:,:e].sum(1); b=C[:,e:].sum(1); v=a.min()+b.min(); prof.append((s.st[e].lo,v,10**g[a.argmin()],10**g[b.argmin()]))
            if best is None or v<best[0]: best=(v,dict(edge=s.st[e].lo,N1=10**g[a.argmin()],N2=10**g[b.argmin()]))
        r['step']=best; r['step_profile']=prof
        # smooth: log N = a + b (x-11.1); evaluated lens by lens on a pre-computed grid
        ag=np.arange(-0.6,1.6,.04); bg=np.arange(-2,4.01,.1)
        nm='_S'+key
        if not hasattr(s,nm): setattr(s,nm,np.array([[s.pred(lambda x:a+b*np.clip(x-11.1,-1,1.2),key) for b in bg] for a in ag]))
        Q=getattr(s,nm); d=D[None,None]-Q; cs=sum(np.einsum('abi,ij,abj->ab',d[:,:,k],t.ic,d[:,:,k]) for k,t in enumerate(s.st)); i,j=np.unravel_index(cs.argmin(),cs.shape)
        sl=cs.min(0); l,h=rng(bg,sl); r['smooth']=(cs.min(),dict(logN_at_11_1=ag[i],slope=bg[j],slope2sig=[l,h],sig_from_flat=float(np.sqrt(max(0,sl[np.argmin(abs(bg))]-cs.min())))))
        return r
def show(name,s,key,mocks=0):
    r=s.fits(key); nd=3*len(s.st); print('\n%s %s: %d bins, %d data'%(name,key,len(s.st),nd))
    print('   per bin N:',' '.join('%.2f:%.1f[%.1f,%.1f]'%(t.lo,*[t.N(key)[k] for k in('N','lo','hi')]) for t in s.st))
    print('   constant (1): chi2 %.1f/%d N %.2f | smooth (2): %.1f/%d log N(11.1) %.2f slope %.2f [%.2f,%.2f], rise %.1f sigma | step (3): %.1f/%d edge %.2f N %.2f -> %.2f'%(r['const'][0],nd-1,r['const'][1]['N'],r['smooth'][0],nd-2,r['smooth'][1]['logN_at_11_1'],r['smooth'][1]['slope'],*r['smooth'][1]['slope2sig'],r['smooth'][1]['sig_from_flat'],r['step'][0],nd-3,r['step'][1]['edge'],r['step'][1]['N1'],r['step'][1]['N2']))
    print('   step profile',' '.join('%.2f:%.1f(%.1f->%.1f)'%p for p in r['step_profile']))
    o={k:(float(v[0]),{a:(np.asarray(b).tolist()) for a,b in v[1].items()}) for k,v in r.items() if k!='step_profile'}; o['ndata']=nd; o['step_profile']=[list(map(float,p)) for p in r['step_profile']]
    if mocks:
        a,b=r['smooth'][1]['logN_at_11_1'],r['smooth'][1]['slope']; ps=s.pred(lambda x:a+b*np.clip(x-11.1,-1,1.2),key); q=r['step'][1]; pt=s.pred(lambda x:np.where(x>=q['edge']-1e-9,np.log10(q['N2']),np.log10(q['N1'])),key)
        pt=np.array([ (t.H[RING]*np.exp(np.array([np.interp(LMg+np.log10(q['N2'] if t.lo>=q['edge']-1e-9 else q['N1']),LMg,TAB[key][:,k]) for k in RING]))).sum(1) for t in s.st])
        def md(p):
            v=[]
            for _ in range(mocks):
                D=[x+L@rg.standard_normal(3) for x,L in zip(p,s.L)]; f=s.fits(key,D); v.append(f['smooth'][0]-f['step'][0])
            return np.array(v)
        obs=r['smooth'][0]-r['step'][0]; u,w=md(ps),md(pt)
        print('   chi2(smooth)-chi2(step): data %.1f ; mocks from the smooth fit median %.1f [%.1f,%.1f], from the step fit median %.1f [%.1f,%.1f] ; P(smooth mock >= data) %.2f, P(step mock <= data) %.2f'%(obs,*np.percentile(u,[50,2.5,97.5]),*np.percentile(w,[50,2.5,97.5]),(u>=obs).mean(),(w<=obs).mean()))
        o['mock']=dict(obs=float(obs),smooth=np.percentile(u,[2.5,50,97.5]).tolist(),step=np.percentile(w,[2.5,50,97.5]).tolist(),p_smooth=float((u>=obs).mean()),p_step=float((w<=obs).mean()))
    out[name+' '+key]=o
W=Sample('W'); T=W.T; ok=np.isfinite(T['med']); S=Sample('S'); Q=S.T; okS=np.isfinite(Q['med'])&(Q['md']>5); mid=(Q['med']+Q['md'])/2
C5=[10.6,10.9,11.1,11.3,11.5,11.7]; F=np.round(np.arange(10.6,11.71,.1),2)
sets={'WIDE 5 bins':Set(W,T['med'],ok,C5),'WIDE 0.1 dex':Set(W,T['med'],ok,F),'WIDE red 0.1 dex':Set(W,T['med'],ok&(T['ur']>2.2),F),'WIDE blue 0.1 dex':Set(W,T['med'],ok&(T['ur']<=2.2),F),
 'WIDE + lost lenses 0.1 dex':Set(W,T['m'],np.isfinite(T['m'])&(T['m']<11.7),F),
 'DESI KiDS mass 5 bins':Set(S,Q['med'],okS,C5),'DESI LOGMSTAR 5 bins':Set(S,Q['md'],okS,C5),'DESI mid 5 bins':Set(S,mid,okS,C5),'DESI mid 0.1 dex':Set(S,mid,okS,F)}
for n,s in sets.items():
    for k in('can_1000','alt_1000'): show(n,s,k,300 if '0.1' in n and k[0]=='c' and 'blue' not in n or n in('WIDE 5 bins','DESI mid 5 bins') else 0)
print('\n--- variants of the WIDE bins, N canonical / alt')
B=fits.getdata('_external_data/lam1_kids_bright_2026_11_03/KiDS_DR4_brightsample.fits',1)
x=lambda a,d:np.c_[np.cos(np.deg2rad(d))*np.cos(np.deg2rad(a)),np.cos(np.deg2rad(d))*np.sin(np.deg2rad(a)),np.sin(np.deg2rad(d))]
t=cKDTree(x(np.asarray(B['RAJ2000'],float),np.asarray(B['DECJ2000'],float))); mk=np.asarray(B['masked'])
def rgood(tag,regs):
    R=[np.load(TMP+f'rand_{tag}_{r}.npz') for r in regs]; _,j=t.query(x(np.concatenate([q['ra'] for q in R]),np.concatenate([q['dec'] for q in R]))); return mk[j]==0
Z=Sample('W','_z4'); ZS=Sample('S','_z4'); gw,gs=rgood('W',('north','south')),rgood('S',('north',))
var={}
for nm,A,m,base,gd,zz in(('WIDE',W,T['med'],ok,gw,Z),('DESI mid',S,mid,okS,gs,ZS)):
    for a,b in zip(C5[:-1],C5[1:]):
        q=base&(np.nan_to_num(m)>=a)&(np.nan_to_num(m)<b); s0=A.stack(q,m=m)
        v={'plain':s0,'no boost':A.stack(q,m=m,boost=False),'no random subtraction':A.stack(q,m=m,rand=False),'randoms in lens mask':A.stack(q,m=m,rmask=gd),'sources z_l+0.4':zz.stack(q,m=m)}
        line={}
        for n,s in v.items():
            u=s.N('can_1000'); w=s.N('alt_1000'); line[n]='%.1f [%.1f,%.1f] / %.1f'%(u['N'],u['lo'],u['hi'],w['N']); var.setdefault(nm+' %.1f'%a,{})[n]=dict(can=u,alt=w)
        u=s0.N('can_3000'); line['3 Mpc cut']='%.1f [%.1f,%.1f]'%(u['N'],u['lo'],u['hi'])
        c=s0.cov.copy(); s0.cov=np.diag(np.maximum(s0.err,s0.shape)**2); u=s0.N('can_1000'); line['diagonal, larger error']='%.1f [%.1f,%.1f]'%(u['N'],u['lo'],u['hi']); s0.cov=c
        for r,l in(([1],'60-100'),([2],'100-160'),([3],'160-250')): u=s0.N('can_1000',r); line[l]='%.1f [%.1f,%.1f]'%(u['N'],u['lo'],u['hi'])
        print(nm,a,line); print('      boost lens mask',np.round(v['randoms in lens mask'].boost,3)); var[nm+' %.1f'%a]['text']=line
out['variants']=var; json.dump(out,open(HERE+'part5.json','w'),indent=1,default=float)
