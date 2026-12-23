# DSC2 second reader: addendum A1, line and spread together, own program
from model import *
import sys,time
EG=np.round(np.arange(0.04,0.2001,0.02),2); UQ=(np.arange(400)+0.5)/400
def qtab(rel,sig):
    ms=rel(LM); out=np.empty((len(LS),len(UQ)))
    for i,l in enumerate(LS):
        w=LNN-0.5*((l-ms)/max(sig,1e-3))**2; w=np.exp(w-w.max()); c=np.cumsum(w); c/=c[-1]; out[i]=np.interp(UQ,c,LM)
    return out
def spread(a,how,axis=-1):
    if how=='mad': m=np.median(a,axis=axis,keepdims=True); return 1.4826*np.median(np.abs(a-m),axis=axis)
    q=np.percentile(a,[16,84] if how=='1684' else [2.5,97.5],axis=axis); return (q[1]-q[0])/2/(1.0 if how=='1684' else 1.96)
class A1:
    def __init__(s,reading='logmean',opt=None,hs=1.0,cs=0.11,tilt=2.0,errf=1.0,how='mad',nd=30,seed=3,emax=0.2,emin=0.04,seps=None):
        s.how=how; s.hs=hs; s.cs=cs; s.tilt=tilt; s.errf=errf; s.rng=np.random.default_rng(seed); s.EG=EG[(EG<=emax+1e-6)&(EG>=emin-1e-6)]; s.nd=nd
        s.R=[]
        for e in s.EG:
            r=Run(reading,{**(opt or {}),'sig':float(e)}); r.S={k:r.setup(k) for k in r.models}; s.R.append(r)
        r=s.r=s.R[0]; s.models=r.models; s.idx=r.idx; s.nb=r.nb; x=r.x
        s.Q={}
        if hs>0:
            for h,rel,sg in (('moster',moster,0.15*hs),('behroozi',behroozi,0.218*hs)):
                T=qtab(rel,sg); m=(np.log10((10**T).mean(1)) if reading=='logmean' else T.mean(1)); s.Q[h]=T-m[:,None]
            s.Q['count']=s.Q['lensing']=s.Q['moster']
        s.sw=PR['p1']*x.e_W50.values/x.W50.values/np.log(10); s.sD=np.clip(x.e_Dist.values/x.Dist.values/np.log(10),0,0.3); s.inc=x.inc.values
        s.sp={}; s.smin={}; s.line={}; s.pen={}; s.C={}
        for k in s.models:
            sp=[];sm=[];li=[]
            for q,r in enumerate(s.R):
                S=r.S[k]; sp.append([spread(S['y'][i],how) for i in s.idx]); y=s.draw(k,q,nd)-r.F[k][None,:]; sm.append([spread(y[:,i].ravel(),how) for i in s.idx]); li.append(float(S['m']@S['Ci']@S['m']))
            s.sp[k]=np.array(sp); s.smin[k]=np.array(sm); s.line[k]=np.array(li); er2=s.er2(s.sp[k]); s.pen[k]=np.where(s.smin[k]>s.sp[k],(s.smin[k]-s.sp[k])**2/er2,0).sum(1); s.C[k]=s.line[k]+s.pen[k]
    def er2(s,sp): return ((1.17*sp/np.sqrt(s.nb))**2+0.003**2)*s.errf**2
    def draw(s,k,q,nd):
        r=s.R[q]; n=r.n; g=s.rng; cw=np.cumsum(r.w,1); u=g.random((nd,n)); j=np.stack([np.searchsorted(cw[i],u[:,i]) for i in range(n)],1) if False else (u[:,:,None]>cw[None,:,:]).sum(2)
        j=np.minimum(j,len(r.dl)-1); st=r.dl[1]-r.dl[0]; ls=r.lms[None,:]+r.dl[j]+st*(g.random((nd,n))-0.5)
        dD=s.sD*g.normal(size=(nd,n)); ls=ls+2*dD; lh=r.lmhi+2*dD; rr=r.r*10**(1.012*dD); dm=0;dc=0
        if k[0] in HAL:
            if s.hs>0:
                T=s.Q[k[0]]; a=np.clip((ls-LS[0])/(LS[1]-LS[0]),0,len(LS)-1.001); i0=a.astype(int); f=a-i0; c=g.integers(0,len(UQ),(nd,n)); dm=T[i0,c]*(1-f)+T[i0+1,c]*f
            dc=s.cs*g.normal(size=(nd,n))
        v=logV(k[0],ls,lh,rr,FOOT[k[1]] if k[1] else 0,r.T,dm,dc)
        v=v+s.sw*g.normal(size=(nd,n))
        if s.tilt>0: it=np.clip(s.inc+s.tilt*g.normal(size=(nd,n)),20,90); v=v+PR['p1']*(np.log10(np.sin(np.radians(it)))-np.log10(np.sin(np.radians(s.inc))))
        return v
    def score(s,lv):   # lv (N,n): C of every model for made-up speeds
        N=len(lv); out={}
        for k in s.models:
            best=None
            for q,r in enumerate(s.R):
                m=np.empty((N,len(s.idx))); sp=np.empty_like(m); F=r.F[k].astype(np.float32)
                for b,i in enumerate(s.idx): y=lv[:,i]-F[i]; m[:,b]=np.median(y,1); sp[:,b]=spread(y,s.how,1)
                c=np.einsum('ji,ik,jk->j',m,r.S[k]['Ci'],m)+np.where(s.smin[k][q]>sp,(s.smin[k][q]-sp)**2/s.er2(sp),0).sum(1); best=c if best is None else np.minimum(best,c)
            out[k]=best
        return out
    def mock(s,k,N):
        q=int(np.argmin(s.C[k])); r=s.R[q]; pr=r.prior(k); g=s.rng; out=[]
        ex=np.sqrt(np.maximum(s.sp[k][q]**2-s.smin[k][q]**2,0))
        for a in range(0,N,20):
            n=min(20,N-a); lv=s.draw(k,q,n)+(g.normal(size=(n,len(pr)))*np.sqrt(pr))@r.D[k]; P=g.normal(size=(n,2))@np.linalg.cholesky(r.wcov).T; lv=lv+P[:,:1]+P[:,1:]*r.xw[None,:]
            for b,i in enumerate(s.idx): lv[:,i]+=ex[b]*g.normal(size=(n,len(i)))+0.008*g.normal(size=(n,1))
            out.append(s.score(lv.astype(np.float32)))
        return {m:np.concatenate([o[m] for o in out]) for m in s.models}
    def words(s,N=40):
        M={k:s.mock(k,N) for k in s.models}; res={}; mc={k:float(s.C[k].min()) for k in s.models}
        for ft in FOOT:
            L=('law',ft); R={}; ws=[]
            for h in HAL:
                k=(h,None); G=mc[k]-mc[L]; gh=M[k][k]-M[k][L]; gl=M[L][k]-M[L][L]; w='LAW NEARER' if G>10 and G>np.percentile(gh,97.5) else ('HALO NEARER' if G<-10 and G<np.percentile(gl,2.5) else 'CANNOT TELL'); ws.append(w)
                R[h]=dict(G=G,word=w,halo_true=np.percentile(gh,[2.5,50,97.5]).tolist(),law_true=np.percentile(gl,[2.5,50,97.5]).tolist())
            R['lane']='FAVOUR THE LAW' if all(w=='LAW NEARER' for w in ws) else ('FAVOUR HALOS' if 'HALO NEARER' in ws else 'STILL CANNOT TELL'); R['law_C']=mc[L]; R['law_limit']=float(np.percentile(M[L][L],97.5)); res[ft]=R
        res['best_e']={'_'.join(filter(None,k)):float(s.EG[np.argmin(s.C[k])]) for k in s.models}
        res['line_pen']={'_'.join(filter(None,k)):[float(s.line[k][np.argmin(s.C[k])]),float(s.pen[k][np.argmin(s.C[k])])] for k in s.models}
        return res
    def line_G(s): return {ft:{h:float(s.C[(h,None)].min()-s.C[('law',ft)].min()) for h in HAL} for ft in FOOT}
def brief(nm,w):
    t=f"{nm:30s}"
    for ft in FOOT: t+=f" | {ft[:5]} {w[ft]['lane']:17s} "+' '.join(f"{w[ft][h]['G']:+.0f}{w[ft][h]['word'][0]}" for h in HAL)
    print(t+' | e '+' '.join(f"{v:.2f}" for v in w['best_e'].values())+' | line+spread '+' '.join(f"{a:.0f}+{b:.0f}" for a,b in w['line_pen'].values()),flush=True)
V=[('base',{}),('w1 halo scatter halved',dict(hs=0.5)),('w2 no conc scatter',dict(cs=0.0)),('w3 tilt error 0',dict(tilt=0.0)),('w4 tilt error 4',dict(tilt=4.0)),('w5 above 9.5',dict(opt=dict(mlo=9.5))),('w6 McGaugh star masses',dict(opt=dict(star='M'))),('w7 ring 0.7',dict(opt=dict(fr=0.7))),('w8 spread error doubled',dict(errf=2.0))]
X=[('16-84 half range',dict(how='1684')),('95 per cent range',dict(how='95')),('halo scatter x0.25',dict(hs=0.25)),('halo scatter 0',dict(hs=0.0)),('halo and conc scatter 0',dict(hs=0.0,cs=0.0)),('w1 and w2 together',dict(hs=0.5,cs=0.0)),('halo x0.25, conc x0.5',dict(hs=0.25,cs=0.055)),('e at least 0.12',dict(emin=0.12)),('w1, e at least 0.12',dict(hs=0.5,emin=0.12)),('width slope 1.00',dict(opt=dict(width=dict(p0=PR['p0'],p1=1.0,cov=PR['cov'])))),('below 11.0',dict(opt=dict(mhi=11.0))),('below 10.5',dict(opt=dict(mhi=10.5)))]
if __name__=='__main__':
    what,rd=sys.argv[1],sys.argv[2]; res={}
    if what=='base':
        s=A1(rd); print(rd,'n',s.r.n); print('step   n   measured (law) '+' '.join('/'.join(filter(None,k))[:12].rjust(12) for k in s.models)+'   (smallest spread at each best e)')
        for b in range(len(s.idx)): print(f"{EDG[s.r.bins[b]]:5.2f} {s.nb[b]:4d}   {s.sp[('law','canonical')][0,b]:.3f}        "+' '.join(f"{s.smin[k][np.argmin(s.C[k]),b]:12.3f}" for k in s.models))
        for b in range(len(s.idx)): print(f"{EDG[s.r.bins[b]]:5.2f} measured about each model   "+' '.join(f"{s.sp[k][np.argmin(s.C[k]),b]:12.3f}" for k in s.models))
        for k in s.models: print('/'.join(filter(None,k)).ljust(14),'line',np.round(s.line[k],0),'spread',np.round(s.pen[k],0))
        w=s.words(40); brief('base 40',w); res['base40']=w; w=s.words(200); brief('base 200',w); res['base200']=w
        for ft in FOOT:
            for h in HAL: print(ft,h,f"G {w[ft][h]['G']:+.1f} halo true",np.round(w[ft][h]['halo_true']),'law true',np.round(w[ft][h]['law_true']))
        res['tab']={'nb':s.nb.tolist(),'measured':{'_'.join(filter(None,k)):s.sp[k][np.argmin(s.C[k])].tolist() for k in s.models},'smin':{'_'.join(filter(None,k)):s.smin[k][np.argmin(s.C[k])].tolist() for k in s.models}}
    else:
        for nm,o in (V[1:] if what=='w' else X): s=A1(rd,**o); w=s.words(40); brief(nm,w); res[nm]=w; json.dump(res,open(f'a1_{what}_{rd}.json','w'))
    json.dump(res,open(f'a1_{what}_{rd}.json','w'))
