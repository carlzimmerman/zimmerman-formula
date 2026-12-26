"""WBM21 with addendum A1, second program: WBM20's second program (orbit tables, companions, tables of every row) with the odds of a hidden star set by sign (RUWE), distance and brightness.
Commands: strong | skies FOOT TRUTH first last | (reading: second21_read.py). The first two never show a pair under 6 a0.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, time
for q in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ[q]='1'
import numpy as np
from scipy.special import expit
from scipy.stats import chi2
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.normpath(os.path.join(HERE,'..','..','WBM20_companion_census','second_program')))
import second_fit as F, second_orbits as O
DAT=F.DAT; FT=('can','alt'); NAME={'can':'canonical','alt':'alt'}
PN=['beta']+['A_'+g for g in ('old_near','old_far','solved','new')]+['m']+['a_'+g for g in ('old_near','old_far','solved','new')]+['r_1.02-1.05','r_1.05-1.10','r_over_1.10','d1','d2_1','d2_2','d2_3','d3']+['e_'+g for g in ('old_near','old_far','solved','new')]+['c']
NP=len(PN); I={'b':[0],'A':[1,2,3,4],'m':[5],'a':[6,7,8,9],'r':[10,11,12],'d1':[13],'d2':[14,15,16],'d3':[17],'e':[18,19,20,21],'c':[22]}
FORMS={'full':('r','d1','d2','d3'),'sd':('r','d1'),'sd2':('r','d1','d2'),'signs':('r',),'one':()}
def pairs():
    P=F.pairs(); P['bright']=np.concatenate([np.load(os.path.join(DAT,'kinds_%s.npz'%f))['bright'] for f in ('old','solved','new')]).astype(float)
    P['sign']=np.searchsorted([1.02,1.05,1.10],P['ruwe'],side='right'); P['ld']=np.log(P['d']/250); P['br']=P['bright']/2-7.5; P['ls2']=np.log(P['s']/2); P['dist3']=np.searchsorted([180,300],P['d']); P['main']=(P['th']>=4)&(P['ruwe']<1.10)
    return P
def sub(P,k): return {q:(z[k] if isinstance(z,np.ndarray) else {f:y[k] for f,y in z.items()}) for q,z in P.items()}
def subQ(Q,k): return {q:(z[k] if isinstance(z,np.ndarray) else z) for q,z in Q.items()}
def share(Q,P,t):
    h=np.clip(Q['h'],1e-5,.99); s=P['sign']; r=np.r_[0,t[10:13]]; d2=np.r_[0,t[14:17]]
    return expit(np.log(h/(1-h))+t[6:10][P['group']]+r[s]+(t[13]+d2[s])*P['ld']+t[17]*P['br']+t[22]*P['ls2'])
def model(Q,P,t):
    g=P['group']; be=t[0]; b=Q['bN']+be*(Q['bL']-Q['bN']); h=Q['hN']+be*(Q['hL']-Q['hN']); f=share(Q,P,t)
    lb=b[:,2]/b[:,1]; q=(1-f)*b[:,1]+f*h[:,1]; sh=f*h[:,1]/q; my=t[1:5][g]*(1+t[5]*np.log(P['M']/1.4))*lb+sh*(h[:,2]/h[:,1]-lb); cat=(1-f)*b[:,0]+f*h[:,0]
    return my,np.maximum((1-f)*b[:,4]/cat,0),f*h[:,4]/cat*(1+t[18:22][g])
def variance(Q,P,f):
    b=(Q['bN']+Q['bL'])/2; h=(Q['hN']+Q['hL'])/2; q=(1-f)*b[:,1]+f*h[:,1]; m1=((1-f)*b[:,2]+f*h[:,2])/q; m2=((1-f)*b[:,3]+f*h[:,3])/q; return np.maximum(m2-m1**2,.05)
def fit(Q,P,ut,ur,form='full',beta=None,slope=True,counts=True,csig=0.,passes=2,start=None):
    """Q and P hold only the pairs used. beta = None: free. Weights: spread expected with the share of the fit before (first pass: the census)"""
    row=Q['row']; v=np.hypot(ut,ur); y=(ut**2+Q['k']*ur**2-row['ferr']*(P['ctt']+Q['k']*P['crr']))/Q['C']; inn=v<row['cut']; g=P['group']; gs=[q for q in range(4) if (inn&(g==q)).sum()>20]; sg=[q for q in (1,2,3) if (P['sign']==q).sum()>20]
    if (P['sign']==0).sum()<=20: sg=sg[1:]                                 # no pairs of the zero kind: the next one is the zero
    fast=(v>F.FAST[0])&(v<F.FAST[1]); cell=g*12+P['sign']*3+P['dist3']; nc=48; No=np.bincount(cell[fast],minlength=nc); occ=np.bincount(cell,minlength=nc)>0
    fr=[] if beta is not None else [0]
    fr+=[1+q for q in gs]+([5] if slope else [])+[6+q for q in gs]; parts=FORMS[form]
    if 'r' in parts: fr+=[9+q for q in sg]
    if 'd1' in parts: fr+=[13]
    if 'd2' in parts: fr+=[13+q for q in sg]
    if 'd3' in parts: fr+=[17]
    if counts: fr+=[18+q for q in gs]
    if csig: fr+=[22]
    t=np.zeros(NP); t[0]=.5 if beta is None else beta; t[1:5]=1; t[6:10]=.4
    if start is not None: t=np.array(start,float); t[0]=beta if beta is not None else t[0]
    psig=np.r_[np.full(6,np.inf),np.full(12,2.),np.full(4,.35),csig or 1.]; psig[5]=1.; pf=np.array([q for q in fr if np.isfinite(psig[q])]); Qi,Pi=subQ(Q,inn),{k:P[k][inn] for k in ('group','sign','ld','br','ls2','M')}; yi=y[inn]
    f=np.clip(Q['h'],0,.95)
    for ps in range(passes):
        w=1/variance(Q,P,f); sw=np.sqrt(w[inn])
        def res(t):
            r=[(yi-model(Qi,Pi,t)[0])*sw]
            if counts:
                _,nb,nh=model(Q,P,t); mu=np.maximum(np.bincount(cell,nb+nh,nc),1e-3)[occ]; N=No[occ]; r.append(np.sign(N-mu)*np.sqrt(np.maximum(2*(mu-N+N*np.log(np.maximum(N,1e-9)/mu)*(N>0)),0)))
            r.append(t[pf]/psig[pf]); return np.concatenate(r)
        r=res(t); lm=1e-4
        for it in range(40):
            J=np.empty((len(r),len(fr)))
            for a,p in enumerate(fr): q=t.copy(); q[p]+=2e-3; J[:,a]=(res(q)-r)/2e-3
            N=J.T@J; G=J.T@r; good=False
            for _ in range(8):
                st=-np.linalg.solve(N+lm*np.diag(np.diag(N)),G); st=np.clip(st,-.7,.7); q=t.copy(); q[fr]+=st; r2=res(q)
                if np.sum(r2**2)<=np.sum(r**2)+1e-7: good=True; lm=max(lm/10,1e-7); break
                lm*=10
            if not good: break
            dc=np.sum(r**2)-np.sum(r2**2); t,r=q,r2
            if dc<1e-3 and np.max(np.abs(st))<2e-2: break
        f=share(Q,P,t)
    cov=np.linalg.inv(N); er=np.zeros(NP); er[fr]=np.sqrt(np.diag(cov)); my,nb,nh=model(Q,P,t)
    return dict(t=t,er=er,y=y,inn=inn,my=my,w=w,No=No,Mu=np.bincount(cell,nb+nh,nc),n=int(inn.sum()),it=it,f=f,ok=good,fr=fr)
def bins(m,P,x,ED,npar=6):
    """means by bins of pull and set, and by bins of pull alone: chi2, number, chance"""
    nb=len(ED)-1; w=m['w']*m['inn']; r=m['y']-m['my']; j=np.searchsorted(ED,x)-1; q=j*4+P['group']; n=np.bincount(q,m['inn'],nb*4); W=np.bincount(q,w,nb*4); D=np.bincount(q,w*r,nb*4)/np.maximum(W,1e-9); ok=n>=20; c=np.sum((D*D*W)[ok]); df=ok.sum()-npar
    Wj=np.bincount(j,w,nb); Dj=np.bincount(j,w*r,nb)/np.maximum(Wj,1e-9); cj=np.sum(Dj**2*Wj); return dict(z=(D*np.sqrt(W)).reshape(nb,4),c=c,n=int(ok.sum()),df=df,p=chi2.sf(c,df),cj=cj,pj=chi2.sf(cj,max(nb-3,1)),nj=np.bincount(j,m['inn'],nb).astype(int),my=np.bincount(j,w*m['y'],nb)/np.maximum(Wj,1e-9),mm=np.bincount(j,w*m['my'],nb)/np.maximum(Wj,1e-9),ej=1/np.sqrt(np.maximum(Wj,1e-9)))
def g3(m,P,x):
    k=m['inn']&(x>6); md=np.median(P['sig'][k]); r=m['y']-m['my']; o=[]
    for u in (k&(P['sig']<md),k&(P['sig']>=md)): W=m['w'][u]; o+=[np.sum(W*r[u])/W.sum(),1/np.sqrt(W.sum())]
    return o,(o[0]-o[2])/np.hypot(o[1],o[3])
def g6(m,P,x):
    k=m['inn']&(x>6); r=m['y']-m['my']; out={}
    for nm in ('ruwe','bright','d','M'):
        a,b=np.quantile(P[nm][k],[1/3,2/3]); out[nm]=[]
        for u in (P[nm]<a,(P[nm]>=a)&(P[nm]<b),P[nm]>=b): u=u&k; W=m['w'][u]; out[nm].append(np.sum(W*r[u])/np.sqrt(W.sum()))
    return out
def spread(m): u=m['inn']; return np.sqrt(np.sum(m['w'][u]*(m['y']-m['my'])[u]**2)/u.sum())
def real(P): v=F.motions(); return np.sum(v*P['tv'],1)/P['vc'],np.sum(v*P['u'],1)/P['vc']
def odds(t,er,fr): return '; '.join('%s %.2f +- %.2f'%(PN[q],t[q],er[q]) for q in fr if 6<=q<=17 or q==22)
SED=[6,10,20,40,80,160,1e9]
if __name__=='__main__':
    what=sys.argv[1]; t0=time.time(); P=pairs()
    if what=='strong':
        ut,ur=real(P); np.set_printoptions(linewidth=170); print(__doc__.split('\n')[-1]); out={}
        for f in FT:
            Q=F.loadb(f,'main'); x=P['x'][f]
            for nm,cut in (('main cut: 4 arcsec or more, RUWE under 1.10',P['main']),('no cut',P['main']|True)):
                k=cut&(x>6); Pk,Qk=sub(P,k),subQ(Q,k); print('\n%s, strong pairs (over 6 a0), %s: %d pairs'%(NAME[f],nm,k.sum()))
                for b in (0.,1.):
                    m=fit(Qk,Pk,ut[k],ur[k],beta=b); B=bins(m,Pk,Pk['x'][f],SED,5); o,z=g3(m,Pk,Pk['x'][f]); s=g6(m,Pk,Pk['x'][f])
                    print(' beta held at %d: pull bins x sets chi2 %.1f for %d less 5, chance %.4f; pull bins alone %.1f, chance %.4f; G3 %.1f errors; single pairs spread over expected %.3f; converged %s'%(b,B['c'],B['n'],B['p'],B['cj'],B['pj'],z,spread(m),m['ok']))
                    print('   A %s, m %.3f, e %s'%(m['t'][1:5].round(3),m['t'][5],m['t'][18:22].round(2))); print('   odds: '+odds(m['t'],m['er'],m['fr'])); print('   thirds, in errors: '+'; '.join('%s %s'%(q,np.round(v,1)) for q,v in s.items()))
                    print('   share with a hidden star by sign: %s; fast pairs seen / foretold by sign %s / %s; by set %s / %s'%(np.array([m['f'][Pk['sign']==q].mean() if (Pk['sign']==q).any() else 0 for q in range(4)]).round(3),m['No'].reshape(4,4,3).sum((0,2)),m['Mu'].reshape(4,4,3).sum((0,2)).round(1),m['No'].reshape(4,12).sum(1),m['Mu'].reshape(4,12).sum(1).round(1)),flush=True)
                    if cut is P['main']: out['%s_%d'%(f,b)]=m['t']
                    else: out['%s_%d_nocut'%(f,b)]=m['t']
        np.savez(os.path.join(DAT,'second21_strong.npz'),**out); print('t=%.0fs'%(time.time()-t0))
    if what=='skies':
        f=sys.argv[2]; tr=int(sys.argv[3]); a,b=int(sys.argv[4]),int(sys.argv[5]); case=sys.argv[6] if len(sys.argv)>6 else 'main'
        k=P['main']; Pk=sub(P,k); Q=F.loadb(f,'main'); T=np.load(os.path.join(DAT,'second21_strong.npz'))['%s_%d'%(f,tr)]; src=case if case in F.ROWS else 'main'; Qs=F.loadb(f,src) if src!='main' else Q; L=F.lib(Qs['row']); hid=F.Hidden(Qs['row'])
        Qk,Qsk=subQ(Q,k),subQ(Qs,k); S=dict(Qsk); sh=share(Qk,Pk,T); S['h']=sh                       # share as in the real strong pairs, by sign, distance and brightness
        if src!='main': S['h']=np.clip(sh*Qk['hN'][:,0]/Qsk['hN'][:,0],0,.95)
        for i in range(a,b):
            fn=os.path.join(DAT,'second21_sky_%s_%d_%s_%03d.npz'%(f,tr,case,i))
            if os.path.exists(fn): continue
            rng=np.random.default_rng([21,i,tr,ord(f[0]),sum(map(ord,case))]); u,_=F.sky(rng,Pk,S,L,hid,f,tr); m=fit(Qk,Pk,u[:,0],u[:,1]); x=Pk['x'][f]; B=bins(m,Pk,x,[0,.3,1,3,10,30,100,1e9]); o,z=g3(m,Pk,x); s6=max(np.abs(np.concatenate(list(g6(m,Pk,x).values()))))
            np.savez(fn,t=m['t'],er=m['er'],chk=[B['p'],B['pj'],z,s6,spread(m)]); print(f,tr,case,i,'beta %.3f +- %.3f'%(m['t'][0],m['er'][0]),'A',m['t'][1:5].round(3),'a',m['t'][6:10].round(2),'r',m['t'][10:12].round(2),'d',m['t'][13:18].round(2),'G2 %.3f %.3f G3 %.1f G6 %.1f spread %.3f'%(B['p'],B['pj'],z,s6,spread(m)),'it',m['it'],m['ok'],'t=%.0fs'%(time.time()-t0),flush=True)
