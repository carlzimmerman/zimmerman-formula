"""WBM32, second program, part 1: do pairs with a white dwarf have fewer too fast ones than ordinary pairs like them?
Twins by smooth weights: every ordinary pair counts for a white-dwarf pair by its likeness in distance, separation and brightness of the ordinary star (bell curves), not the 12 nearest. The white dwarf's larger error is put on the twins' speeds.
Commands: rehearse (speeds of ordinary pairs only) | read (the one reading).
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); TAB=os.path.normpath(os.path.join(HERE,'..','..','..','_external_data','wbm32')); what=sys.argv[1]; print(__doc__.strip().split('\n')[-1])
z=np.load(os.path.join(TAB,'locked_fast.npz')); kind=z['kind']; T={k:z[k] for k in ('s','d','err','M','host','ruwe')}; o=np.where(kind==2)[0]; w=np.where(kind==0)[0]; uo=z['u'][o]     # the speeds of kinds 0 and 1 are not kept here
X=np.c_[np.log(T['d'])/.12,np.log(T['s'])/.15,T['host']/.4]; ND=100
def weights(xw,xo,boost=None):
    W=np.exp(-.5*((xw[:,None,:]-xo[None])**2).sum(2)); W=W if boost is None else W*boost; n=W.sum(1)**2/np.maximum((W**2).sum(1),1e-300)
    for f in (2.,4.,8.):                                                 # few alike: a wider bell for that pair
        b=np.where(~(n>=12))[0]
        if not len(b): break
        V=np.exp(-.5*((xw[b,None,:]-xo[None])**2).sum(2)/f**2); V=V if boost is None else V*boost; W[b]=V; n[b]=V.sum(1)**2/np.maximum((V**2).sum(1),1e-300)
    return W,n
def twins(rng,W,ew,eo,u):
    """ND twins for each pair, drawn by weight, with the missing part of the error added in both directions"""
    c=np.cumsum(W,1); j=np.array([np.searchsorted(a,rng.random(ND)*a[-1]) for a in c]); j=np.minimum(j,W.shape[1]-1); add=np.sqrt(np.maximum(ew[:,None]**2-eo[j]**2,0)); g=rng.normal(size=(2,)+j.shape); return np.hypot(u[j]+add*g[0],add*g[1]),j
def read(uw,U,thr,Ub=None):
    """count after scaling to the twins' middle speed; twins' count; its error from resampled ordinary pairs"""
    q=np.median(U)/np.median(uw); N=int((uw*q>thr).sum()); t=(U>thr).mean()*len(uw); s=np.std([(a>thr).mean()*len(uw) for a in Ub],ddof=1) if Ub else 0.; return N,t,s,q
def word(N,t,s):
    a=(t-N)/np.sqrt(t+s*s); b=(N-t/2)/np.sqrt(t/2+s*s/4); return a,b,('THE FAST PAIRS GO WITH THE HIDDEN STARS' if a>=3 and abs(b)<=2.5 else 'THEY DO NOT' if a<2 and b>=3 else 'CANNOT TELL')
rng=np.random.default_rng(3201); W,n=weights(X[w],X[o]); ew,eo=T['err'][w],T['err'][o]; U,j=twins(rng,W,ew,eo,uo)
print('white dwarf + ordinary star: %d pairs; ordinary pairs %d; ordinary pairs that count for one: middle %.0f, 5 per cent under %.0f'%(len(w),len(o),np.median(n),np.quantile(n,.05)))
print('likeness (middle values, white dwarfs / twins): distance %.0f / %.0f pc, separation %.2f / %.2f, brightness %.2f / %.2f, error %.3f / %.3f before'%sum(((np.median(T[k][w]),np.median(T[k][o][j])) for k in ('d','s','host','err')),()))
def boots(W,nb,seed): r=np.random.default_rng(seed); return [twins(r,W*r.poisson(1,W.shape[1])[None]+1e-300,ew,eo,uo)[0] for _ in range(nb)]
if what=='rehearse':
    for thr in (1.2,1.3,1.5,1.7): print('  over %.1f: twins %.1f of %d'%(thr,(U>thr).mean()*len(w),len(w)))
    B=boots(W,20,5); s=np.std([(a>1.3).mean()*len(w) for a in B],ddof=1); t=(U>1.3).mean()*len(w); print('foretold: %.0f +- %.1f if white dwarfs hide as many as others, %.0f if half; words possible: go with hidden stars %d to %d, do not from %d'%(t,s,t/2,np.ceil(t/2-2.5*np.sqrt(t/2+s*s/4)),np.floor(min(t-3*np.sqrt(t+s*s),t/2+2.5*np.sqrt(t/2+s*s/4))),np.ceil(max(t-2*np.sqrt(t+s*s),t/2+3*np.sqrt(t/2+s*s/4)))))
    for case in ('as many','half'):                                      # known answers: ordinary pairs taken for white-dwarf pairs, scaled in speed by 0.93 to test the scaling
        out=[]; 
        for i in range(30):
            r=np.random.default_rng([i,len(case)]); pick=j[np.arange(len(w)),r.integers(0,ND,len(w))]; v=uo[pick].copy()
            if case=='half':
                slow=np.where(uo<1.3)[0]; f=np.where((v>1.3)&(r.random(len(v))<.5))[0]
                for q in f: c=j[q][uo[j[q]]<1.3]; v[q]=uo[c[r.integers(len(c))]] if len(c) else .6
            add=np.sqrt(np.maximum(ew**2-eo[pick]**2,0)); g=r.normal(size=(2,len(w))); v=np.hypot(v+add*g[0],add*g[1])*.93; keep=np.ones(len(o),bool); keep[pick]=False
            V=W[:,keep]; U2,_=twins(r,V,ew,eo[keep],uo[keep]); N,t2,_,q=read(v,U2,1.3); out.append((N,t2,q,word(N,t2,s)[2]))
        N=np.array([a[0] for a in out]); t2=np.array([a[1] for a in out]); print('known answer, %-7s: count %.1f +- %.1f (scatter %.1f), twins %.1f, scale %.3f (put in 1/0.93 = 1.075); words %s'%(case,N.mean(),N.std()/30**.5,N.std(ddof=1),t2.mean(),np.mean([a[2] for a in out]),{k:sum(a[3]==k for a in out) for k in set(a[3] for a in out)}))
if what=='read':
    uw=z['u'][w]; B=boots(W,40,5); N,t,s,q=read(uw,U,1.3,B); a,b,wd=word(N,t,s)
    print('\nPART 1: too fast (over 1.3): %d of %d; twins %.1f +- %.1f; half of them %.1f; scale of the speeds %.3f\n  %.1f errors under the twins, %+.1f errors from half\nWORD: %s'%(N,len(w),t,s,t/2,q,a,b,wd)); print('rows (count; twins; errors under the twins; errors from half; word)'); al=np.ones(len(w),bool); ru=np.nan_to_num(T['ruwe'],nan=99.); md,ms=np.median(T['d'][w]),np.median(T['s'][w])
    def rowr(nm,k,ok,thr):
        if ok.all(): U2,B2=U[k],[x[k] for x in B]
        else:
            V=weights(X[w][k],X[o][ok])[0]; r=np.random.default_rng(7); U2=twins(r,V,ew[k],eo[ok],uo[ok])[0]; B2=[twins(r,V*r.poisson(1,V.shape[1])[None]+1e-300,ew[k],eo[ok],uo[ok])[0] for _ in range(20)]
        N,t,s,q=read(uw[k],U2,thr,B2); a,b,wd=word(N,t,s); print('  %-22s of %4d: %3d; %5.1f +- %.1f; %4.1f; %+.1f; %s (scale %.2f)'%(nm,k.sum(),N,t,s,a,b,wd,q))
    ao=np.ones(len(o),bool)
    for thr in (1.2,1.5,1.7): rowr('over %.1f'%thr,al,ao,thr)
    for r_ in (1.4,1.1): rowr('RUWE under %.1f'%r_,ru[w]<r_,ru[o]<r_,1.3)
    for nm,k in (('near (under %.0f pc)'%md,T['d'][w]<md),('far',T['d'][w]>=md),('close (under %.2f)'%ms,T['s'][w]<ms),('wide',T['s'][w]>=ms)): rowr(nm,k,ao,1.3)
    k1=kind==1; u1=z['u'][k1]; ww=T['ruwe'][k1]==0; print('no vote: white dwarf with a white dwarf or a very light star, %d: over 1.3 circular %d, over 1.5 %d; both white dwarfs %d: %d, %d (no scaling)'%(k1.sum(),(u1>1.3).sum(),(u1>1.5).sum(),ww.sum(),(u1[ww]>1.3).sum(),(u1[ww]>1.5).sum()))
