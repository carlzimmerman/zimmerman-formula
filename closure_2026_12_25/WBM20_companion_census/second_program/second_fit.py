"""WBM20, second program, part 3: what each real pair should show (bound alone, with a hidden companion; Newton, the law), made-up skies, the fit.
build FOOT ROW | skies FOOT TRUTH first last [case] | (reading: second_read.py). The real motions are not used here.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, time, itertools
for q in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ[q]='1'
import numpy as np
np.seterr(all='ignore')
import second_orbits as O, second_hidden as H
DAT=O.DAT; SG=np.array([0.,.05,.1,.18]); VG=np.array([.8,.9,1.,1.1,1.2,1.3,1.4,1.5,1.6,1.8,2.2,3.,9.])
BASE=dict(counts='main',shape='main',keep=.25,lp=0.,qlo=0.,qhi=1.01,stab=.2,ferr=1.17,cut=1.7)
ROWS={'main':{},'keep10':dict(keep=.10),'keep40':dict(keep=.40),'keepmine':dict(keep=.27),'shorter':dict(lp=-.5),'longer':dict(lp=.5),'q_over_0.3':dict(qlo=.3),'q_under_0.4':dict(qhi=.4),
 'stab35':dict(stab=.35),'stab10':dict(stab=.10),'steeper':dict(counts='steeper'),'flatter':dict(counts='flatter'),'published':dict(shape='published'),'round':dict(shape='round'),'long':dict(shape='long'),
 'err100':dict(ferr=1.0),'err168':dict(ferr=1.68),'err271':dict(ferr=2.71),'cut15':dict(cut=1.5),'cut20':dict(cut=2.0)}
FAST=(1.9,2.6)
def pairs():
    P={}
    zz=[np.load(os.path.join(DAT,'pairs_%s.npz'%f)) for f in ('old','solved','new')]
    for k in ('s','d','M','M1','M2','vmax','th','ruwe','group','grade','u','cov'): P[k]=np.concatenate([z[k] for z in zz]).astype(float)
    P['set']=np.concatenate([np.full(len(z['s']),i) for i,z in enumerate(zz)]); P['group']=P['group'].astype(int)
    P['vc']=O.vcirc(P['M'],P['s']); u=P['u']; t=np.c_[-u[:,1],u[:,0]]; c=P['cov']; q=P['vc']**2
    P['ctt']=np.einsum('ni,nij,nj->n',t,c,t)/q; P['crr']=np.einsum('ni,nij,nj->n',u,c,u)/q; P['ctr']=np.einsum('ni,nij,nj->n',t,c,u)/q; P['tv']=t
    P['sig']=np.sqrt((P['ctt']+P['crr'])/2); P['vm']=P['vmax']/P['vc']; P['ls']=np.log10(P['s'])
    P['x']={f:O.GMSUN*P['M']/(P['s']*O.KAU)**2/O.FOOT[f]['a0'] for f in O.FOOT}
    return P
def motions():
    return np.concatenate([np.load(os.path.join(DAT,'pairs_%s.npz'%f))['v'] for f in ('old','solved','new')])
def KC(counts,ls):
    z=np.load(os.path.join(DAT,'second_kc.npz')); return np.interp(ls,O.SBIN,z['k_'+counts]),np.interp(ls,O.SBIN,z['C_'+counts])
def lib(row):
    z=np.load(os.path.join(DAT,'second_lib_%s_%s.npz'%(row['counts'],row['shape']))); L={k:z[k] for k in z.files if k!='newton'}; L['newton']=np.load(os.path.join(DAT,'second_newton_%s_%s.npy'%(row['counts'],row['shape']))); return L
def smooth_tab(T,axes,degs):
    """tables of finite draws smoothed over separation (and mass) by a polynomial: takes out the noise of single cells"""
    V=1.
    for ax,dg in zip(axes,degs): z=2*(ax-ax[0])/(ax[-1]-ax[0])-1; X=np.polynomial.chebyshev.chebvander(z,dg); V=X if np.isscalar(V) else np.einsum('ia,jb->ijab',V,X).reshape(len(V)*len(X),-1)
    n=V.shape[0]; Y=T.reshape(n,-1); return (V@np.linalg.lstsq(V,Y,rcond=None)[0]).reshape(T.shape)
# ---- bound pairs: tables
def moments(ut,ur,sg,k,C,row,rng):
    """for one library cell and all errors and catalogue limits: shares in the catalogue, under the cut, sums of y, y^2, share of fast ones"""
    out=np.zeros((len(SG),len(VG),5)); n=len(ut); g=rng.normal(size=(2,n))
    for a,s in enumerate(SG):
        f=np.sqrt(row['ferr']); t=ut+s*f*g[0]; r=ur+s*f*g[1]; v=np.hypot(t,r); y=(t*t+k*r*r-row['ferr']*s*s*(1+k))/C
        o=np.argsort(v); v=v[o]; y=y[o]; cy=np.r_[0,np.cumsum(y)]; c2=np.r_[0,np.cumsum(y*y)]
        jc=np.searchsorted(v,row['cut']); f1,f2=np.searchsorted(v,FAST)
        for b,vm in enumerate(VG):
            j=np.searchsorted(v,vm+2*s); i=min(j,jc); out[a,b]=j,i,cy[i],c2[i],max(min(j,f2)-f1,0)
    return out/n
def lin(grid,x):
    i=np.clip(np.searchsorted(grid,x)-1,0,len(grid)-2); return i,np.clip((x-grid[i])/(grid[i+1]-grid[i]),0,1)
def interp(T,coords):
    tot=0
    for c in itertools.product((0,1),repeat=len(coords)):
        w=1.; ix=[]
        for (i,p),z in zip(coords,c): w=w*(p if z else 1-p); ix.append(i+z)
        tot=tot+w[:,None]*T[tuple(ix)]
    return tot
def bound(P,foot,row,L,rng):
    k,C=KC(row['counts'],O.SBIN); ns=len(O.SBIN)
    N=np.array([moments(L['newton'][b,:,0],L['newton'][b,:,1],SG,k[b],C[b],row,rng) for b in range(ns)])
    B=np.array([[moments(L[foot][m,b,:,0],L[foot][m,b,:,1],SG,k[b],C[b],row,rng) for b in range(ns)] for m in range(len(O.MGRID))])
    N0,B0=N,B; N=smooth_tab(N,(O.SBIN,),(5,)); B=smooth_tab(B,(np.log(O.MGRID),O.SBIN),(4,5))
    print('  tables less smooth tables, mean y without cut: scatter %.4f Newton, %.4f the law (from the number of draws %.4f, %.4f)'%((N0-N)[:,1,-1,2].std(),(B0-B)[:,:,1,-1,2].std(),.8/np.sqrt(L['newton'].shape[1]),.9/np.sqrt(L[foot].shape[2])))
    cs=lin(O.SBIN,P['ls']); cm=lin(np.log(O.MGRID),np.log(P['M'])); cg=lin(SG,P['sig']); cv=lin(VG,P['vm'])
    return interp(N,(cs,cg,cv)),interp(B,(cm,cs,cg,cv))
# ---- hidden companions
class Hidden:
    def __init__(s,row):
        z=np.load(os.path.join(DAT,'second_nodes.npz')); s.n=int(z['n']); s.lm=np.log(z['MN']); s.ld=np.log(z['DN']); s.row=row; s.D={}
        for i in range(len(s.lm)):
            for j in range(len(s.ld)):
                a=z['%d_%d'%(i,j)]; w=a[:,6].astype(float).copy(); w[(a[:,0]>3)&(a[:,0]<100)]*=row['keep']; w[(a[:,1]<row['qlo'])|(a[:,1]>row['qhi'])]=0
                if row['lp']: w*=np.exp(-0.5*((a[:,2]-H.LOGP0-row['lp'])/H.SIGP)**2+0.5*((a[:,2]-H.LOGP0)/H.SIGP)**2)
                s.D[i,j]=(a,np.r_[0,np.cumsum(w)])
    def share(s,m,d,sep):
        i,p=lin(s.lm,np.log(m)); j,q=lin(s.ld,np.log(d)); amax=s.row['stab']*sep*1e3; out=np.zeros(len(m))
        for (a,b),(A,c) in s.D.items():
            w=np.where(i==a,1-p,np.where(i==a-1,p,0))*np.where(j==b,1-q,np.where(j==b-1,q,0)); k=np.where(w>0)[0]
            if len(k): out[k]+=w[k]*c[np.searchsorted(A[:,0],amax[k])]/s.n
        return H.rate(m)*(sep/H.SREF)**0.05*out
    def draw(s,rng,m,d,sep):
        """kick [km/s] and added mass / m of one hidden companion per entry"""
        i,p=lin(s.lm,np.log(m)); j,q=lin(s.ld,np.log(d)); n=len(m); i=i+(rng.random(n)<p); j=j+(rng.random(n)<q); code=i*100+j; o=np.argsort(code,kind='stable'); out=np.zeros((n,3)); amax=s.row['stab']*sep*1e3
        cu,st=np.unique(code[o],return_index=True); st=np.r_[st,n]
        for z,cc in enumerate(cu):
            k=o[st[z]:st[z+1]]; A,c=s.D[cc//100,cc%100]; top=c[np.searchsorted(A[:,0],amax[k])]; h=np.searchsorted(c,rng.random(len(k))*top,side='right')-1; h=np.clip(h,0,len(A)-1); out[k]=A[h][:,[4,5,3]]
        return out
def pick(rng,L,law,ls,M):
    """one bound orbit seen once per entry, in units of circular speed"""
    n=len(ls); i,p=lin(O.SBIN,ls); i=i+(rng.random(n)<p)
    if law is None: A=L['newton']; z=A[i,rng.integers(0,A.shape[1],n)]
    else: A=L[law]; j,q=lin(np.log(O.MGRID),np.log(M)); j=j+(rng.random(n)<q); z=A[j,i,rng.integers(0,A.shape[2],n)]
    return z.astype(float)
def with_hidden(rng,hid,P,ix,p1,p2,L,law,kick=None):
    if kick is None:
        n=len(ix); a,b,c=p1[ix]*(1-p2[ix]),p2[ix]*(1-p1[ix]),p1[ix]*p2[ix]; u=rng.random(n)*(a+b+c); h1=(u<a)|(u>=a+b); h2=u>=a
        K=np.zeros((n,2)); dm=np.zeros(n)
        for M,h in ((P['M1'],h1),(P['M2'],h2)):
            j=ix[h]; o=hid.draw(rng,M[j],P['d'][j],P['s'][j]); ph=rng.uniform(0,2*np.pi,len(j)); c_,s_=np.cos(ph),np.sin(ph); K[h]+=np.c_[o[:,0]*c_-o[:,1]*s_,o[:,0]*s_+o[:,1]*c_]; dm[h]+=o[:,2]*M[j]
        kick=(K/P['vc'][ix,None],1+dm/P['M'][ix])
    K,mf=kick; return pick(rng,L,law,P['ls'][ix],P['M'][ix]*mf)*np.sqrt(mf)[:,None]+K,kick
def poly(P,deg=4):
    V=[np.log(P['s']),np.log(P['M']),np.log(P['d']),P['M2']/P['M']]; V=[(v-v.mean())/v.std() for v in V]; T=[]
    for e in itertools.product(range(deg+1),repeat=4):
        if sum(e)<=deg: T.append(np.prod([v**q for v,q in zip(V,e)],0))
    return np.array(T).T
def build(P,foot,row,K=60,seed=5,L=None,check=False):
    rng=np.random.default_rng(seed); L=L or lib(row); hid=Hidden(row); bN,bL=bound(P,foot,row,L,rng); p1=hid.share(P['M1'],P['d'],P['s']); p2=hid.share(P['M2'],P['d'],P['s'])
    k,C=KC(row['counts'],P['ls']); n=len(k); ix=np.arange(n); S=np.zeros((2,n,5)); f=np.sqrt(row['ferr'])*P['sig']
    for _ in range(K):
        kick=None
        for w,law in enumerate((None,foot)):
            z,kick=with_hidden(rng,hid,P,ix,p1,p2,L,law,kick); z=z+rng.normal(size=(n,2))*f[:,None]; v=np.hypot(z[:,0],z[:,1]); y=(z[:,0]**2+k*z[:,1]**2-f*f*(1+k))/C
            cat=v<P['vm']+2*P['sig']; inn=cat&(v<row['cut']); S[w]+=np.c_[cat,inn,y*inn,y*y*inn,cat&(v>FAST[0])&(v<FAST[1])]
    S/=K; X=poly(P); Q=np.linalg.solve(X.T@X,X.T@np.concatenate([S[0],S[1]],1)); sm=X@Q; hN,hL=sm[:,:5],sm[:,5:]
    if check:
        for nm,v in (('s',P['s']),('M',P['M']),('d',P['d'])):
            ed=np.quantile(v,np.linspace(0,1,9)); j=np.clip(np.searchsorted(ed,v)-1,0,7); print('  smoothing, by',nm,'raw less smooth: under the cut',np.round([np.mean((S[0]-hN)[j==q,1]) for q in range(8)],3),' y',np.round([np.mean((S[0]-hN)[j==q,2]) for q in range(8)],3))
    h=1-(1-p1)*(1-p2); return dict(bN=bN,bL=bL,hN=np.clip(hN,0,None),hL=np.clip(hL,0,None),h=h,p1=p1,p2=p2,k=k,C=C,row=row)
# ---- the fit
PN=['beta','A_old_near','A_old_far','A_solved','A_new','m','fs_old_near','fs_old_far','fs_solved','fs_new','e0','e1','e2','e3','c']
SB=np.array([0,1.,3.,8.,40.])                                             # separation bins of the fast count
def model(Q,P,t):
    be,A,m,fs,ep,c=t[0],t[1:5],t[5],t[6:10],t[10:14],t[14]; g=P['group']; b=Q['bN']+be*(Q['bL']-Q['bN']); h=Q['hN']+be*(Q['hL']-Q['hN'])
    F=np.clip(Q['h']*fs[g]*(P['s']/2)**c,-.5,.95); lb=b[:,2]/b[:,1]; q=(1-F)*b[:,1]+F*h[:,1]; sh=F*h[:,1]/q; my=A[g]*(1+m*np.log(P['M']/1.4))*lb+sh*(h[:,2]/h[:,1]-lb)
    cat=(1-F)*b[:,0]+F*h[:,0]; return my,(1-F)*b[:,4]/cat,F*h[:,4]/cat*(1+ep[g])
def variance(Q,P):
    b=(Q['bN']+Q['bL'])/2; h=(Q['hN']+Q['hL'])/2; F=Q['h']; q=(1-F)*b[:,1]+F*h[:,1]; m1=((1-F)*b[:,2]+F*h[:,2])/q; m2=((1-F)*b[:,3]+F*h[:,3])/q; return np.maximum(m2-m1**2,.05)
def fit(Q,P,ut,ur,use=None,cprior=.08,slope=True,counts=True,start=None,verbose=False):
    """ut, ur in units of circular speed. use = mask of pairs"""
    use=np.ones(len(ut),bool) if use is None else use; row=Q['row']; v=np.hypot(ut,ur); y=(ut**2+Q['k']*ur**2-row['ferr']*(P['ctt']+Q['k']*P['crr']))/Q['C']
    inn=use&(v<row['cut']); w=1/variance(Q,P); g=P['group']; gs=[q for q in range(4) if (inn&(g==q)).sum()>20]
    fast=use&(v>FAST[0])&(v<FAST[1]); sb=np.searchsorted(SB,P['s'])-1; cell=g*4+sb; No=np.bincount(cell[fast],minlength=16)
    free=[0]+[1+q for q in gs]+([5] if slope else [])+[6+q for q in gs]+([10+q for q in gs] if counts else [])+[14]
    t=np.array([.5,1,1,1,1,0,1,1,1,1,0,0,0,0,0.]) if start is None else np.array(start,float)
    sw=np.sqrt(w[inn]); Qi={k:(z[inn] if isinstance(z,np.ndarray) else z) for k,z in Q.items()}; Pi={k:P[k][inn] for k in ('group','s','M')}; Qu={k:(z[use] if isinstance(z,np.ndarray) else z) for k,z in Q.items()}; Pu={k:P[k][use] for k in ('group','s','M')}; cu=cell[use]
    def res(t):
        r=[(y[inn]-model(Qi,Pi,t)[0])*sw]
        if counts:
            _,nb,nh=model(Qu,Pu,t); nb=np.bincount(cu,nb,16); nh=np.bincount(cu,nh,16); ok=np.isin(np.arange(16)//4,gs)&(np.bincount(cu,minlength=16)>0); r.append(((No-nb-nh)/np.sqrt(np.maximum(nb+nh,3)))[ok])
        r.append(t[10:14]/.35); r.append([t[14]/cprior,(t[5])/1.]); return np.concatenate(r)
    r=res(t)
    for it in range(12):
        J=np.empty((len(r),len(free)))
        for a,p in enumerate(free): q=t.copy(); q[p]+=1e-3; J[:,a]=(res(q)-r)/1e-3
        N=J.T@J; st=-np.linalg.solve(N,J.T@r); lam=1.
        while True:
            q=t.copy(); q[free]+=lam*st; r2=res(q)
            if np.sum(r2**2)<=np.sum(r**2)+1e-6 or lam<.05: break
            lam/=2
        t,r=q,r2
        if abs(lam*st[0])<2e-4 and np.max(np.abs(lam*st))<2e-3: break
    cov=np.linalg.inv(N); er=np.zeros(15); er[free]=np.sqrt(np.diag(cov)); my,nb,nh=model(Q,P,t)
    return dict(t=t,er=er,y=y,inn=inn,my=my,w=w,No=No,Nb=np.bincount(cell[use],nb[use],16),Nh=np.bincount(cell[use],nh[use],16),n=inn.sum(),it=it)
def sky(rng,P,Q,L,hid,foot,truth,fs=(1,1,1,1),c=0.,A=1.,ferr=1.17):
    """made-up motions: the pairs' own places, masses, errors and limits; raw draws, not the smoothed tables"""
    n=len(P['s']); law=foot if truth else None; out=np.zeros((n,2)); todo=np.arange(n); F=np.clip(Q['h']*np.asarray(fs,float)[P['group']]*(P['s']/2)**c,0,.95); a=np.sqrt(ferr*P['ctt']); b=np.sqrt(ferr)*P['ctr']/np.sqrt(P['ctt']); e=np.sqrt(np.maximum(ferr*P['crr']-b*b,0)); hs=np.zeros(n,bool)
    for _ in range(200):
        hf=rng.random(len(todo))<F[todo]; z=np.zeros((len(todo),2)); i=todo[~hf]; z[~hf]=pick(rng,L,law,P['ls'][i],P['M'][i])*np.sqrt(A); i=todo[hf]
        if len(i): z[hf]=with_hidden(rng,hid,P,i,Q['p1'],Q['p2'],L,law)[0]
        g=rng.normal(size=(len(todo),2)); z[:,0]+=a[todo]*g[:,0]; z[:,1]+=b[todo]*g[:,0]+e[todo]*g[:,1]; ok=np.hypot(z[:,0],z[:,1])<P['vm'][todo]+2*P['sig'][todo]; out[todo[ok]]=z[ok]; hs[todo[ok]]=hf[ok]; todo=todo[~ok]
        if not len(todo): break
    return out,hs
def getrow(name): r=dict(BASE); r.update(ROWS[name]); return r
def bfile(foot,name): return os.path.join(DAT,'second_build_%s_%s.npz'%(foot,name))
def loadb(foot,name): z=np.load(bfile(foot,name)); Q={k:z[k].astype(float) for k in z.files}; Q['row']=getrow(name); return Q
if __name__=='__main__':
    what=sys.argv[1]; foot=sys.argv[2]; t0=time.time(); P=pairs()
    if what=='build':
        for name in sys.argv[3].split(','):
            if os.path.exists(bfile(foot,name)): continue
            Q=build(P,foot,getrow(name),check=name=='main'); np.savez(bfile(foot,name),**{k:z.astype(np.float32) for k,z in Q.items() if k!='row'})
            wk=P['x'][foot]<1; h=Q['h']; B=Q['bL'][:,2]/Q['bL'][:,1]/(Q['bN'][:,2]/Q['bN'][:,1])-1; sh=Q['hN'][:,1]/Q['hN'][:,0]; H_=Q['hN'][:,2]/Q['hN'][:,1]-Q['bN'][:,2]/Q['bN'][:,1]
            print(foot,name,'weak %d: L %.3f, B %.3f, share with a hidden star %.3f, S %.2f, H %.2f; strong (over 6 a0): L %.3f, B %.3f, share %.3f, S %.2f, H %.2f; t=%.0fs'%((wk.sum(),)+sum(((np.mean((Q['bN'][:,2]/Q['bN'][:,1])[q]),B[q].mean(),h[q].mean(),sh[q].mean(),H_[q].mean()) for q in (wk,P['x'][foot]>6)),())+(time.time()-t0,)),flush=True)
    if what=='skies':
        truth=int(sys.argv[3]); a,b=int(sys.argv[4]),int(sys.argv[5]); case=sys.argv[6] if len(sys.argv)>6 else 'main'; kw={'main':{},'fs15':dict(fs=(1.5,1.5,1.5,1.5)),'fs07':dict(fs=(.7,.7,.7,.7)),'c08':dict(c=.08)}.get(case,{}); src=case if case in ROWS else 'main'
        Q=loadb(foot,'main'); Qs=loadb(foot,src); L=lib(Qs['row']); hid=Hidden(Qs['row'])
        for i in range(a,b):
            fn=os.path.join(DAT,'second_sky_%s_%d_%s_%03d.npz'%(foot,truth,case,i))
            if os.path.exists(fn): continue
            rng=np.random.default_rng([7,i,truth,len(foot)+ord(foot[0]),sum(map(ord,case))]); z,hs=sky(rng,P,Qs,L,hid,foot,truth,**kw); r=fit(Q,P,z[:,0],z[:,1]); np.savez(fn,t=r['t'],er=r['er'],No=r['No'],Nb=r['Nb'],Nh=r['Nh']); print(foot,truth,case,i,'beta %.3f +- %.3f'%(r['t'][0],r['er'][0]),'A',r['t'][1:5].round(3),'m %.3f'%r['t'][5],'fs',r['t'][6:10].round(2),'c %.3f'%r['t'][14],'it',r['it'],'t=%.0fs'%(time.time()-t0),flush=True)
