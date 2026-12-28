"""WBM32, second program, part 2: tables, fit and made-up skies for pairs with a white dwarf (W) and pairs with a very light star (L).
Base: WBM20's and WBM21's second programs (orbits, companions, bound tables, sky), used by import. The real motions are not used here.
Commands: a1 | nodes | sizes | kc | build GROUP CASE | join | skies FOOT TRUTH first last.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, time, itertools
for q in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ[q]='1'
import numpy as np
np.seterr(all='ignore')
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.normpath(os.path.join(HERE,'..','..','..'))
B21=os.path.join(ROOT,'closure_2026_12_25','WBM21_hidden_share_by_sign','second_program'); sys.path.insert(0,B21)
import second21_fit as S21
from scipy.special import expit
from scipy.stats import chi2
from scipy.optimize import minimize
F,O=S21.F,S21.O; H=F.H; TAB=os.path.join(ROOT,'_external_data','wbm32'); MY=os.path.join(ROOT,'_external_data','wbm32_second'); LINE=__doc__.strip().split('\n')[-1]
FT=('can','alt'); NAME={'can':'canonical','alt':'alt'}; GN=('W','L'); OLD=F.DAT; OLDKC=F.KC
O.FOOT=dict(can=dict(a0=9.3603e-11,g=1.1614,yE=1.465),alt=dict(a0=1.1303e-10,g=1.1917,yE=1.151)); O.MGRID=np.geomspace(0.13,3.6,14)
H.sig_al=lambda G: np.interp(G,[6,12,13,14,15,16,17,18,19,20,21],[0.15,0.13,0.13,0.15,0.22,0.36,0.6,1.0,1.7,3.2,5.5])   # error of one look, carried on to fainter stars
F.DAT=MY                                                                 # my own companions' file (second_nodes.npz) lies there
# ---- masses
def nauenberg(m): x=m/1.454; return np.sqrt(np.maximum(1-x**(4/3),0))/x**(1/3)
def wd_mass(MG,c,wd):
    """size against the middle white dwarf of the same colour (robust curve of M_G against colour), mass from the zero-temperature law of sizes"""
    x,y=c[wd],MG[wd]; k=np.isfinite(x+y)&(x>-.6)&(x<1.8); cc=np.clip(np.nan_to_num(x,nan=.5),-.6,1.8)
    for _ in range(8): p=np.polyfit(x[k],y[k],5); r=y-np.polyval(p,cc); p[-1]+=np.median(r[k]); r=y-np.polyval(p,cc); k=(np.abs(r)<.6)&np.isfinite(x)&(x>-.6)&(x<1.8)
    g=np.linspace(.3,1.4,2000); R=nauenberg(g)/nauenberg(.6); out=np.full(MG.shape,np.nan); out[wd]=np.clip(np.interp(-10**(-.2*(y-np.polyval(p,cc))),-R,g),.45,1.25); return out
def table():
    z=np.load(os.path.join(TAB,'table.npz')); T={k:z[k] for k in ('s','d','th','u','ca','cd','cx','MG','G','c','ru','wd','M1','M2','M','err','grp')}
    T['m']=np.where(T['wd'],wd_mass(T['MG'],T['c'],T['wd']),H.m_of(T['MG'])); return T
def pairs():
    T=table(); k=T['err']<.15; T={q:v[k] for q,v in T.items()}; wd=T['wd']; m=T['m']; n=len(m); P=dict(s=T['s'],d=T['d'],th=T['th'],M1=m[:,0],M2=m[:,1],M=m.sum(1),u=T['u'],group=T['grp'].astype(int),wd=wd)
    P['vc']=O.vcirc(P['M'],P['s']); f=(H.KM*1e-3*P['d'])**2/P['vc']**2; u=T['u']; t=np.c_[-u[:,1],u[:,0]]; C=np.empty((n,2,2)); C[:,0,0]=T['ca']; C[:,1,1]=T['cd']; C[:,0,1]=C[:,1,0]=T['cx']
    q=lambda a,b: np.einsum('ni,nij,nj->n',a,C,b)*f
    P['ctt'],P['crr'],P['ctr'],P['tv']=q(t,t),q(u,u),q(t,u),t; P['sig']=np.sqrt((P['ctt']+P['crr'])/2); P['vm']=np.sqrt(10/P['M']); P['ls']=np.log10(P['s'])   # limit of the finder: escape from 5 suns, as `lim` of the fast table
    P['x']={f:O.GMSUN*P['M']/(P['s']*O.KAU)**2/O.FOOT[f]['a0'] for f in FT}
    ru=np.where(wd,0,T['ru']); G=np.where(wd,-99,T['G']); P['none']=wd.all(1); P['ruwe']=np.where(P['none'],1.,ru.max(1)); P['bright']=np.where(P['none'],15.,G.max(1))
    P['sign']=np.searchsorted([1.02,1.05],P['ruwe'],side='right'); P['ld']=np.log(P['d']/250); P['br']=P['bright']/2-7.5; P['ls2']=np.log(P['s']/2); P['dist3']=np.searchsorted([150,250],P['d']); P['M0']=np.array([np.median(P['M'][P['group']==g]) for g in (0,1)])[P['group']]
    return P
def sub(P,k): return S21.sub(P,k)
def subQ(Q,k): return S21.subQ(Q,k)
# ---- law of orbit sizes
def counts():
    z=np.load(os.path.join(MY,'sizes.npz')); C={'ord':O.X0.copy()}
    for g in GN: C[g]=z['x_'+g]; C[g+'+']=z['x_'+g]+z['e_'+g]; C[g+'-']=z['x_'+g]-z['e_'+g]
    return C
def KC(c,ls): z=np.load(os.path.join(MY,'kc.npz')); return np.interp(ls,O.SBIN,z['k_'+c]),np.interp(ls,O.SBIN,z['C_'+c])
F.KC=KC
def seen_kernel(rng,al=1.5,n=4000000):
    """separation on the sky over orbit size, for orbits seen at a random time from a random side"""
    e=rng.random(n)**(1/(1+al))*.99; E=H.kepler(rng.uniform(0,2*np.pi,n),e); r=1-e*np.cos(E); mu=rng.uniform(-1,1,n); h=0.02; ed=np.arange(-4,.72,h); return np.histogram(np.log(r*np.sqrt(1-mu*mu)),ed)[0]/n,.5*(ed[1:]+ed[:-1]),h
def fit_sizes(T,g,ker):
    K,kx,h=ker; k=(T['err']<.15)&(T['grp']==g); s=T['s'][k]; lo=np.minimum(np.maximum(.3,4e-3*T['d'][k]),s*.9999); hi=np.maximum(np.minimum(30,s*(.15/T['err'][k])**2),s*1.0001); la=np.arange(np.log(.1),np.log(O.AMAX),h)
    def dens(x): D=np.convolve(np.exp(O.ln_count(np.exp(la),x)+la),K); return la[0]+kx[0]+h*np.arange(len(D)),D
    def cum(x): q,D=dens(x); c=np.r_[0,np.cumsum((D[1:]+D[:-1])/2*h)]; return q,D,lambda z: np.interp(np.log(z),q,c)
    def L(x): q,D,at=cum(x); return -np.sum(np.log(np.interp(np.log(s),q,D))-np.log(at(hi)-at(lo)))+np.sum((x-O.X0)**2)/2/.3**2   # held to the ordinary law by 0.3 each: the widest bin alone says little
    x=minimize(L,O.X0,method='Nelder-Mead',options=dict(xatol=1e-3,fatol=1e-3,maxiter=800)).x; J=np.zeros((3,3)); d=.05; I=np.eye(3)*d
    for i in range(3):
        for j in range(3): J[i,j]=(L(x+I[i]+I[j])-L(x+I[i]-I[j])-L(x-I[i]+I[j])+L(x-I[i]-I[j]))/4/d/d
    e=np.sqrt(np.diag(np.linalg.inv(J))); ed=np.array([.3,.6,1,1.7,3,5,8,15,30.01])
    def pred(x): q,D,at=cum(x); tot=at(hi)-at(lo); return np.array([np.sum(np.maximum(at(np.minimum(b,hi))-at(np.maximum(a,lo)),0)/tot) for a,b in zip(ed[:-1],ed[1:])])
    n=np.histogram(s,ed)[0]; p=pred(x); p0=pred(O.X0); return x,e,n,p,np.sum((n-p)**2/p),np.sum((n-p0)**2/p0),2*(L(O.X0)-L(x))
# ---- rows
BASE=dict(F.BASE)
ROWS={k:v for k,v in F.ROWS.items() if k not in ('keepmine','steeper','flatter')}; ROWS['steeper']=dict(sz='+'); ROWS['flatter']=dict(sz='-'); ROWS['ordinary']=dict(sz='ord'); ROWS['wdhide']=dict(wdhide=1)
OWNLIB=('steeper','flatter','ordinary','published','round','long')
def row(name,g): r=dict(BASE); r.update(ROWS[name]); z=r.pop('sz',''); r['counts']='ord' if z=='ord' else GN[g]+z; return r
def libfile(g): return os.path.join(MY,'lib_%s.npz'%g)
def makelib(c,shape):
    x=counts()[c]; rng=np.random.default_rng([32,sum(map(ord,c+shape))]); L={'newton':np.concatenate([O.library(rng,None,1.,x,shape,nkeep=20000,ntot=8000000)[0] for _ in range(5)],1)}
    for f in FT: L[f]=np.array([O.library(rng,f,M,x,shape,nkeep=12000,ntot=2000000)[0] for M in O.MGRID])
    return L
def poly(P,deg=4):
    host=np.where(P['wd'][:,0]&~P['wd'][:,1],P['M2'],P['M1']); V=[np.log(P['s']),np.log(P['M']),np.log(P['d']),host/P['M']]; V=[(v-v.mean())/v.std() for v in V]
    return np.array([np.prod([v**q for v,q in zip(V,e)],0) for e in itertools.product(range(deg+1),repeat=4) if sum(e)<=deg]).T
def buildg(P,foot,r,L,K=100,seed=5):
    """tables of one group: bound pairs and pairs with a hidden star, on Newton's orbits and on the law's"""
    rng=np.random.default_rng(seed); hid=F.Hidden(r); bN,bL=F.bound(P,foot,r,L,rng); p1,p2=(hid.share(P[m],P['d'],P['s'])*(1. if r.get('wdhide') else ~P['wd'][:,i]) for i,m in enumerate(('M1','M2')))
    k,C=KC(r['counts'],P['ls']); n=len(k); can=np.where(p1+p2>0)[0]; f=np.sqrt(r['ferr'])*P['sig']; A=np.zeros((2,len(can),5)); s=f[can]; vm=P['vm'][can]+2*P['sig'][can]
    for _ in range(K):
        kick=None
        for w,law in enumerate((None,foot)):
            z,kick=F.with_hidden(rng,hid,P,can,p1,p2,L,law,kick); z=z+rng.normal(size=z.shape)*s[:,None]; v=np.hypot(z[:,0],z[:,1]); y=(z[:,0]**2+k[can]*z[:,1]**2-s**2*(1+k[can]))/C[can]; cat=v<vm; inn=cat&(v<r['cut'])
            A[w]+=np.c_[cat,inn,y*inn,y*y*inn,cat&(v>F.FAST[0])&(v<F.FAST[1])]
    A/=K; X=poly(sub(P,can)); sm=X@np.linalg.lstsq(X,np.concatenate([A[0],A[1]],1),rcond=None)[0]; hN,hL=bN.copy(),bL.copy(); hN[can]=np.clip(sm[:,:5],0,None); hL[can]=np.clip(sm[:,5:],0,None)
    return dict(bN=bN,bL=bL,hN=hN,hL=hL,h=1-(1-p1)*(1-p2),p1=p1,p2=p2,k=k,C=C)
def bfile(f,name): return os.path.join(MY,'build_%s_%s.npz'%(f,name))
def loadb(f,name): z=np.load(bfile(f,name)); Q={k:z[k].astype(float) for k in z.files}; Q['row']=row(name,0); return Q
# ---- the fit
PN=['beta','A_W','A_L','m_W','m_L','a_W','a_L','r_1.02-1.05','r_1.05-1.10','d1','d2_1','d2_2','d3','e_W','e_L','c']; NP=len(PN)
def prior(f,signs='told'):
    """A1's numbers from WBM21's SECOND program: means and errors of r, d1, d2, d3; middle odds = mean of its four sets, error 0.6 from the page"""
    z=np.load(os.path.join(MY,'a1.npz')); nm='one' if signs=='dropped' else 'full'; t,e=z['t_%s_%s'%(f,nm)],z['e_%s_%s'%(f,nm)]; mu=np.zeros(NP); sd=np.zeros(NP); mu[1:3]=1; sd[0:3]=np.inf; sd[3:5]=.15; mu[5:7]=t[6:10].mean(); sd[5:7]=.6; sd[13:15]=.35; sd[15]=.08
    if signs!='dropped': ix=[10,11,13,14,15,17]; mu[7:13]=t[ix]; sd[7:13]=e[ix]*(3 if signs=='loose' else 1)
    return mu,sd
def share(Q,P,t):
    h=np.clip(Q['h'],1e-9,.99); r=np.r_[0,t[7:9]]; d2=np.r_[0,t[10:12]]; s=P['sign']; f=expit(np.log(h/(1-h))+t[5:7][P['group']]+r[s]+(t[9]+d2[s])*P['ld']+t[12]*P['br']+t[15]*P['ls2']); return np.where(Q['h']>0,f,0)
def model(Q,P,t):
    g=P['group']; be=t[0]; b=Q['bN']+be*(Q['bL']-Q['bN']); h=Q['hN']+be*(Q['hL']-Q['hN']); f=share(Q,P,t); lb=b[:,2]/b[:,1]; q=(1-f)*b[:,1]+f*h[:,1]; sh=f*h[:,1]/q
    my=t[1:3][g]*(1+t[3:5][g]*np.log(P['M']/P['M0']))*lb+sh*(h[:,2]/h[:,1]-lb); cat=(1-f)*b[:,0]+f*h[:,0]; return my,np.maximum((1-f)*b[:,4]/cat,0),np.maximum(f*h[:,4]/cat*(1+t[13:15][g]),0)
def fit(Q,P,ut,ur,pri,beta=None,passes=3):
    r_=Q['row']; v=np.hypot(ut,ur); y=(ut**2+Q['k']*ur**2-r_['ferr']*(P['ctt']+Q['k']*P['crr']))/Q['C']; inn=v<r_['cut']; g=P['group']; gs=[q for q in (0,1) if (inn&(g==q)).sum()>20]; mu,sd=pri
    fr=[p for p in range(NP) if sd[p]>0 and not (p in (1,3,5,13) and 0 not in gs) and not (p in (2,4,6,14) and 1 not in gs) and not (p==0 and beta is not None)]; t=mu.copy(); t[0]=.5 if beta is None else beta; pf=np.array([p for p in fr if np.isfinite(sd[p])])
    fast=(v>F.FAST[0])&(v<F.FAST[1]); cell=g*9+P['sign']*3+P['dist3']; nc=18; No=np.bincount(cell[fast],minlength=nc); occ=np.bincount(cell,minlength=nc)>0; yi=y[inn]; f=share(Q,P,t)
    for ps in range(passes):
        w=1/S21.variance(Q,P,f); sw=np.sqrt(w[inn])
        def res(t):
            m_,nb,nh=model(Q,P,t); m=np.maximum(np.bincount(cell,nb+nh,nc),1e-3)[occ]; N=No[occ]; return np.concatenate([(yi-m_[inn])*sw,np.sign(N-m)*np.sqrt(np.maximum(2*(m-N+N*np.log(np.maximum(N,1e-9)/m)*(N>0)),0)),(t[pf]-mu[pf])/sd[pf]])
        r=res(t); lm=1e-4
        for it in range(40):
            J=np.empty((len(r),len(fr)))
            for a,p in enumerate(fr): q=t.copy(); q[p]+=2e-3; J[:,a]=(res(q)-r)/2e-3
            N=J.T@J; G=J.T@r; good=False
            for _ in range(8):
                st=np.clip(-np.linalg.solve(N+lm*np.diag(np.diag(N)),G),-.7,.7); q=t.copy(); q[fr]+=st; r2=res(q)
                if np.sum(r2**2)<=np.sum(r**2)+1e-7: good=True; lm=max(lm/10,1e-7); break
                lm*=10
            if not good: break
            dc=np.sum(r**2)-np.sum(r2**2); t,r=q,r2
            if dc<1e-3 and np.max(np.abs(st))<2e-2: break
        f=share(Q,P,t)
    er=np.zeros(NP); er[fr]=np.sqrt(np.diag(np.linalg.inv(N))); my,nb,nh=model(Q,P,t)
    return dict(t=t,er=er,y=y,inn=inn,my=my,w=w,No=No,Mu=np.bincount(cell,nb+nh,nc),n=int(inn.sum()),f=f,ok=good,fr=fr)
ED=np.array([0,1,3,10,30,100,1e9])
def g2(m,P,x):
    """six bins of pull, two groups"""
    w=m['w']*m['inn']; r=m['y']-m['my']; q=(np.searchsorted(ED,x)-1)*2+P['group']; n=np.bincount(q,m['inn'],12); W=np.bincount(q,w,12); D=np.bincount(q,w*r,12)/np.maximum(W,1e-9); ok=n>=20; c=np.sum((D*D*W)[ok]); df=int(ok.sum())-4
    a=lambda z: (np.bincount(q,w*z,12)/np.maximum(W,1e-9)).reshape(6,2)
    return dict(c=c,df=df,p=chi2.sf(c,df),z=(D*np.sqrt(W)).reshape(6,2),n=n.reshape(6,2).astype(int),y=a(m['y']),my=a(m['my']),e=1/np.sqrt(np.maximum(W,1e-9)).reshape(6,2))
g3,g6=S21.g3,S21.g6
def simset(): return [{k:z[k].astype(np.float32) for k in z.files} for z in [np.load(libfile(g)) for g in GN]],[F.Hidden(row('main',g)) for g in (0,1)]
def simsky(rng,P,Q,f,truth,L,hids):
    """the pairs' own places, masses, errors; hidden stars with A1's odds; one library and one kind of companions a group"""
    S=dict(Q); S['h']=share(Q,P,prior(f)[0]); out=np.zeros((len(P['s']),2))
    for g in (0,1): k=P['group']==g; Pg=sub(P,k); Pg['group']=np.zeros(k.sum(),int); out[k]=F.sky(rng,Pg,subQ(S,k),L[g],hids[g],f,truth)[0]
    return out
if __name__=='__main__':
    what=sys.argv[1]; t0=time.time(); np.set_printoptions(linewidth=170,suppress=True); tick=lambda: 't=%.0fs'%(time.time()-t0)
    if what=='a1':                                                       # WBM21's second program once more on its own pairs: values and errors of the sign terms, and of the form without signs
        F.DAT=OLD; F.KC=OLDKC; O.FOOT['can']['a0']=9.36e-11; O.FOOT['alt']['a0']=1.13e-10; P=S21.pairs(); ut,ur=S21.real(P); k=P['main']; Pk=sub(P,k); out={}
        for f in FT:
            Q=S21.F.loadb(f,'main'); Q=subQ(Q,k)
            for form in ('full','one'): m=S21.fit(Q,Pk,ut[k],ur[k],form=form); out['t_%s_%s'%(f,form)]=m['t']; out['e_%s_%s'%(f,form)]=m['er']; print(f,form,'beta %.3f'%m['t'][0],'a',m['t'][6:10].round(2),'middle %.2f'%m['t'][6:10].mean(),'r',m['t'][10:12].round(2),m['er'][10:12].round(2),'d1 %.2f +- %.2f'%(m['t'][13],m['er'][13]),'d2',m['t'][14:16].round(2),m['er'][14:16].round(2),'d3 %.2f +- %.2f'%(m['t'][17],m['er'][17]),tick(),flush=True)
        np.savez(os.path.join(MY,'a1.npz'),**out)
    if what=='nodes':
        rng=np.random.default_rng(320); n=30000; MN=np.geomspace(.08,2.7,12); DN=np.array([12.,40.,75.,110.,150.,200.,260.,330.,460.]); out={}
        for i,m in enumerate(MN):
            for j,d in enumerate(DN):
                o=H.companions(rng,np.full(n,m),np.full(n,d)); k=np.where((o['left']>1e-3)&(o['a']<.35*32e3))[0]; k=k[np.argsort(o['a'][k])]; out['%d_%d'%(i,j)]=np.c_[o['a'][k],o['q'][k],o['lp'][k],o['dm'][k]/m,o['kx'][k],o['ky'][k],o['left'][k]].astype(np.float32)
        np.savez(os.path.join(MY,'second_nodes.npz'),n=n,MN=MN,DN=DN,**out); print('nodes',tick())
    if what=='sizes':
        T=table(); wd=T['wd']; k=(T['err']<.15)&wd.any(1); q=np.where(wd[:,0],T['m'][:,0],T['m'][:,1])[k]; o=np.where(wd[:,0],T['M1'],T['M2'])[k]; print(LINE); print('white dwarfs, my masses: 5, 50, 95 per cent %s; against the table: middle ratio %.3f, spread %.3f'%(np.percentile(q,[5,50,95]).round(2),np.median(q/o),np.std(q/o)))
        ker=seen_kernel(np.random.default_rng(3)); out={}
        for g in (0,1): x,e,n,p,c,c0,dl=fit_sizes(T,g,ker); out['x_'+GN[g]]=x; out['e_'+GN[g]]=np.maximum(e,O.DX); print('%s: orbit sizes a^-x, x = %s +- %s (under 5, 5 to 15, over 15 thousand au; ordinary %s); counts %s, foretold %s: chi2 %.1f for %d; with the ordinary law %.1f for 8, 2 dlnL %.1f for 3'%(GN[g],x.round(2),e.round(2),O.X0,n,p.round(0),c,len(n)-3,c0,dl))
        np.savez(os.path.join(MY,'sizes.npz'),**out)
        P=pairs(); print('pairs %s; under a0 %s; my errors over 0.15: %d; middle mass W %.2f, L %.2f'%(np.bincount(P['group']),[int((P['x'][f]<1).sum()) for f in FT],(P['sig']>.15).sum(),*[np.median(P['M'][P['group']==g]) for g in (0,1)])); print('signs W, L',[np.bincount(P['sign'][(P['group']==g)&~P['none']]) for g in (0,1)],tick())
    if what=='kc':
        C=counts(); O.COUNTS=C; out={}
        for c in C: k,c_,m=O.kc_table(c,ntot=12e6); out['k_'+c]=k; out['C_'+c]=c_; print(c,'mean y, published / main orbits: %s / %s'%(m['published'][1:20:4].round(3),m['main'][1:20:4].round(3)),tick(),flush=True)
        np.savez(os.path.join(MY,'kc.npz'),**out)
    if what=='build':                                                    # one library, both footings, all rows that use it
        g=GN.index(sys.argv[2]); case=sys.argv[3]; P=pairs(); Pg=sub(P,P['group']==g); names=[n for n in ROWS if n not in OWNLIB] if case=='main' else [case]; r0=row(case,g)
        L=makelib(r0['counts'],r0['shape']); print(sys.argv[2],case,'library',tick(),flush=True)
        if case=='main': np.savez(libfile(GN[g]),**{k:v.astype(np.float16) for k,v in L.items()})
        for f in FT:
            for n in names:
                Q=buildg(Pg,f,row(n,g),L); np.savez(os.path.join(MY,'part_%s_%s_%s.npz'%(f,n,GN[g])),**{a:b.astype(np.float32) for a,b in Q.items()})
                if n==case: wk=Pg['x'][f]<1; B=Q['bL'][:,2]/Q['bL'][:,1]/(Q['bN'][:,2]/Q['bN'][:,1])-1; hh=Q['hN'][:,2]/Q['hN'][:,1]-Q['bN'][:,2]/Q['bN'][:,1]; print(f,n,'under a0 %d: boost %.3f, census share %.3f, adds %.2f; strong: boost %.3f, share %.3f, adds %.2f'%((wk.sum(),)+sum(((B[q].mean(),Q['h'][q].mean(),hh[q&(Q['h']>0)].mean()) for q in (wk,Pg['x'][f]>6)),())),tick(),flush=True)
    if what=='join':
        P=pairs(); n=len(P['s'])
        for f in FT:
            for nm in ROWS:
                z=[np.load(os.path.join(MY,'part_%s_%s_%s.npz'%(f,nm,g))) for g in GN]; out={}
                for a in z[0].files:
                    o=np.zeros((n,)+z[0][a].shape[1:],np.float32)
                    for g in (0,1): o[P['group']==g]=z[g][a]
                    out[a]=o; assert np.isfinite(o).all(),(f,nm,a)
                np.savez(bfile(f,nm),**out)
        for q in os.listdir(MY):
            if q.startswith('part_'): os.remove(os.path.join(MY,q))
        print('joined',tick())
    if what=='skies':
        f=sys.argv[2]; tr=int(sys.argv[3]); a,b=int(sys.argv[4]),int(sys.argv[5]); P=pairs(); Q=loadb(f,'main'); L,hids=simset(); pri=prior(f); x=P['x'][f]
        for i in range(a,b):
            fn=os.path.join(MY,'sky_%s_%d_%03d.npz'%(f,tr,i))
            if os.path.exists(fn): continue
            u=simsky(np.random.default_rng([32,i,tr,ord(f[0])]),P,Q,f,tr,L,hids); m=fit(Q,P,u[:,0],u[:,1],pri); B=g2(m,P,x); z=g3(m,P,x)[1]; s6=max(np.abs(np.concatenate(list(g6(m,P,x).values())))); np.savez(fn,t=m['t'],er=m['er'],chk=[B['p'],z,s6,S21.spread(m)])
            print(f,tr,i,'beta %.3f +- %.3f'%(m['t'][0],m['er'][0]),'A',m['t'][1:3].round(3),'a',m['t'][5:7].round(2),'G2 %.3f G3 %.1f G6 %.1f spread %.3f'%(B['p'],z,s6,S21.spread(m)),m['ok'],tick(),flush=True)
