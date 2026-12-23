from ext import *
a=pd.read_pickle('clean.pkl'); R={}
def pr(k,v): R[k]=v; print(k,v,flush=True)
law=lambda b,f='canonical':Fit(b,mk('law',f)).fit()
def LG(n,s=None,wide=False):  # log-mean relation tables
    rel,sc={'moster':(ms_moster,0.15),'behroozi':(ms_behroozi,0.218)}[n]; return mean_halo(rel,sc if s is None else np.hypot(sc,s),'log')
print('--- fair halos together: mean of log M, contraction 0.8 (standard), star mass error folded in')
gl=np.arange(6.0,12.6,0.01)
RELS={'moster':LG('moster'),'behroozi':LG('behroozi'),'lensing':(gl,lM_lens(gl,'log')),'moster+e':LG('moster',0.15),'behroozi+e':LG('behroozi',0.15)}
subs={'all':a,'noS':a[a.rung!='S'].reset_index(drop=True),'S':a[a.rung=='S'].reset_index(drop=True)}
for f in A0:
    for t,b in subs.items():
        l=law(b,f)['L']; o={}
        for n,r in RELS.items():
            for nu in(0.0,0.8): o['%s nu%.1f'%(n,nu)]=round(Fit(b,XModel(n,rel=r,core='nu',p=dict(nu=nu))).fit()['L']-l,1)
        pr('fair %s %s'%(f,t),o)
print('--- known halo scatter in place of a free one (halo mass at given star mass from the relation, concentration 0.11 dex); law with none')
def expsc(F,n):
    lM=np.arange(9.0,15.9,0.01); nn=10**np.interp(lM,HC[:,0],np.log10(HC[:,1])); rel,sc={'moster':(ms_moster,0.15),'behroozi':(ms_behroozi,0.218)}.get(n,(ms_moster,0.15)); ms=rel(lM); out=[]
    for s in np.log10(F.a.ms.values):
        w=nn*np.exp(-0.5*((s-ms)/sc)**2); m=(w*lM).sum()/w.sum(); out.append(np.sqrt((w*(lM-m)**2).sum()/w.sum()))
    return np.array(out)
z0=np.zeros(3)
for f in A0:
    L=Fit(a,mk('law',f)); l0=L.chi(L.y,z0)[0]; lf=L.fit()['L']; o={'law none':round(l0,1),'law free':round(lf,1)}
    for n in('moster','behroozi','lensing'):
        H=Fit(a,XModel(n,rel=RELS[n],p={})); e=expsc(H,n); ex=np.sqrt((H.d['hm']*e)**2+(H.d['hc']*0.11)**2)
        H.s2=H.s2+ex**2; o[n]=dict(expected=round(float(np.median(ex)),3),G_none=round(H.chi(H.y,z0)[0]-l0,1),G_free_on_top=round(H.fit()['L']-lf,1),G_exp_vs_law_free=round(H.chi(H.y,z0)[0]-lf,1))
    pr('known scatter '+f,o)
print('--- trends of the misses, each beside rung means and ordinary mass; z against 150 made-up samples of the same model')
lb=np.log10(a.ms+a.mg); cols=dict(mass=lb-10.5, radius_at_mass=np.log10(a.R), size_R_over_Rd=np.log10(a.R/a.Rd.clip(lower=0.05)), star_surface=np.log10(a.ms/(2*np.pi*a.Rd.clip(lower=0.05)**2*1e6)), gas_share=np.log10(a.mg/a.ms).clip(-1.5,1.5))
D=pd.DataFrame(cols)
def slopes(F,y,sc):
    w=1/(F.s2+sc[F.idx]**2); J=np.array([(F.idx==j)*1. for j in range(3)]).T; o=[]
    for c in cols:
        X=np.c_[J,D[c]] if c=='mass' else np.c_[J,D['mass'],D[c]]
        o.append(np.linalg.solve((X.T*w)@X,(X.T*w)@y)[-1])
    return np.array(o)
rng=np.random.default_rng(3)
MM={'law can':mk('law','canonical'),'law alt':mk('law','alt'),'count':mk('count',''),'moster':mk('moster','',mode='log'),'behroozi':mk('behroozi','',mode='log'),'lensing':mk('lensing','',mode='log'),
    'power law Mb':XModel('moster',bymass=True,p=dict(shift=-0.16,slope=-0.28))}
print(' '*14,list(cols))
for n,M in MM.items():
    F=Fit(a,M);q=F.fit(); s=slopes(F,F.y,q['sc']); sim=np.array([slopes(F,F.draw(rng,q['sc']),q['sc']) for _ in range(150)]); z=(s-sim.mean(0))/sim.std(0)
    pr('trend '+n,dict(slope=s.round(3).tolist(),z=z.round(1).tolist()))
    k=(a.rung!='A').values
print('--- radius')
W=dict(lR=0.5,shift=1.,slope=1.,la=1.)
for n,mkf in(('law',lambda p:XModel('law',a0=A0['canonical'],p=p)),('moster log',lambda p:XModel('moster',rel=RELS['moster'],p=p)),('lensing',lambda p:XModel('lensing',rel=RELS['lensing'],p=p))):
    L,p,q,F=freefit(a,mkf,['lR'],W); pr('radius scale free '+n,dict(lR=p['lR'],gain=round(Fit(a,mkf({})).fit()['L']-L,1)))
b=a.copy(); 
for r in 'SPA':
    k=b.rung==r; p=np.polyfit(lb[k],np.log10(b.R[k]),1); b.loc[k,'R']=10**np.polyval(p,lb[k])
def withR(b0,Rn):   # radius swapped in the extra pull only (b kept)
    c=b0.copy(); c['R']=Rn; return c
for n,M in(('law',mk('law','canonical')),('moster log',XModel('moster',rel=RELS['moster'],p={})),('behroozi log',XModel('behroozi',rel=RELS['behroozi'],p={})),('lensing',mk('lensing','')),('power law Mb',MM['power law Mb'])):
    pr('typical radius for its mass in place of its own, loss for '+n,round(Fit(withR(a,b.R.values),M).fit()['L']-Fit(a,M).fit()['L'],1))
print('--- power law of ordinary mass: set on one part, judged on the other')
S=subs['S'];N=subs['noS']; Pq=a[a.rung=='P'].reset_index(drop=True); W2=dict(shift=1.,slope=1.)
mkp=lambda p:XModel('moster',bymass=True,p=p); mkl=lambda p:XModel('law',a0=A0['canonical'],p=p)
for t,tr,te in(('set on S, judged on P+A',S,N),('set on S, judged on P',S,Pq),('set on P+A, judged on S',N,S)):
    _,p,_,_=freefit(tr,mkp,['shift','slope'],W2); _,pl,_,_=freefit(tr,mkl,['la'],W)
    pr(t,dict(p=p,G_vs_law=round(Fit(te,mkp(p)).fit()['L']-law(te)['L'],1),la=pl,G_vs_law_with_a0_set_too=round(Fit(te,mkp(p)).fit()['L']-Fit(te,mkl(pl)).fit()['L'],1)))
print('--- giants')
A=load_A()
def giants(A,tag,f):
    c=budget(pd.concat([load_S(),A],ignore_index=True)); F=Fit(c,mk('law',f));q=F.fit(); t=F.rungs_table(q); pr('giants %s %s'%(tag,f),{r:(t[r]['miss'],t[r]['chance'],t[r]['err'],t[r]['own']) for r in t})
for f in A0:
    giants(A,'as frozen',f); B2=A.copy(); B2['V']=A.vmax; B2['eV']=A.dvmax; giants(B2,'Ogle speed with Ogle radius',f)
hv=a[(a.V>240)].reset_index(drop=True)
for f in A0:
    for r in 'SPA':
        b=hv[hv.rung==r].reset_index(drop=True)
        if len(b)<4: continue
        F=Fit(b,mk('law',f)); q=F.fit(); t=F.rungs_table(q)[r]; pr('V>240 (biased pick) %s %s'%(r,f),dict(n=len(b),miss=t['miss'],chance=t['chance']))
    hm=a[(lb>11.0)&(a.rung!='A')].reset_index(drop=True); F=Fit(hm,mk('law',f)); q=F.fit(); pr('ordinary mass above 1e11 in S and P %s'%f,{r:(v['n'],v['miss'],v['chance'],v['own']) for r,v in F.rungs_table(q).items()})
json.dump(R,open('attack4.json','w'),indent=0,default=float)
