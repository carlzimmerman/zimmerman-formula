from ext import *
R={}
def pr(k,v): R[k]=v; print(k,v,flush=True)
a=pd.read_pickle('clean.pkl')
class FitX(Fit):
    """adds free halo mass and slope (prior 1 dex, 1 per dex) as straight-line columns"""
    def __init__(s,a,M,**k):
        super().__init__(a,M,**k); x=np.log10(a.ms.values+a.mg.values)-10.5; s.X=np.c_[s.X,s.d['hm'],s.d['hm']*x]; s.P=np.r_[s.P,1.,1.]
def power(a,f,p0,n=30):
    M=XModel('moster',bymass=True,p=p0); L=Fit(a,mk('law',f)); H=FitX(a,M); rl=L.fit(); rh=H.fit(); rng=np.random.default_rng(4); o={}
    P0=H.P.copy()
    for t,F,r in(('law',L,rl),('halo',H,rh)):
        g=[]
        for _ in range(n):
            if t=='halo': H.P=np.r_[P0[:-2],1e-6,1e-6]
            lv=F.f0+F.draw(rng,r['sc']); H.P=P0
            g.append(H.fit(lv-H.f0,r['sc'],it=2)['L']-L.fit(lv-L.f0,r['sc'],it=2)['L'])
        o[t]=np.quantile(g,[.025,.5,.975]).round(1).tolist()
    return dict(G=round(rh['L']-rl['L'],1),law_true=o['law'],halo_true=o['halo'],own=rh['sc'].round(3).tolist(),law_own=rl['sc'].round(3).tolist(),miss={r:(v['miss'],v['chance']) for r,v in H.rungs_table(rh).items()})
for f in A0:
    pr('halo mass = power law of ordinary mass, two free numbers | %s'%f,power(a,f,dict(shift=-0.16,slope=-0.28)))
# penultimate ring
S=load_S(); P=load_P(ring=-2); s2=[]
for r in S.itertuples():
    d=np.loadtxt(GV+'sparc_data/%s_rotmod.dat'%r.name); d=d[d[:,1]>0]; k=np.argmin(abs(d[:,0]-0.75*r.R)); q=d[k]; s2.append((q[0],q[1],q[2],q[3]*abs(q[3]),.5*q[4]*abs(q[4]),.7*q[5]*abs(q[5])))
S[['R','V','eV','b_gas','b_disc','b_bul']]=np.array(s2)
b=budget(pd.concat([S,P,load_A()],ignore_index=True)); b=b[b.name!='AHCJ021623.5+320013'].reset_index(drop=True)
for f in A0:
    L=Fit(b,mk('law',f));l=L.fit(); pr('ring further in (S at 0.75 R, P one ring in) %s'%f,dict(G={m:round(Fit(b,mk(m,f)).fit()['L']-l['L'],1) for m in MODELS[1:]},law={r:(v['miss'],v['own']) for r,v in L.rungs_table(l).items()}))
# concrete light: how the published halos do by own mass bins (misses)
a['lb']=np.log10(a.ms+a.mg); bins=[7,8.5,9.25,10,10.75,11.3,12]
print('mean miss by ordinary mass'); 
for n,M in(('law',mk('law','canonical')),('count',mk('count','')),('moster log',XModel('moster',rel=mean_halo(ms_moster,.15,'log'),p={})),('behroozi log',XModel('behroozi',rel=mean_halo(ms_behroozi,.218,'log'),p={})),('lensing',mk('lensing',''))):
    y=np.log10(a.V.values)-M.logV(a); pr('bins '+n,[(int(k.sum()),round(float(np.median(y[k])),3),round(float(y[k].std(ddof=1)),3)) for lo,hi in zip(bins[:-1],bins[1:]) for k in[((a.lb>=lo)&(a.lb<hi)).values]])
json.dump(R,open('attack6.json','w'),indent=0,default=float)
