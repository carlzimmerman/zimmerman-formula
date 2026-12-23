from ext import *
from scipy.special import gammaln
a=pd.read_pickle('clean.pkl'); R={}
def tfit(a,M,nu=4):
    """robust: Student t with 4 degrees, per-galaxy width^2 = budget + own^2, shared scales with priors"""
    F=Fit(a,M); nr=len(F.rungs); npar=len(F.P)
    def f(x):
        sc=np.abs(x[:nr]); th=x[nr:]*F.P; v=F.s2+sc[F.idx]**2; r=F.y-F.X@th
        return ((nu+1)*np.log1p(r*r/v/nu)+np.log(v)).sum()+(x[nr:]**2).sum()
    q=F.fit(); best=None
    for s in(1.0,0.5):
        r=minimize(f,np.r_[q['sc']*s+0.003,q['th']/F.P],method='L-BFGS-B',options=dict(maxiter=400)); 
        if best is None or r.fun<best.fun: best=r
    return best.fun,np.abs(best.x[:nr])
def Glist(a,foot,mode='mean',t=False):
    o=[]
    for m in MODELS[1:]:
        if t: o.append(round(tfit(a,mk(m,foot,mode=mode))[0]-tfit(a,mk('law',foot))[0],1))
        else: o.append(round(Fit(a,mk(m,foot,mode=mode)).fit()['L']-Fit(a,mk('law',foot)).fit()['L'],1))
    return o
def pr(k,v): R[k]=v; print(k,v,flush=True)
fz=pd.read_pickle('base.pkl')
print('G order: count moster behroozi lensing')
for f in A0:
    pr('robust t4, frozen sample %s'%f,Glist(fz,f,t=True)); pr('robust t4, clean %s'%f,Glist(a,f,t=True)); pr('robust t4 clean, mean log M %s'%f,Glist(a,f,'log',True))
    pr('gauss frozen sample, mean log M %s'%f,Glist(fz,f,'log')); pr('gauss clean, mean log M %s'%f,Glist(a,f,'log'))
lb=np.log10(a.ms+a.mg); ls=np.log10(a.ms)
print('--- by star mass (clean, canonical), refit on the subset')
for lo,hi in((6,8.5),(8.5,9.5),(9.5,10.5),(10.5,12.5),(9.0,12.5),(9.5,12.5)):
    k=((ls>=lo)&(ls<hi)).values; b=a[k].reset_index(drop=True); pr('logMs %.1f-%.1f n=%d'%(lo,hi,k.sum()),dict(mean=Glist(b,'canonical'),log=Glist(b,'canonical','log'),t_log=Glist(b,'canonical','log',True)))
print('--- a0 wanted')
for tag,b in(('all',a),('S',a[a.rung=='S']),('P',a[a.rung=='P']),('A',a[a.rung=='A']),('S+P',a[a.rung!='A'])):
    b=b.reset_index(drop=True)
    for pri in('shared scales free','shared scales fixed'):
        PR=PRI if pri=='shared scales free' else {k:1e-4 for k in PRI}
        g=np.linspace(-0.5,0.7,49); v=[]
        for x in g: v.append(Fit(b,XModel('law',a0=A0['canonical'],p=dict(la=x)),pri=PR).fit(it=2)['L'])
        v=np.array(v); i=v.argmin(); ok=g[v<v.min()+1]; pr('a0 %s, %s'%(tag,pri),dict(a0=round(9.36e-11*10**g[i]*1e10,2),lo=round(9.36e-1*10**ok[0],2),hi=round(9.36e-1*10**ok[-1],2),gain=round(float(np.interp(0,g,v)-v.min()),1)))
print('--- SPARC distances and star masses')
s=a[a.rung=='S']
for tag,k in(('Hubble flow (1)',s.fD==1),('TRGB, Cepheid, SN (2,3,5)',s.fD.isin([2,3,5])),('Ursa Major (4)',s.fD==4),('quality 1',s.Q==1),('no bulge',s.b_bul==0),('Vflat given',s.Vf>0)):
    b=s[k].reset_index(drop=True); F=Fit(b,mk('law','canonical'));q=F.fit(); t=F.rungs_table(q)['S']; pr('S '+tag,dict(n=len(b),law_miss=t['miss'],chance=t['chance'],own=t['own'],G_mean=Glist(b,'canonical'),G_log=Glist(b,'canonical','log')))
for mul in(0.6,0.8,1.0,1.25,1.5):
    b=a[a.rung=='S'].copy().reset_index(drop=True)
    for c in('ms','b_disc','b_bul'): b[c]*=mul
    nop={k:1e-4 for k in PRI}; F=Fit(b,mk('law','canonical'),pri=nop);q=F.fit(); pr('S stars x%.2f, shared scales fixed'%mul,dict(law_L=round(q['L'],1),own=round(float(q['sc'][0]),3),miss=F.rungs_table(q)['S']['miss'],lens=round(Fit(b,mk('lensing','canonical'),pri=nop).fit()['L'],1)))
json.dump(R,open('attack3.json','w'),indent=0,default=float)
