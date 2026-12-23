import sys, json
import core
from core import *
import pandas as pd
class SimbaLin(Simba):
    """neighbours moved to the asked-for masses along a smooth surface fitted to all gas-bearing centrals"""
    def __init__(s,**k):
        super().__init__(**k); q=(s.mh>8.6); s.f=lambda a,b:np.stack([(a-10)**i*(b-9.7)**j for i in range(5) for j in range(5-i)],-1)
        X=s.f(s.ms[q],s.mh[q]); s.cf=np.linalg.lstsq(X,s.ld[q],rcond=None)[0]; s.res=mad(s.ld[q]-X@s.cf); s.P=s.f(s.ms,s.mh)@s.cf; s.key={}
    def idx(s,t,mh):
        ix=super().idx(t,mh); s.key[id(ix)]=(ix,(s.f(t,np.broadcast_to(mh,t.shape))@s.cf)); return ix
    def med(s,ix,r,dm=0):
        q=s.key[id(ix)][1]; return np.median(s.lvd2(ix,r[:,None,None],dm)+q[...,None]-s.P[ix],axis=-1)
orig=pd.read_pickle
def G0(name,D,sb,um,free=1.0,Ks=12,extra=None,**kw):
    rng=np.random.default_rng(3); M={}
    M['simba']=Model(D,'simba',sky=sb,free=free); M['um']=Model(D,'um',sky=um,free=free); M['canonical']=Model(D,'law',A0['canonical']); M['alt']=Model(D,'law',A0['alt'])
    r={}
    for k,m in M.items():
        if extra: extra(D,m)
        m.smin(Ks,rng); r[k]=evalC(D,m,D.lv,1.0,True,**kw)
    line='%-26s n %d C: law %.1f / %.1f simba %.1f um %.1f | G simba %+.1f / %+.1f  um %+.1f / %+.1f  | e %s | pen simba %.1f um %.1f'%(name,D.n,r['canonical']['C'],r['alt']['C'],r['simba']['C'],r['um']['C'],r['simba']['C']-r['canonical']['C'],r['simba']['C']-r['alt']['C'],r['um']['C']-r['canonical']['C'],r['um']['C']-r['alt']['C'],[r[k]['e'] for k in M],r['simba']['pen'].sum(),r['um']['pen'].sum())
    print(line,flush=True); return r,M
def withpkl(p,**k):
    pd.read_pickle=lambda f,*a,**b: orig(p)
    D=Discs(**k); pd.read_pickle=orig; return D
def level(sig):
    def f(D,m):
        for e in ES: m.dF[e]['level']=np.full(D.n,sig)
        m.names=m.names+['level']
    return f
def drop(names):
    def f(D,m): m.names=[n for n in m.names if n not in names]
    return f
def tilt(sig):
    def f(D,m):
        for e in ES: m.dF[e]['slope']=sig*(D.c.lb.values-10.5)
        m.names=m.names+['slope']
    return f
if __name__=='__main__':
    SB=Simba(); UU=UM(); D=Discs()
    G0('as graded',D,SB,UU)
    G0('q0 0.15',withpkl('sample_q0.15.pkl'),SB,UU); G0('q0 0.25',withpkl('sample_q0.25.pkl'),SB,UU)
    G0('width / (1+z)',Discs(zcorr=True),SB,UU)
    G0('deconvolved prior',Discs(prior='deconv'),SB,UU); G0('flat prior',Discs(prior='flat'),SB,UU)
    G0('mean not median',D,Simba(mid='mean'),UM(mid='mean'))
    G0('simba moved to masses',D,SimbaLin(),UU)
    G0('simba star-forming',D,Simba(ssfr=-11.),UU)
    G0('simba HI in 30 kpc',D,Simba(mhcol='masses.HI_30kpc'),UU)
    G0('simba stars in 30 kpc',D,Simba(mscol='masses.stellar_30kpc'),UU)
    G0('simba 100 neighbours',D,Simba(nn=100),UU)
    G0('no 0.008 floor',D,SB,UU,floor=0.0)
    G0('level free',D,SB,UU,extra=level(0.3)); G0('level free 0.03',D,SB,UU,extra=level(0.03))
    G0('level+slope free',D,SB,UU,extra=lambda D,m:(level(0.3)(D,m),tilt(0.3)(D,m)))
    G0('no shared errors but width',D,SB,UU,extra=drop(['star','drift','gas','dist','mass','conc']))
    G0('no spread term',D,SB,UU,nospread=True)
    G0('um observed star masses',D,SB,UM(smcol=4))
    print('DONE')
