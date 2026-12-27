"""asked shapes for the real list (only its spreads, numbers, brightness; no direction). usage: ask.py kind way tag  -> ask_kind_way_tag.npz"""
import sys,os; from core import *
def subset(c,o,mask):
    o=o[mask]; g=o.groupby('id'); d=c.copy(); n=d.id.map(g.size()).fillna(0).astype(int); d['n']=n; d['rh']=d.id.map(g.r.median()); G=d.id.map(g.phot_g_mean_mag.quantile(.85))
    d['mlim']=np.clip(np.interp(G-5*np.log10(d.distance_50/10)-.83*d.AV50,GG[::-1],MG[::-1]),.5,1.6); return d,(d.n>=10).values,o
def bright(o): return (o.phot_g_mean_mag<=o.groupby('id').phot_g_mean_mag.transform('median')).values
def main(kind,way,tag):
    fn=EXT+'/ask_%s_%s_%s.npz'%(kind,way,tag)
    if os.path.exists(fn): return
    c,P=clusters(); o=pd.read_pickle(EXT+'/open.pkl'); ok=np.ones(len(c),bool)
    k={'mass-':dict(fm=.7),'mass+':dict(fm=1.4),'size+':dict(fsize=1.1),'size-':dict(fsize=.9),'strangers':dict(strangers=.1),'deep2':dict(deep=2.),'draw2':dict(seed=9),'numean':dict(nucol='nub'),'pull2':dict(fm=2.,mm=1.),'pull4':dict(fm=4.,mm=1.),'pull8':dict(fm=8.,mm=1.)}.get(tag,{})
    keep={'atrest':lambda p,b:p[3]==1,'turning':lambda p,b:p[3]==0,'slow':lambda p,b:p[2]<1.08,'fast':lambda p,b:p[2]>=1.08,'small':lambda p,b:p[1]<.3,'wide':lambda p,b:p[1]>=.3}.get(tag)
    if tag=='prob': c,ok,o=subset(c,o,(o.probability>=.5).values)
    if tag=='bright': c,ok,o=subset(c,o,bright(o))
    if tag!='main': ok=ok&c.vote.values          # the changes are asked only for the clusters that vote
    c0=c; c=c[ok].reset_index(drop=True); P=P[ok]; o=o[o.id.isin(c.id)]
    L=Lib(kind,keep)
    if tag=='oldsize': c['rh']=np.clip(c.r50Jpc/c.rJpc,.05,.75); cw=np.ones(len(CC))
    else:
        kk={a:b for a,b in k.items() if a!='seed'}; cw=lost(L,c,P,hists(o.id.values,o.r.values,c),way,**kk)
    A,S,_=ask(L,c,P,cw,way,K=10 if tag=='main' else 8,nd=10 if tag=='main' else 6,**k); a=smooth(c,A,S)
    f=lambda q:(lambda z:(z.__setitem__(ok,q),z)[1])(np.full((len(ok),q.shape[1]),np.nan))
    np.savez(fn,A=f(a),raw=f(A),S=f(S),cw=cw,n=c0.n.values); print(kind,way,tag,'share listed',cw.round(2),'E %.4f C %.4f spread real/made %.3f'%(np.nanmean(A[:,0]),np.nanmean(A[:,4]),np.nanmedian(c.rh/A[:,6])),flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]: main(*a.split(','))
