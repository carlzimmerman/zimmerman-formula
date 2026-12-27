"""asked shapes for the real list; only its spreads, numbers and brightness are used, no direction. usage: ask_real.py tag:lib ..."""
import sys; from chain import *
TAGS={'main':{},'P':dict(fm=1.4),'E':dict(way='thin'),'mass-':dict(fm=.7,mm=.7),'mass+':dict(fm=1.4,mm=1.4),'strangers':dict(strangers=.1),'thin':dict(way='thin'),'rest':{},'fast':{},'prob':{},'probP':dict(fm=1.4),'probE':dict(way='thin')}
LIBS={'N':'N1+N2','N2':'N2','A':'A','B':'B','C':'C','Q':'Q'}
def half(s,sp,h): return np.array([np.random.default_rng([sp,int(k)%1000 if k<1000 else int(k),int(b)]).random()<.5 for k,b in zip(s.batch,s.b)])==bool(h)
def real(tag):
    c,P=clusters(); o=pd.read_pickle(EXT+'/open.pkl'); ok=np.ones(len(c),bool)
    if tag.startswith('prob'):
        o=o[o.probability>=.5]; g=o.groupby('id'); c['n']=c.id.map(g.size()).fillna(0).astype(int); c['rh']=c.id.map(g.r.median()); ok=(c.n>=10).values
    c=c[ok].reset_index(drop=True); o=o[o.id.isin(c.id)]; return c,P[ok],hists(o.id.values,o.r.values,c),ok
def main(a):
    tag,lib=a.split(':'); fn=EXT3+'/ask_%s_%s.npz'%(tag,lib)
    if os.path.exists(fn): return
    c,P,rh,ok=real(tag); g=grp(c); keep=None; k=TAGS.get(tag,{})
    if tag=='rest': keep=lambda s:s.par[:,3]==1
    if tag=='fast': keep=lambda s:s.par[:,2]>=1.1
    if tag[0]=='s' and tag[1].isdigit(): sp,h=int(tag[1]),int(tag[2]); keep=lambda s:half(s,sp,h)
    L=Lib3(LIBS[lib],keep); un=lib=='N'; way=k.pop('way','far') if 'way' in k else 'far'
    if tag=='strangers': cws=np.load(EXT3+'/ask_main_%s.npz'%lib)['cws']; A=smooth3(c,ask3(L,c,P,cws,g,way,seed=1,K=6,nd=6,usenu=un,**k))
    else: A,cws=full(L,c,P,rh,g,way,seed=1,usenu=un,**k)
    z=np.full((len(ok),A.shape[1]),np.nan); z[ok]=A; np.savez(fn,A=z,cws=cws); print(a,'clusters',len(np.unique(L.batch*100+L.b)),'snapshots',len(L.q),dict(zip(ST[:2],A.mean(0)[:2].round(4))),'edge share by spread',cws[:,-1].round(2),flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]: main(a)
