import sys,json; from model_g import *
which=sys.argv[1]; lib=wobble_lib(); D_=load(which); ok=np.hypot(*(D_['u']+D_['persp']).T)<D_['umax']*1.01; D_={k:v[ok] for k,v in D_.items()}
UE=np.array([0,.15,.3,.45,.6,.75,.9,1.05,1.2,1.4,1.7,9]);AE=np.array([0,30,60,90.01]);SE=np.array([0,3500,7000,1e9]); MM=D_['M1']+D_['M2']
def cells(E):
    U=np.hypot(*E['u'].T);A=np.degrees(np.arctan2(abs(E['u'][:,1]),abs(E['u'][:,0])))
    return np.histogramdd(np.stack([U,A,E['s']],1),(UE,AE,SE))[0]
for l in open('real.jsonl'):
    r=json.loads(l)
    if r['which']!=which or r['row']!='main' or r['offset']!='off': continue
    a0=FOOT[r['foot']];x=np.array(r['x']);rng=np.random.default_rng(5); S=np.array([cells(simulate(D_,x,a0,rng,lib)[0]) for _ in range(160)]); m=S.mean(0);R=cells(D_)
    def out(nm,ax):
        a=lambda q:q.sum(axis=tuple(ax)) if ax else q
        mm=a(m);sd=np.sqrt(np.maximum(mm,1)); c=lambda q:((a(q)-mm)**2/np.maximum(mm,1)).sum(); cs=np.array([c(q) for q in S]); print(which,r['foot'],nm,'chi2 real %.1f  skies %.1f +- %.1f, share of skies as bad %.3f'%(c(R),cs.mean(),cs.std(),(cs>=c(R)).mean())); return np.round((a(R)-mm)/sd,1)
    out('all cells',[]); print(out('speed x direction',[2]).T); print(out('speed x separation',[1]).T); print(out('direction x sep',[0]).T); print('speed',out('speed',[1,2]), 'counts',R.sum((1,2)).astype(int),'model',m.sum((1,2)).round(0))
