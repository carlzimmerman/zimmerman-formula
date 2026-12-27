"""made-up skies through the whole chain. usage: mock.py truth seed ... ; truths: newton, law, drawn
the made-up truth comes from clusters that the asking never uses (one in four); the stars are lost the one or the other way; one listed star in 25 is a stranger for seeds under 3, none for the others"""
import sys,pickle; from core import *
def main(truth,seed):
    c,P=clusters(); v=c.vote.values; c=c[v].reset_index(drop=True); P=P[v]; rng=np.random.default_rng(1000+seed); o=pd.read_pickle(EXT+'/open.pkl')
    kind='newton' if truth=='newton' else 'lawc'; T=Lib(kind,lambda p,b:b%8 in(3,6)); cwt=np.interp(CC,[0,.4,.75,1],[1,1,.85,.6]); way=['far','thin'][seed%2]
    nb=neighbours(T,c,cwt,1.,1.,1.,6); xy=[]; 
    for i in range(len(c)):
        z=None
        for s in rng.permutation(nb[i]):
            z=look(T,s,P[i],c.mlim[i],1.,cwt,way,rng,c.n[i],1,None,.04 if seed<3 else 0.,flat=1.17 if truth=='drawn' else None)
            if z is not None: break
        x,y=(q[0]-np.median(q[0]) for q in z); g=np.hypot(x,y)<1; xy.append((x[g],y[g]))
    Y=np.array([measure(x[None],y[None])[0] for x,y in xy]); r=[np.hypot(*z) for z in xy]; c['rh']=[np.median(q) for q in r]; c['n']=[len(q) for q in r]
    rh=np.array([np.histogram(q,CB)[0]/len(q) for q in r]); asked={}
    N,L=Lib('newton',lambda p,b:b%8 not in(3,6)),Lib('lawc',lambda p,b:b%8 not in(3,6))
    for w in('far','thin'):
        q=[]
        for lib in(N,L): cw=lost(lib,c,P,rh,w,it=3); A,S,_=ask(lib,c,P,cw,w,K=6,nd=6,seed=seed); q.append(smooth(c,A,S)); V=S if lib is N and w=='far' else V
        asked[w]=q
    print('TRUTH',truth,seed,'lost',way,end=' | '); r=words(c,Y,V,asked); r['truth']=truth; r.update(Y=Y,V=V,asked=asked,c=c); pickle.dump(r,open(EXT+'/mock_%s_%d.pkl'%(truth,seed),'wb'))
for a in sys.argv[1:]: t,s=a.split(','); main(t,int(s))
