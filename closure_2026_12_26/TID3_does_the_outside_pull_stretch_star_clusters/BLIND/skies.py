"""made-up skies through the whole chain. usage: skies.py truth,seed ...   truths N, A, B
The truth comes from clusters that the asking never uses (places 3 and 6 of every 8). Stars are lost as in the real list: by a curve that depends on the spread
(shares found from distances only in TID2) for even seeds, by one curve for all for odd seeds; in 3 lists of 10 the thin edge goes instead of the far stars (seeds 2 and up); 3 strangers in 100 in seeds 4 and up."""
import sys; from chain import *
SH=np.array([[1.04,.98,.99,.99,1.01,1.02,.88,.62,.5,.38,.32,.19],[1.07,.98,.98,.98,.99,1.02,1.1,1.05,.86,.75,.71,.52],[1.1,1.03,.9,.95,.96,.95,.99,.95,1.0,.79,.7,.55],[1.]*12]); SAME=np.interp(CC,[0,.4,.75,1],[1,1,.8,.6])
out=lambda s:(s.b%8==3)|(s.b%8==6); rest=lambda s:~out(s)
def asks(c,P,rh,g,seed):
    o={}; pool=Lib3('N1+N2',rest)
    o['N'],cw=full(pool,c,P,rh,g,seed=seed); o['P'],_=full(pool,c,P,rh,g,seed=seed,fm=1.4); o['E'],_=full(pool,c,P,rh,g,'thin',seed=seed)
    for k in('N2','A','B'): o[k],_=full(Lib3(k,rest),c,P,rh,g,seed=seed,usenu=False)
    return o
def main(truth,seed):
    c,P=clusters(); rng=np.random.default_rng([seed,ord(truth)]); T=Lib3('N1+N2' if truth=='N' else truth,out); g=grp(c); cws=SH if seed%2==0 else np.repeat(SAME[None],4,0); nb=np.zeros((len(c),6),int)
    for k in range(4): i=np.flatnonzero(g==k); nb[i]=near(T,c.iloc[i].reset_index(drop=True),cws[k],1.,1.,1.,6,truth=='N')
    xy=[]
    for i in range(len(c)):
        w='thin' if seed>=2 and rng.random()<.3 else 'far'; z=None
        for s in rng.permutation(nb[i]):
            z=look(T,s,P[i],c.mlim[i],1.,cws[g[i]],w,rng,c.n[i],1,None,.03 if seed>=4 else 0.)
            if z is not None: break
        x,y=(q[0]-np.median(q[0]) for q in z); k=np.hypot(x,y)<1; xy.append((x[k],y[k]))
    Y=np.array([measure3(x[None],y[None])[0] for x,y in xy]); r=[np.hypot(*z) for z in xy]; V=np.array([noise(q) for q in r]); c['rh']=[np.median(q) for q in r]; c['n']=[len(q) for q in r]; rh=np.array([np.histogram(q,CB)[0]/len(q) for q in r])
    d=dict(truth=truth,seed=seed,c=c,Y=Y,V=V)
    for nm,g in(('groups',grp(c)),('one',grp(c,True))): d[nm]=asks(c,P,rh,g,seed)
    pickle.dump(d,open(EXT3+'/sky_%s_%d.pkl'%(truth,seed),'wb')); print('sky',truth,seed,flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]: t,s=a.split(','); main(t,int(s))
