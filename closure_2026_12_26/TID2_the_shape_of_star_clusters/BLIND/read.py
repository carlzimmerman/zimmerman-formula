"""THE READING. Opens the places on the sky. usage: read.py"""
import json; from core import *; from ask import subset,bright
c,P=clusters(); o=pd.read_pickle(EXT+'/open.pkl'); s=pd.read_pickle(EXT+'/sealed.pkl'); assert (o.id.values==s.id.values).all(); o['x']=s.x; o['y']=s.y
def shapes(o):
    g=o.groupby('id'); Y=np.full((len(c),len(STATS)),np.nan); k={i:q for i,q in g.indices.items()}; x,y=o.x.values,o.y.values
    for i,a in enumerate(c.id):
        if a in k and len(k[a])>=10: Y[i]=measure(x[k[a]][None],y[k[a]][None])[0]
    return Y
def get(kind,way,tag='main'):
    f=lambda w,t: dict(np.load(EXT+'/ask_%s_%s_%s.npz'%(kind,w,t)))
    if way=='far' or tag=='main': return f(way,tag)
    z=f('far',tag); z['A']=f('thin','main')['A']+z['A']-f('far','main')['A']; return z      # the changes were asked once, for stars lost far out; the step they make is laid on the other way
def asked(tag='main',law='lawc',ltag=None): return {w:(get('newton',w,tag)['A'],get(law,w,ltag or tag)['A']) for w in('far','thin')}
Y=shapes(o); S=get('newton','far')['S']; n=c.n.values.astype(float); V=S.copy()
for j in range(S.shape[1]): V[:,j]=np.sqrt(np.nanmedian(S[:,j]**2*np.minimum(n,300))/n) if j!=4 else np.sqrt(np.nanmedian(S[:,4]**2*np.minimum(n,300))/n)
v=c.vote.values; A=asked(); R={}
print('== the vote (Newton and the law on the canonical footing)'); R['main']=m=words(c,Y,V,A,v); print('contrasts asked',{k:np.round(q,4).tolist() for k,q in m['con'].items()})
print('== seen before'); R['seen before']=words(c,Y,V,A,~v)
print('== all'); R['all']=words(c,Y,V,A)
way=m['way']; one=lambda A,w=way:{w:A[w]}
print('== changes of the asking'); ch={}
for t in('mass-','mass+','size+','size-','atrest','fast','turning','slow','small','wide','strangers','oldsize','deep2','draw2','numean'):
    lt=t if t in('mass-','mass+','size+','size-','strangers','oldsize','deep2','draw2','numean') else 'main'
    B={way:(get('newton',way,t)['A'],get('lawc',way,lt)['A'])}; print(t,end=': '); ch[t]=words(c,Y,V,B,v)
other='thin' if way=='far' else 'far'; print('other way',end=': '); ch['other way']=words(c,Y,V,one(A,other),v)
lo=min(q['F0']-2*q['s0'] for q in[m,*ch.values()]); hi=max(q['F0']+2*q['s0'] for q in[m,*ch.values()]); print('RANGE of F: %.3f to %.3f; with twice the errors %.3f to %.3f'%(min(q['F0'] for q in[m,*ch.values()]),max(q['F0'] for q in[m,*ch.values()]),lo,hi)); w2='AS MUCH AS ASKED' if lo<=1<=hi else('LESS THAN ASKED' if hi<1 else 'MORE THAN ASKED')
print('== halves and other tests, 3 errors'); sp={}
med=lambda q:np.nanmedian(np.asarray(q)[v]); D,az,age,av,nn=c.distance_50.values,abs(c.z.values),c.logAge50.values,c.AV50.values,c.n.values
for t,g in dict(near=D<med(D),far=D>=med(D),low=az<med(az),high=az>=med(az),young=age<med(age),old=age>=med(age),clear=av<med(av),dusty=av>=med(av),few=nn<med(nn),many=nn>=med(nn)).items(): print(t,end=': '); sp[t]=words(c,Y,V,one(A),v&g,need=3.)
for t,mask in(('prob',(o.probability>=.5).values),('bright',bright(o))):
    c2,_,o2=subset(c,o,mask); Y2=shapes(o2); V2=V*np.sqrt(n/np.maximum(c2.n.values,1))[:,None]; print(t,end=': '); sp[t]=words(c2,Y2,V2,{way:(get('newton',way,t)['A'],get('lawc',way,t)['A'])},v)
print('log ratio of spreads',end=': '); sp['logratio']=words(c,Y,V,one(A),v,j=3)
print('weight r (their Q)',end=': '); sp['Q']=words(c,Y,V,one(A),v,j=2)
print('old made-up clusters',end=': '); sp['old library']=words(c,Y,V,{way:(get('oldn',way)['A'],A[way][1])},v)
print('other footing',end=': '); sp['alt footing']=words(c,Y,V,asked('main','lawa','main'),v)
N,L=A[way]; a,e,_=fit(Y[v,5],N[v,5],L[v,5],V[v,5]**2,False); ring="NEWTON'S TIDE" if a[0]-.5>3*e[0] else 'THE LAW' if .5-a[0]>3*e[0] else 'CANNOT TELL'; print('ring alone: F %.3f +- %.3f, seen %.4f+-%.4f N %.4f L %.4f'%(a[0],e[0],*mean(Y[v,5],V[v,5]**2),mean(N[v,5],V[v,5]**2,1)[0],mean(L[v,5],V[v,5]**2,1)[0]),ring); sp['ring']=dict(w1=ring)
fr=[t for t,q in{**ch,**sp}.items() if q['w1']!=m['w1']]
print('== how strong is the pull'); tab=[]
for f,t in((.7,'mass-'),(1,'main'),(1.4,'mass+'),(2,'pull2'),(4,'pull4'),(8,'pull8')): tab.append((f,*[mean(get('newton',w,t)['A'][v,0],V[v,0]**2,1)[0] for w in('far','thin')]))
tab=np.array(tab); print(tab.round(4)); y,ey=m['E'][0]
for j,w in((1,'far'),(2,'thin')): g=lambda q:np.exp(np.interp(-q,-tab[:,j],np.log(tab[:,0]))); print(w,'pull asked for %.2f (%.2f to %.2f with one error)'%(g(y),g(y+ey),g(y-ey)))
print('WORD 1:',m['w1']); print('WORD 2:',w2); print('WORD 3:',m['w3'],m['marks']); print('CONTROL T %.4f +- %.4f'%m['T']); print('FRAGILE:',bool(fr),fr)
pickle.dump(dict(R=R,ch=ch,sp=sp,Y=Y,V=V),open(EXT+'/read.pkl','wb'))
