"""attempts to break the reading; written before it. usage: attack.py"""
from core import *
z=pickle.load(open(EXT+'/read.pkl','rb')); Y,V,m=z['Y'],z['V'],z['R']['main']; c,P=clusters(); v=c.vote.values; way=m['way']; g=lambda k,w=way,t='main':np.load(EXT+'/ask_%s_%s_%s.npz'%(k,w,t))['A']; N,L=g('newton'),g('lawc'); rng=np.random.default_rng(8)
o=pd.read_pickle(EXT+'/open.pkl'); s=pd.read_pickle(EXT+'/sealed.pkl'); o['x'],o['y']=s.x,s.y
print('1. Which way are the clusters long? angle from the disc direction, from E and T: %.1f degrees; expected 0'%(.5*np.degrees(np.arctan2(m['T'][0],m['E'][0][0]))))
# in the frame of the scanning and of the sky's equator: turn every cluster by its own angle
ag,dg=rad(192.859508),rad(27.128336); l,b=rad(c.l.values),rad(c.b.values); ln=rad(122.932); th=np.arctan2(np.cos(dg)*np.sin(ln-l),np.sin(dg)*np.cos(b)-np.cos(dg)*np.sin(b)*np.cos(ln-l))
e=Y[:,0]*np.cos(2*th)+Y[:,1]*np.sin(2*th); t=-Y[:,0]*np.sin(2*th)+Y[:,1]*np.cos(2*th); print('2. Same shapes laid along the sky equator (a fault of the instrument would show here): E %.4f +- %.4f, T %.4f +- %.4f'%(*mean(e[v],V[v,0]**2),*mean(t[v],V[v,0]**2)))
f=[]
for k in range(200):
    p=rng.permutation(np.flatnonzero(v)); w=1/(V[v,0]**2+.05**2); X=np.c_[N[p,0]-L[p,0],np.ones(v.sum())]; f.append(np.linalg.solve(X.T@(X*w[:,None]),X.T@(w*(Y[v,0]-L[p,0])))[0])
print('3. Asked shapes dealt out to the wrong clusters: F with the constant free %.3f, spread %.3f; the right ones %.3f'%(np.mean(f),np.std(f),m['F1']))
print('4. Dust and crowding near the disc: by height on the sky and dust')
for t,q in {'|b|<2':abs(c.b)<2,'2-5':(abs(c.b)>=2)&(abs(c.b)<5),'5-10':(abs(c.b)>=5)&(abs(c.b)<10),'|b|>10':abs(c.b)>=10,'dust<.7':c.AV50<.7,'dust>3':c.AV50>3,'nearer 2 kpc':c.distance_50<2000,'beyond 4 kpc':c.distance_50>4000}.items(): print('  ',t,end=': '); words(c,Y,V,{way:(N,L)},v&q.values,need=3.)
print('5. By place, spread, mass, age: seen against asked')
for nm,q in {'R':c.R,'spread':c.rh,'mass':c.MassJ,'age':c.logAge50,'stars':c.n,'squeeze':c.nu,'cos2f':c.c2f}.items():
    e=np.quantile(q[v],[0,.25,.5,.75,1]); r=[]
    for i in range(4): k=v&(q>=e[i]).values&(q<=e[i+1]).values; r.append('%.3f+-%.3f/%.3f'%(*mean(Y[k,0],V[k,0]**2),mean(N[k,0],V[k,0]**2,1)[0]))
    print('   %-8s seen/asked by quarters: '%nm,'  '.join(r))
print('6. Free wants: E = const + F(N-L) + a*dust + b*log distance + c*|b| + d*log stars')
w=1/(V[v,0]**2+.05**2); st=lambda q:((q-q.mean())/q.std()); X=np.c_[(N-L)[v,0],np.ones(v.sum()),st(c.AV50.values[v]),st(np.log(c.distance_50.values[v])),st(np.log(abs(c.b.values[v])+.5)),st(np.log(c.n.values[v]))]; y=(Y-L)[v,0]
S=lambda k:np.linalg.solve(X[k].T@(X[k]*w[k,None]),X[k].T@(w[k]*y[k])); n=v.sum(); a=S(np.arange(n)); e=np.std([S(rng.integers(0,n,n)) for _ in range(300)],0); print('   ',' '.join('%s %.3f+-%.3f'%q for q in zip(('F','const','dust','dist','height','stars'),a,e)))
print('7. Outward, ring by ring: mean cos 2a of all listed stars, each cluster equal'); o['c']=(o.x**2-o.y**2)/(o.r**2+1e-12); o['k']=np.digitize(o.r,[.15,.3,.45,.6,.8]); h=o[o.id.isin(c.id[v])].groupby(['k','id']).c.agg(['mean','size']); h=h[h['size']>=2]
for k in range(6): q=h.loc[k]; print('   ring %d: %.4f +- %.4f'%(k,*mean(q['mean'].values,.5/q['size'].values)))
print('8. Strangers by themselves: stars of least probability (under 0.3) against the rest, mean cos 2a beyond 0.3 of the radius')
for t,q in(('under .3',o.probability<.3),('.3 to .7',(o.probability>=.3)&(o.probability<.7)),('over .7',o.probability>=.7)): q=o[q&(o.r>.3)&o.id.isin(c.id[v])].groupby('id').c.agg(['mean','size']); print('   ',t,'%.4f +- %.4f'%mean(q['mean'].values,.5/q['size'].values),'stars',q['size'].sum())
