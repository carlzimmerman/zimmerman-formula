"""attempts to break the reading; written before it"""
import json; from chain import *
z=pickle.load(open(EXT3+'/read3.pkl','rb')); Y,V=z['Y'],z['V']; c,P=clusters(); le=json.load(open('liberr.json')); get=lambda t,k:np.load(EXT3+'/ask_%s_%s.npz'%(t,k))['A'][:,:2]; N=get('main','N'); PP,EE=get('P','N')-N,get('E','N')-N; sc=lambda k:(stretch(c.R.values,A0[k])/stretch(R0,A0[k]))[:,None]; D={k:(get('main',k)-get('main','N2'))*sc(k) for k in 'ABC'}; rng=np.random.default_rng(5)
def show(nm,Y=Y,V=V,N=N,D=D,PP=PP,EE=EE,sel=None,sets='ABC'): print('%-34s'%nm,' | '.join(k+': '+' '.join('%s %.2f+-%.2f'%(f,*q[f][:2]) for f in 'KBHR') for k in sets for q in [fits(Y[:,:2],V,N,D[k],PP,EE,sel,B=60)]),flush=True)
show('as read')
print('1. hearts turned by 45 degrees (sin 2a in the place of cos 2a): MOND steps must find nothing beyond the constant'); show('   turned',Y=Y[:,2:4]+N)
p=rng.permutation(len(c)); print('2. asked shapes of MOND dealt out to other clusters'); show('   dealt',D={k:D[k][p] for k in D})
print('3. a stretch along the disc of the same size in every heart is added by hand (0.02), then taken away: how far does K go, how far B'); a=Y.copy(); a[:,0]+=.02; show('   +0.02',Y=a); a=Y.copy(); a[:,0]-=.02; show('   -0.02',Y=a)
print('4. side on, half, end on'); 
for nm,q in(('side on',c.c2f>.5),('between',abs(c.c2f)<=.5),('end on',c.c2f<-.5)): show('   '+nm,sel=q.values)
print('5. by the spread and by the stars in the heart')
for a,b in((0,.145),(.145,.217),(.217,.31),(.31,1)): show('   spread %.2f to %.2f'%(a,b),sel=((c.rh>=a)&(c.rh<b)).values)
nh=.5/V[:,0]; show('   hearts of 10 stars or more',sel=nh>=10); show('   hearts under 10 stars',sel=nh<10)
print('6. dust and crowding'); show('   dust under the middle',sel=(c.AV50<c.AV50.median()).values); show('   dust over the middle',sel=(c.AV50>=c.AV50.median()).values); show('   3 degrees or more from the plane',sel=(abs(c.b)>=3).values)
print('7. another heart: all its stars alike (mean cos 2a)'); q=np.load(EXT3+'/ask_main_N.npz')['A']; h=lambda k:np.load(EXT3+'/ask_main_%s.npz'%k)['A'][:,[4,1]]; n1=h('N'); show('   plain',Y=Y[:,[4,1]],N=n1,D={k:(h(k)-h('N2'))*sc(k) for k in 'ABC'},PP=np.load(EXT3+'/ask_P_N.npz')['A'][:,[4,1]]-n1,EE=np.load(EXT3+'/ask_E_N.npz')['A'][:,[4,1]]-n1)
print('8. without the helpers (strength, thin edge)'); O=np.zeros_like(PP)+rng.normal(size=PP.shape)*1e-3; show('   strength only',EE=O); show('   thin edge only',PP=O)
print('9. the asked step not scaled with the distance from the centre of the Galaxy'); show('   unscaled',D={k:D[k]/sc(k) for k in D})
print('10. only the Newton clusters of TID2, or only the new ones, in halves by lot (from the splits)')
for s in(1,2,3):
    for i in(0,1): show('   split %d half %d'%(s,i),N=get('s%d%d'%(s,i),'N'),D={k:(get('s%d%d'%(s,i),k)-get('s%d%d'%(s,i),'N2'))*sc(k) for k in 'ABC'})
