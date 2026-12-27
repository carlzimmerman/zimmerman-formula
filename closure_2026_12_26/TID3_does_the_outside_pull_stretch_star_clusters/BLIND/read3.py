"""THE READING of the hearts. Opens the places on the sky. usage: read3.py"""
import json; from chain import *; from ask_real import real
c,P=clusters(); o=pd.read_pickle(EXT+'/open.pkl'); s=pd.read_pickle(EXT+'/sealed.pkl'); assert (o.id.values==s.id.values).all(); o['x'],o['y']=s.x,s.y; le=json.load(open('liberr.json'))
def shapes(o):
    Y=np.full((len(c),len(ST)),np.nan); V=np.full((len(c),2),np.nan); d=o.groupby('id').indices; x,y=o.x.values,o.y.values
    for i,a in enumerate(c.id):
        if a in d and len(d[a])>=10: k=d[a]; X,Z=x[k],y[k]; Y[i]=measure3(X[None],Z[None])[0]; V[i]=noise(np.hypot(X-np.median(X),Z-np.median(Z)))
    return Y,V
get=lambda t,k:np.load(EXT3+'/ask_%s_%s.npz'%(t,k))['A'][:,:2]; sc=lambda k:(stretch(c.R.values,A0.get(k,A0['A']))/stretch(R0,A0.get(k,A0['A'])))[:,None]
N0=get('main','N'); P0,E0=get('P','N')-N0,get('E','N')-N0; le['Q']=le['A']; Y,V=shapes(o)
def run(name,Y=Y,V=V,N=N0,t='main',sets='ABC',sel=None,PP=P0,EE=E0,part=False,fs='KB'):
    R={k:fits(Y[:,:2],V,N,(get(t,k)-get(t,'N2'))*sc(k),PP,EE,sel) for k in sets}; w=word(R,le,(2.5,2.5) if part else(5,3),fs)
    print('%-22s'%name,' | '.join(k+': '+' '.join('%s %.2f+-%.2f(%.2f)'%(f,*R[k][f][:2],np.hypot(R[k][f][1],le[k][f])) for f in('KBHR' if not part or len(fs)>1 else fs)) for k in sets),'|',w[0],'|',w[1],flush=True); return R,w
print('clusters',len(c),'with a heart',np.isfinite(Y[:,0]).sum(),'stars in hearts',(o.r<.25).sum(),'; errors: from the clusters alone, in brackets with the made-up clusters counted')
R,w=run('MAIN')
for k in R: print('  ',k,'K: U, ring constant, strength step, thin share',np.round(R[k]['K'][2],3),'+-',np.round(R[k]['K'][3],3),'| B: U, ring, strength, thin, heart constant',np.round(R[k]['B'][2],3),'+-',np.round(R[k]['B'][3],3),'| A %.2f+-%.2f C %.2f+-%.2f'%(*R[k]['A'][:2],*R[k]['C'][:2]))
t=[mean3(Y[:,2],V[:,0]),mean3(Y[:,3],V[:,1])]; tilt=any(abs(a)>4*b for a,b in t); print('CONTROL sin 2a: heart %.4f+-%.4f ring %.4f+-%.4f'%(*t[0],*t[1]),'tilted' if tilt else 'passes')
D={k:(get('main',k)-get('main','N2'))*sc(k) for k in 'ABC'}
print('hearts and rings against the direction of view (cos 2f from -1, end on, to 1, side on): seen, Newton, MOND A, B')
for a,b in((-1,-.8),(-.8,-.3),(-.3,.3),(.3,.8),(.8,1.01)):
    q=(c.c2f>=a).values&(c.c2f<b).values; print('  %5.1f to %4.1f n %4d'%(a,b,q.sum()),' | '.join('%s %.4f+-%.4f N %.4f A %.4f B %.4f'%(nm,*mean3(Y[q,j],V[q,j]),mean3(N0[q,j],V[q,j])[0],mean3((N0+D['A'])[q,j],V[q,j])[0],mean3((N0+D['B'])[q,j],V[q,j])[0]) for j,nm in((0,'heart'),(1,'ring'))))
print('all: '+' | '.join('%s %.4f+-%.4f N %.4f A %.4f B %.4f C %.4f'%(nm,*mean3(Y[:,j],V[:,j]),mean3(N0[:,j],V[:,j])[0],*[mean3((N0+D[k])[:,j],V[:,j])[0] for k in 'ABC']) for j,nm in((0,'heart'),(1,'ring'))))
print('== FRAGILE list'); F={}
F['QUMOND']=run('QUMOND',sets='Q')[1]
for t in('mass-','mass+','strangers'): F[t]=run(t,N=get(t,'N'),t=t)[1]
F['thin']=run('thin edge lost',N=get('E','N'),t='thin',EE=-E0)[1]
F['rest']=run('Newton born at rest',N=get('rest','N'))[1]; F['fast']=run('Newton born fast',N=get('fast','N'))[1]
med=lambda q:q>=np.median(q); D_=med(c.distance_50.values); age=c.logAge50.values>np.log10(3e8); mn=med(c.n.values); own=4.30091e-3*c.MassJ.values/c.rJpc.values**2/(c.rh.values*1.0)**2*.5*1e3; gx=229.**2/c.R.values; vt=c.vote.values
print('own pull over outside pull at the half-star radius: quartiles',np.percentile(own/gx,[25,50,75]).round(3))
for nm,q in {'the 1,700 of TID2':vt,'the 664':~vt,'over 300 Myr':age,'under 300 Myr':~age,'nearer':~D_,'farther':D_,'few stars':~mn,'many stars':mn,'own pull under 0.1':own/gx<.1}.items(): F[nm]=run(nm,sel=q,part=True,fs='K')[1]
Y2,V2=shapes(o[o.probability>=.5]); Np=get('prob','N'); F['prob']=run('probability 0.5',Y=Y2,V=V2,N=Np,t='prob',PP=get('probP','N')-Np,EE=get('probE','N')-Np)[1]
F['heart only']=run('heart only',part=True,fs='H')[1]; F['ring only']=run('ring only',part=True,fs='R')[1]; F['guard only']=run('B only',part=True,fs='B')[1]
W=('CANNOT TELL (tilted)','-') if tilt else w; print('WORD 1:',W[0]); print('WORD 2:',W[1]); print('FRAGILE:',[k for k,v in F.items() if v[0]!=w[0]])
pickle.dump(dict(Y=Y,V=V,R=R),open(EXT3+'/read3.pkl','wb'))
