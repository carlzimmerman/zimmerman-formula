from ana import *; import warnings; warnings.filterwarnings('ignore'); from scipy.stats import chi2
bl=~red; k0='9.3603e-11'; w1=match(red,bl); w2=match(red&~rm,bl&~rm); c2=dict(red=red&~rm,blue=bl&~rm); c1=dict(red=red,blue=bl)
# matmul warning check
h=np.random.random((40,260)); t=np.array([np.interp(np.linspace(10.9,11.3,260)+n,LM,RING[k0][:,0]) for n in NG]); print('matmul vs einsum max rel diff',np.abs(h@t.T/np.einsum('ij,kj->ik',h,t)-1).max(),'nan',np.isnan(h@t.T).any())
print('--- cross shear'); 
for nm,c,w in (('all',c1,w1),('cleaned',c2,w2)):
    for q in c: s=St(c[q],w,cross=True); x=s.d@np.linalg.inv(s.C)@s.d*HF; print(nm,q,'DS_x',s.d.round(3),'+-',s.e.round(3),'chi2 %.2f p %.3f'%(x,chi2.sf(x,3)))
print('--- star masses +-0.15 dex (same lenses, model masses shifted)')
for dl in (-.15,.15):
    pair(red,bl,f'all dlogM={dl:+.2f}',ks=(k0,),dlm=dl); _,a=pair(red&~rm,bl&~rm,f'cleaned dlogM={dl:+.2f}',ks=(k0,),dlm=dl)
    _,b=pair(red,bl,'',show=False,ks=(k0,),dlm=dl); print('  change 1->2 %.3f +- %.3f'%(a['d',k0][0]-b['d',k0][0],jk(a['d',k0][2]-b['d',k0][2])))
print('--- variations')
def short(nm,s1,s2,**kw):
    r=[]
    for s in (s1,s2): _,x=pair(red&s,bl&s,'',show=False,ks=(k0,),**{a:(b(s) if callable(b) else b) for a,b in kw.items()}); r.append(x)
    print(f'{nm:34s} all: red %.3f+-%.3f blue %.3f+-%.3f d %.3f+-%.3f | cleaned: red %.3f+-%.3f blue %.3f+-%.3f d %.3f+-%.3f | change %.3f+-%.3f'%(*r[0]['red',k0][:2],*r[0]['blue',k0][:2],*r[0]['d',k0][:2],*r[1]['red',k0][:2],*r[1]['blue',k0][:2],*r[1]['d',k0][:2],r[1]['d',k0][0]-r[0]['d',k0][0],jk(r[1]['d',k0][2]-r[0]['d',k0][2])),flush=True)
al=np.ones(len(red),bool); zb=np.floor((l['z']-.1)/.025).astype(int)
short('base',al,~rm); short('no boost',al,~rm,boost=False); short('no random subtraction',al,~rm,rsub=False)
short('match mass and redshift (0.025)',al,~rm,w=lambda s: match(red&s,bl&s,extra=zb)); short('no mass matching',al,~rm,w=lambda s: np.ones(len(red)))
short('MASS_MED given',~l['blank'],~rm&~l['blank']); short('MASS_MED blank',l['blank'],~rm&l['blank'])
short('north',l['dec']>-10,~rm&(l['dec']>-10)); short('south',l['dec']<-10,~rm&(l['dec']<-10))
short('z<0.35',l['z']<.35,~rm&(l['z']<.35)); short('z>0.35',l['z']>=.35,~rm&(l['z']>=.35))
for nm,f in (('only a removed',F['a']),('only b removed',F['b']),('only c removed',F['c'])): short(nm,al,~f)
short('lenses with zspec (b testable)',F['has'],~rm&F['has'])
# removed red lenses by themselves
s=St(red&rm,np.ones(len(red))); A=s.A(k0); N=s.N(k0); print('removed red lenses alone n=%d A=%.3f +- %.3f N=%.2f [%s,%s]'%(s.n,A[0],A[1],*N[:3])); s=St(bl&rm,np.ones(len(red))); A=s.A(k0); N=s.N(k0); print('removed blue lenses alone n=%d A=%.3f +- %.3f N=%.2f [%s,%s]'%(s.n,A[0],A[1],*N[:3]))
for th in (3,5,7,10): short(f'crowding cut {th} only',al,~(nb>=th))
