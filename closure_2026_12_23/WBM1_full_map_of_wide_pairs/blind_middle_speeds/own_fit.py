import sys,warnings; warnings.filterwarnings('ignore'); from lib import *
f=sys.argv[1]; a0=A0[f]; z=dict(np.load('own_pairs.npz')); n=len(z['w'])
L=np.load(B+'stars_near.npz')
def P(off=-.06,mass='b',ms=True,um=2.2,sm=.12):
    zz=dict(z,parallax_offset1=np.full(n,off),parallax_offset2=np.full(n,off)); p=prep(zz,mass=mass,ms=ms); p['w']=z['w']; p['bpw']=z['w']
    h=np.isfinite(p['drv']); rv=~h|(np.abs(np.nan_to_num(p['drv']))<np.maximum(3*np.nan_to_num(p['srv']),3*p['vc']))
    q=p['ok']&(1e3/p['P1']<250)&(p['s']>2e3)&(p['s']<3e4)&(p['su']<sm)&(p['u']<um)&rv
    return cut(p,q)
def run(tag,p,um=2.2,u=None,**kw):
    r=default_rng(11); R=cut(p,p['w']>0); mod=model(R,a0,r,speedcut=False,ucut=um,ncopy=40,**kw); o=measure(p,a0,mod,r,u=u,w=p['w']); show(f'own {f} {tag}',o); return mod,o
p=P(); R=cut(p,p['w']>0); Cn=cut(p,p['w']<0); b=binof(p,a0)
print('pairs',(p['w']>0).sum(),'chance',(p['w']<0).sum()/8,'chance by bin',np.round([(p['w'][b==i]<0).sum()/8 for i in range(8)],1))
ids=set(np.round(L['ra1'],7)); print('of them in listed near sample',sum(x in ids for x in np.round(np.asarray(R['P1']*0),7)) if False else '')
mod,o=run('MAIN',p); print('   N',o['n'],'\n   median u',np.round(o['med'],3),'\n   err     ',np.round(o['sg'],3),'\n   Newton  ',np.round(mod[3],3),'\n   ratio   ',np.round(o['med']/mod[3],3),flush=True)
r=default_rng(8)   # known answer
for g in (1.,1.2):
    I,U,W=mock(R,r,ncopy=20,a0=a0,gammas=(g,),speedcut=False,ucut=2.2); m=len(R['s']); G=[]
    for t in range(20):
        s=slice(t*m,(t+1)*m); mm,S,_=boot(R,a0,r,30,U[0][s],(W[0][s]>0)*1.); G.append(fit(mm,np.nanstd(S,0),mod)[0])
    print(f'   known answer {g}: {np.mean(G):.3f} scatter {np.std(G):.3f}',flush=True)
q=cut(p,p['w']>0); run('chance pairs not subtracted',q)
run('u<1.6',P(um=1.6),um=1.6); run('u<3',P(um=3.),um=3.)
run('no offset',P(off=0.)); run('own masses',P(mass='a')); run('no MS cut',P(ms=False))
run('corrected for geometry',p,u=p['uc'],corr=True); run('flat e',p,ecc='flat')
run('no geometric terms in mocks',p,geom=False)
run('nearer 150 pc',cut(p,p['p0']>1/.150)); run('150-250 pc',cut(p,p['p0']<=1/.150))
run('G<15.5 both',cut(p,(p['G1']<15.5)&(p['G2']<15.5)))
run('both RVs',cut(p,np.isfinite(p['drv'])))
run('hidden .30 in mocks',p,f3=.3)
hs=np.hypot(R['u']*0,0)
print('tail of u: share 1.5-2.2 real',np.mean(R['u']>1.5))
