"""(e, light) the same code on KiDS with WGH1's pairs: units and signs only; no random points, no extra-source step"""
from alpha import *
a=np.load(X+'fsk1/legacy_north.npy',mmap_mode='r'); z=np.array(a[5]); k=(z>.1)&(z<2); b=np.minimum(((z[k]-.1)/.05).astype(int),29); zc=np.bincount(b,z[k])/np.maximum(np.bincount(b),1)
sky=Sky(*[np.array(a[i])[k] for i in range(5)],b); P=np.load(X+'wgh1/pairs.npz')
for sg in (1.,-1.):
    n=0;d=0
    for g in GN[:]:
        g=dict(near='near',middle='mid',far='far')[g]; Z=P[g+'_z']; zz=np.repeat(Z,2); s=np.array([K*dang(zz)*np.clip(1-Dc(zz)/Dc(max(t,.01)),0,None)*(t>zz+.2) for t in zc]).T
        A=sky.sums(P[g+'_ra'].ravel(),P[g+'_de'].ravel(),zz,sg=sg); de=((s**2)[:,:,None]*A[...,1]).sum((0,1)); x=[(s[:,:,None]*A[...,i]).sum(1) for i in (2,3)]
        T=tmodel(0,P[g+'_R'],np.log10(10**P[g+'_l1']+10**P[g+'_l2'])); v=(x[1]**2).sum(0)/de**2; w=(T/v)[:11]; n=n+np.array([(w*(t.sum(0)/de)[:11]).sum() for t in x]); d+=(w*T[:11]).sum()
    print('KiDS, sign %+d: tangential %.3f cross %.3f error %.3f'%(sg,*(n/d),d**-.5))
