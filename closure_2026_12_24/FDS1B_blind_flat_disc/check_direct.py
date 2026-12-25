"""FDS1B checks that do not use the grid solver: ring sums (elliptic integrals) for the ordinary matter and for the
cold bits of a last snapshot, and the round references put through the fit. Use: check_direct.py matter ref snap"""
import sys, numpy as np
from scipy.special import ellipk, ellipe
from fit import fit
G=4.49852e-6; KMS=1.022712
def ring(R,z,Rs,zs,ms):
    """pull (inward, down) at (R,z) of rings of radius Rs at heights zs"""
    d=z-zs; p=(R+Rs)**2+d*d; q=(R-Rs)**2+d*d; k=4*R*Rs/p; K=ellipk(k); E=ellipe(k); s=np.sqrt(p)
    gz=2*G*ms/np.pi*d*E/(q*s)
    gR=G*ms/(np.pi*R*s)*(K-(Rs*Rs-R*R+d*d)/q*E)
    return gR.sum(),gz.sum()
m=np.loadtxt(sys.argv[1]); ref=np.loadtxt(sys.argv[2])
print('ordinary matter: grid pull, ring-sum pull, ratio')
for k,(R,z) in enumerate(ref[:,:2]):
    h=z if z else 0.25  # in the plane the nearest table ring would rule the sum, so it is taken a little above
    a=ring(R,h,m[:,0],m[:,1],m[:,2]/2); b=ring(R,h,m[:,0],-m[:,1],m[:,2]/2)
    v=(a[1]+b[1]) if k<11 else (a[0]+b[0]); print('%6.3f %4.1f %10.2f %10.2f %.4f'%(R,z,ref[k,2],v,ref[k,2]/v))
print('fit of the two references: flat s,a =',np.round(fit(ref[:,3],ref)[:2],6),' round s,a =',np.round(fit(ref[:,4],ref)[:2],6))
tot=np.zeros(14); nf=0
for f in sys.argv[3:]:
    x=np.fromfile(f,dtype='f4').reshape(-1,8).astype(float); mb=x[0,7]; r=np.hypot(x[:,0],x[:,1]); out=[]
    for k,(R,z) in enumerate(ref[:,:2]):
        g=np.zeros(2); w=0
        for dR in np.array([-1,-.5,0,.5,1])*(.3 if k<12 else .7 if k==12 else 2.2):
            for dz in ((-.2,-.1,0,.1,.2) if k<11 else (.1,.3)):
                g+=np.array(ring(R+dR,z+dz,x[:,0],x[:,1],np.full(len(x),mb/2)))+np.array(ring(R+dR,z+dz,x[:,0],-x[:,1],np.full(len(x),mb/2))); w+=1
        out.append((g[1] if k<11 else g[0])/w)
    out=np.array(out); tot+=out; nf+=1; s=fit(out,ref); print(f.split('/')[-1],'ring sums over the bits: s %.3f a %.3f'%s[:2],' cold mass inside 8, 20, 50, 100, 200 kpc:',' '.join('%.3e'%(mb*(r<q).sum()) for q in (8,20,50,100,200)))
if nf: s=fit(tot/nf,ref); print('mean of the %d moments: s %.3f a %.3f'%((nf,)+s[:2])); print('cold pull over flat reference at the 14 places:',np.round(tot/nf/ref[:,3],3))
