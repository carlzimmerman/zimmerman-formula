"""end-to-end check of the light side on objects of known mass: eRASS1 clusters with their published M500, z 0.05 to 0.30, same loop, same bins, same factors"""
from common import *; import ctypes
from astropy.io import fits
d=fits.open('real_research/data/erass1cl_primary_v3.2.fits')[1].data; print([n for n in d.columns.names if 'M500' in n or 'Z' in n or 'R500' in n][:14])
ra,de,z,m=(np.array(d[k],'f8') for k in ('RA','DEC','BEST_Z','M500')); M=np.load('mask.npy'); g=(ra>120.5)&(ra<245)&(abs(de)<3.9); ok=np.zeros(len(ra),bool); ok[g]=M[((de[g]+8)/.02).astype(int),((ra[g]-120)/.02).astype(int)]
ok&=(z>.05)&(z<.30)&(m>0); ra,de,z,m=ra[ok],de[ok],z[ok],m[ok]*1e13; print('clusters',len(z),'median M500',np.median(m),'z',np.median(z))
S={n:np.load(f's_{n}.npy',mmap_mode='r') for n in ('ra','de','e1','e2','w','zb','tb')}; ST=np.load('s_start.npy'); L=ctypes.CDLL('./shear.so'); p=lambda x:x.ctypes.data_as(ctypes.c_void_p); l,D=ctypes.c_long,ctypes.c_double; NK=11; O=np.zeros((len(z),2,6,NK,5),'f4'); own=np.arange(len(z),dtype='i4'); dA=DA(z); a=[np.ascontiguousarray(x) for x in (ra,de,z,dA)]
L.loop(l(0),l(len(z)),*map(p,a),p(own),*[p(S[n]) for n in ('ra','de','e1','e2','w','zb','tb')],p(ST),l(1260),l(160),D(120.),D(-8.),D(.1),p(RING),l(NK),None,l(0),D(0),D(1),p(own*0),p(O))
import obs; Bc=4*np.pi*G/CC**2*dA[:,None]*obs.beta(z)*1e12*(obs.LOW[None]>=z[:,None]+.199); A=Bc[:,:,None]; n=(O[:,0,:,:,0]*A).sum(1); x=(O[:,0,:,:,1]*A).sum(1); dd=(O[:,0,:,:,2]*A*A*(1+obs.MB)[None,:,None]).sum(1)
# NFW with M500, c500 2.7
rc=2.775e11*.49*(OM*(1+z)**3+1-OM); r5=(3*m/(4*np.pi*500*rc))**(1/3); c5=2.7; rs=r5/c5; X=np.sqrt(.5*(RING[1:]**2+RING[:-1]**2))[None]/rs[:,None]
a_=np.where(X<1,np.arccosh(1/np.minimum(X,1-1e-9))/np.sqrt(np.maximum(1-X*X,1e-9)),np.arccos(1/np.maximum(X,1+1e-9))/np.sqrt(np.maximum(X*X-1,1e-9))); f=4*(np.log(X/2)+a_)/X**2-2/(X*X-1)*(1-a_); T=(m/(4*np.pi*rs**2*(np.log(1+c5)-c5/(1+c5))))[:,None]*f/1e12
w=dd; Ds=n.sum(0)/dd.sum(0); Ts=(dd*T).sum(0)/dd.sum(0); rng=np.random.default_rng(1); J=[]
for _ in range(400): c=np.bincount(rng.integers(0,len(z),len(z)),minlength=len(z))[:,None]; J.append(np.r_[(c*n).sum(0)/(c*dd).sum(0),((c*n)[:,5:].sum())/((c*dd*T)[:,5:].sum())])
J=np.array(J).std(0); np.set_printoptions(linewidth=180,suppress=True); print('rings',RING.round(2)); print('sky ',Ds.round(1)); print('err ',J[:11].round(1)); print('NFW ',Ts.round(1)); print('cross',(x.sum(0)/dd.sum(0)).round(1)); print('sky over NFW, 190 kpc to 1 Mpc:',round(n[:,5:].sum()/(dd*T)[:,5:].sum(),3),'+-',J[11].round(3))
