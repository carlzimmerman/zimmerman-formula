"""WFI11 blind: shear sums round lenses and random points. argv: real | plant"""
from common import *
import ctypes,sys,time
from scipy.ndimage import uniform_filter
mode=sys.argv[1]; NR=20; T0=time.time()
S={n:np.load(f's_{n}.npy',mmap_mode='r') for n in ('ra','de','e1','e2','w','zb','tb')}; ST=np.load('s_start.npy'); C,R0,D0,NX,NY=.1,120.,-8.,1260,160
# mask: share of 0.02 degree pixels round a point (3 x 3) that hold a source, and a well filled 0.1 degree cell
c=.02; nx,ny=int(NX*C/c+.5),int(NY*C/c+.5)
try: M=np.load('mask.npy')
except FileNotFoundError:
    H=np.zeros(nx*ny,'i4')
    for a in range(0,len(S['ra']),2000000): H+=np.bincount(np.minimum(((S['de'][a:a+2000000]-D0)/c).astype('i8'),ny-1)*nx+((S['ra'][a:a+2000000]-R0)/c).astype('i8'),minlength=nx*ny).astype('i4')
    H=H.reshape(ny,nx); full=np.median(H[H>0]); fill=uniform_filter((H>0).astype('f4'),3); big=uniform_filter((H>.3*full).astype('f4'),9); M=(H>0)&(fill>.6)&(big>.5); np.save('mask.npy',M); print('median sources per pixel',full)
dec=D0+(np.arange(ny)+.5)*c; print('usable sky, square degrees',(M.sum(1)*np.cos(np.radians(dec))).sum()*c*c,flush=True)
inm=lambda r,d:(r>R0)&(r<R0+nx*c)&(d>D0)&(d<D0+ny*c)&M[np.clip(((d-D0)/c).astype(int),0,ny-1),np.clip(((r-R0)/c).astype(int),0,nx-1)]
h=np.load('sky_hosts.npz'); keep=np.zeros(len(h['z']),bool); cl=np.full(len(keep),-1)
for k,((a,b),(z1,z2)) in enumerate(zip(CLS,LZ)): t=(h['m']>=a)&(h['m']<b)&(h['z']>z1)&(h['z']<z2)&h['lone0']; keep|=t; cl[t]=k
keep&=inm(h['ra'],h['de']); i=np.flatnonzero(keep); ra,de,z=h['ra'][i],h['de'][i],h['z'][i]; cl=cl[i]; print('lenses',len(i),[int((cl==k).sum()) for k in range(3)],'lone',[int(((cl==k)&h['lone'][i]).sum()) for k in range(3)],flush=True)
q=np.quantile(ra,np.linspace(0,1,21)); a=np.clip(np.searchsorted(q,ra,side='right')-1,0,19); patch=np.zeros(len(ra),int); md=np.zeros(20)
for t in range(20): md[t]=np.median(de[a==t]); patch[a==t]=2*t+(de[a==t]>md[t])
L=ctypes.CDLL('./shear.so'); p=lambda x:x.ctypes.data_as(ctypes.c_void_p); l,d=ctypes.c_long,ctypes.c_double; NK=len(RING)-1
def run(ra,de,z,own,O,T=None,Ti=None,lT=None):
    o=np.lexsort((ra,((de-D0)/.4).astype(int))); ra,de,z,own=[np.ascontiguousarray(x[o]) for x in (ra,de,z,own)]; own=own.astype('i4'); D=DA(z); Ti=np.zeros(len(ra),'i4') if Ti is None else np.ascontiguousarray(Ti[o]).astype('i4')
    for s in range(0,len(ra),5000):
        L.loop(l(s),l(min(s+5000,len(ra))),p(ra),p(de),p(z),p(D),p(own),*[p(S[n]) for n in ('ra','de','e1','e2','w','zb','tb')],p(ST),l(NX),l(NY),d(R0),d(D0),d(C),p(RING),l(NK),None if T is None else p(T),l(0 if T is None else T.shape[1]),d(0 if lT is None else lT[0]),d(1 if lT is None else lT[1]-lT[0]),p(Ti),p(O))
if mode=='real':
    O=np.zeros((len(i),2,6,NK,5),'f4'); run(ra,de,z,np.arange(len(i)),O); np.save('O_lens.npy',O); del O; print('lenses done',time.time()-T0,flush=True)
    rng=np.random.default_rng(77); Or=np.zeros((len(i),2,6,NK,5),'f4')
    for n in range(NR):
        rr,dd=np.zeros(len(i)),np.zeros(len(i)); todo=np.arange(len(i))
        while len(todo):
            t=patch[todo]//2; x=q[t]+(q[t+1]-q[t])*rng.random(len(todo)); sd=np.degrees(np.arcsin(rng.uniform(np.sin(np.radians(-4)),np.sin(np.radians(4)),len(todo)))); g=inm(x,sd)&((sd>md[t])==(patch[todo]%2==1)); rr[todo[g]],dd[todo[g]]=x[g],sd[g]; todo=todo[~g]
        run(rr,dd,z,np.arange(len(i)),Or); print('random set',n,time.time()-T0,flush=True)
        if n in (1,4,9,19): np.save('O_rand.npy',Or)
    np.savez('lens.npz',i=i,cl=cl,patch=patch)
else:
    T=np.load('plant_T.npz'); O=np.zeros((len(i),2,6,NK,5),'f4'); run(ra,de,z,np.arange(len(i)),O,np.ascontiguousarray(T['T']),cl,T['lR']); np.save('O_plant.npy',O[:,:,:,:,[2,4]]); print('planted',time.time()-T0)
