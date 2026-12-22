"""per lens member sums. saves; prints no tangential numbers of the pairs"""
import numpy as np,sys,time
from scipy.spatial import cKDTree
from pairs import R,Dc,c
edges=np.geomspace(60,630,12);t0=time.time()
G4=4*np.pi*4.30091e-6/c**2   # kpc/Msun *4piG/c^2
def load(zmin):
    s=np.load(R+'fsk1/legacy_north.npy',mmap_mode='r');k=np.where((s[4]>0)&(s[5]>zmin))[0];s=np.array(s[:6,k]);return s
s=load(.22);cd=np.cos(np.radians(s[1]))
T=cKDTree(np.c_[s[0]*1.0,s[1]],balanced_tree=False,compact_nodes=False);print('sources',s.shape[1],'tree',time.time()-t0,flush=True)
chi=Dc(s[5])*1e3   # kpc comoving
def measure(ra,de,zl,dz=.2,chunk=2000):
    """returns arrays (n,11): A=sum w Sc^-1 et, X=same cross, W=sum w Sc^-2, V=sum (w Sc^-1 ex)^2, N, and Rw = sum W*R"""
    out=np.zeros((6,len(ra),11));Dl=Dc(zl)*1e3/(1+zl)
    for a in range(0,len(ra),chunk):
        e=slice(a,a+chunk);th=np.degrees(630/Dl[e])
        nb=T.query_ball_point(np.c_[ra[e],de[e]],th*1.004,workers=3)   # |dRA|cos<=..., equator: cos>0.997
        n=np.array([len(q) for q in nb]);l=np.repeat(np.arange(len(n)),n)+a;j=np.concatenate([np.array(q,int) for q in nb]).astype(int)
        k=s[5][j]>zl[l]+dz;l,j=l[k],j[k]
        x=np.radians(s[0][j]-ra[l])*cd[j];y=np.radians(s[1][j]-de[l]);r=np.hypot(x,y)*Dl[l]
        b=np.searchsorted(edges,r,'right')-1;k=(b>=0)&(b<11);l,j,x,y,r,b=[q[k] for q in (l,j,x,y,r,b)]
        c2=(x*x-y*y)/(x*x+y*y);s2=2*x*y/(x*x+y*y)
        et=-(s[2][j]*c2-s[3][j]*s2);ex=s[2][j]*s2+s[3][j]*c2
        chl=Dl[l]*(1+zl[l]);iS=G4*Dl[l]*(chi[j]-chl)/chi[j]*1e6  # Sc^-1 in pc^2/Msun: Dl*Dls/Ds
        w=s[4][j];f=l*11+b;N=len(ra)*11
        for q,v in enumerate((w*iS*et,w*iS*ex,w*iS*iS,(w*iS*ex)**2,np.ones(len(l)),w*iS*iS*r)): out[q]+=np.bincount(f,v,N).reshape(-1,11)
    return out
if __name__=='__main__':
    rng=np.random.default_rng(11)
    z=np.load(R+'fsk1/sky.npz');U=np.unpackbits(z['U'])[:12500*1400].reshape(12500,1400).astype(bool)&np.repeat(np.repeat(z['FRESH']|z['OLD'],10,0),10,1)
    ix,iy=np.where(U);pr=np.cos(np.radians(-7+.01*(iy+.5)));pr/=pr.max()
    def rnd(n):
        o=rng.integers(0,len(ix),int(n*1.2)+50);o=o[rng.random(len(o))<pr[o]][:n];return 120+.01*(ix[o]+rng.random(n)),-7+.01*(iy[o]+rng.random(n))
    C=np.load('ctrl.npz');C={k:C[k] for k in C}
    o=measure(C['ra'],C['de'],C['z']);np.save('s_ctrl.npy',o)
    print('CONTROL tangential',(o[0].sum(0)/o[2].sum(0)).round(1));print('CONTROL cross',(o[1].sum(0)/o[2].sum(0)).round(1));print('err',(np.sqrt(o[3].sum(0))/o[2].sum(0)).round(1),time.time()-t0,flush=True)
    p=np.load('pairs.npz');ra=np.r_[p['raA'],p['raB']];de=np.r_[p['deA'],p['deB']];zz=np.r_[p['z'],p['z']]
    np.save('s_pairs.npy',measure(ra,de,zz));np.save('s_pairs3.npy',measure(ra,de,zz,.3));print('pairs done',time.time()-t0,flush=True)
    # randoms: patches = 20 equal-area RA strips
    q=rnd(400000)[0];pe=np.quantile(q,np.linspace(0,1,21));pe[0]-=1;pe[-1]+=1;np.save('patch_edges.npy',pe)
    pat=np.searchsorted(pe,ra)-1;nr=np.where(zz<.13,20,10)
    RA,DE=rnd(2000000);PT=np.searchsorted(pe,RA)-1;bin_=[np.where(PT==i)[0] for i in range(20)];use=np.zeros(20,int)
    own=np.repeat(np.arange(len(ra)),nr);ii=np.empty(len(own),int);po=pat[own]
    for i in range(20): k=np.where(po==i)[0];ii[k]=bin_[i][:len(k)]
    np.savez('rand.npz',ra=RA[ii],de=DE[ii],own=own)
    o=measure(RA[ii],DE[ii],zz[own],chunk=6000);np.save('s_rand.npy',o);print('rand done',len(own),time.time()-t0)
    kr=pat[np.r_[np.arange(len(p['raA'])),np.arange(len(p['raA']))]] ;np.save('patch.npy',kr)
    # mutate: independent random points in place of the pairs, 5 sets (own output)
    m=rng.permutation(np.setdiff1d(np.arange(len(RA)),ii))[:len(ra)*5];np.save('s_MUTATE.npy',measure(RA[m],DE[m],np.tile(zz,5),chunk=6000));print('mutate done',time.time()-t0)
