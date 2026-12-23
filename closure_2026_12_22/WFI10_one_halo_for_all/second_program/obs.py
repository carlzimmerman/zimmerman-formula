from common import *
from astropy.io import fits
NZF='~/new_physics/_external_data/kl1_kids_legacy_2026_11_10/KiDS_Legacy_cosmic_shear_data_release/data/KiDS_Legacy_xipm.fits'
_d=fits.open(NZF)['NZ_SOURCE'].data; ZM=np.array(_d['Z_MID'],float); NZ=[np.array(_d[f'BIN{b}'],float) for b in range(1,7)]
MB=np.array([-.023,-.016,-.011,.020,.030,.045]); LOW=np.array([.1,.42,.58,.71,.90,1.14]); NPAT=40; NR=20
def beta(z):
    zg=np.linspace(.02,.32,61); cm=chi(ZM); T=np.array([[np.sum(n*np.clip(1-chi(a)/cm,0,None))/np.sum(n) for n in NZ] for a in zg]); return np.array([np.interp(z,zg,T[:,b]) for b in range(6)]).T
HO=dict(np.load('sky_hosts.npz')); LN=dict(np.load('lens.npz')); li=LN['i']; cl=LN['cl']; pat=LN['patch']; LZ_={k:HO[k][li] for k in HO}
B=4*np.pi*G/CC**2*DA(LZ_['z'])[:,None]*beta(LZ_['z'])*1e12          # 1/Sigma_crit in pc2/Msun, per lens and bin
def binsel(kind):
    z=LZ_['z'][:,None]; b=np.arange(1,7)[None]
    if kind=='main': return (LOW[None]>=z+.199),0
    if kind=='36': return np.repeat(b>=3,len(z),0),0
    if kind=='46': return np.repeat(b>=4,len(z),0),0
    if kind=='zb': return np.ones((len(z),6),bool),1
def sums(O,kind='main',shear=True):
    """per lens, 11 rings: sum w et B, sum w ex B, sum w B2 (1+m), counts, sum w B2"""
    s,c=binsel(kind); A=np.where(s,B,0)[:,:,None]; x=O[:,c]
    out=[(x[:,:,:,0]*A).sum(1),(x[:,:,:,1]*A).sum(1),(x[:,:,:,2]*A*A*(1+MB)[None,:,None]).sum(1),(x[:,:,:,3]*s[:,:,None]).sum(1),(x[:,:,:,2]*A*A).sum(1)]
    return np.array(out,dtype='f8')                       # [5, nlens, 11]
def fit(D,S,v,r=slice(0,7)): return (D[...,r]*S[r]/v[r]).sum(-1)/(S[r]**2/v[r]).sum()
def prof(L,R,w,comp=0): return (w[...,None]*L[comp]).sum(-2)/(w[...,None]*L[2]).sum(-2)-(w[...,None]*R[comp]).sum(-2)/(w[...,None]*R[2]).sum(-2)
class Light:
    """profile with leave-one-patch-out and bootstrap copies for a set of lenses"""
    def __init__(s,L,R,k,w=None,nb=300,seed=3):
        w=np.ones(k.sum()) if w is None else w[k]; p=pat[k]; s.k=k; s.w=w; L=L[:,k]; R=R[:,k]; I=lambda X:np.array([[np.bincount(p,w*X[c][:,r],NPAT) for r in range(11)] for c in range(5)])   # [5,11,NPAT]
        PL,PR=I(L),I(R); tL,tR=PL.sum(2),PR.sum(2); D=lambda a,b,c:a[c]/a[2]-b[c]/b[2]
        s.D=D(tL,tR,0); s.X=D(tL,tR,1); s.Rt=tR[0]/tR[2]; s.Rx=tR[1]/tR[2]; s.boost=tL[4]/tR[4]*NR; s.den=tL[4]
        jl=tL[:,:,None]-PL; jr=tR[:,:,None]-PR; s.JD=D(jl,jr,0).T; s.JX=D(jl,jr,1).T; s.Jb=(jl[4]/jr[4]*NR).T; s.JR=(jr[0]/jr[2]).T; s.JRx=(jr[1]/jr[2]).T
        rng=np.random.default_rng(seed); n=len(w); s.BD=np.zeros((nb,11)); s.BX=np.zeros((nb,11))
        for b in range(nb):
            c=np.bincount(rng.integers(0,n,n),minlength=n)*w; d=(c[:,None]*L[2]).sum(0); s.BD[b]=(c[:,None]*L[0]).sum(0)/d; s.BX[b]=(c[:,None]*L[1]).sum(0)/d
        jk=lambda J:np.sqrt((NPAT-1)*((J-J.mean(0))**2).mean(0)); s.eJ,s.eX=jk(s.JD),jk(s.JX); s.eB,s.eBX=s.BD.std(0),s.BX.std(0)
        q=1/s.den; s.v=q*np.mean(s.eX[:7]**2/q[:7])        # weights: source weights scaled by the cross shear
    def amp(s,S,r=slice(0,7)):
        a=fit(s.D,S,s.v,r); J=fit(s.JD,S,s.v,r); Bt=fit(s.BD,S,s.v,r); return a,max(np.sqrt((NPAT-1)*((J-J.mean())**2).mean()),Bt.std()),J,Bt
    def lw(s,L): return (s.w[:,None]*L[4][s.k][:,:7]).sum(1)
