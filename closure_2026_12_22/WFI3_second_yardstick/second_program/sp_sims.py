"""WFI3 second program: tables of the two simulations and the light-halo line."""
from sp_lib import *
import pickle
def share_fn(o): return lambda m: np.interp(m,o['bm'],o['bs'])
class Sim: pass
def load_um(C):
    d=np.load(C+'/um.npz'); s=Sim(); s.name='UM'; s.a=.842842; s.L=250/.678; s.H=67.8*np.sqrt(.307/s.a**3+.693); s.V=s.L**3
    s.pos=d['pos'].astype(float)/.678; s.vel=d['vel'].astype(float); s.m=np.log10(d['osm']); s.cen=d['upid']==-1; s.id=d['id']; s.up=d['upid']
    s.halo=np.log10(d['mp'].astype(float)/.678); s.ssfr=np.log10(np.maximum(d['osfr'],1e-8))-s.m; s.m200=d['m'].astype(float)/.678; s.r=d['r'].astype(float)/.678; s.true=d['sm']; return s
def load_simba(C,mass='ms',nolight='red'):
    d=np.load(C+'/simba.npz'); s=Sim(); s.name='Simba'; s.a=.8389059983807089; s.L=147.05882352941175; s.H=68*1.0991531410780315; s.V=s.L**3
    s.pos=d['pos']/1000; s.vel=d['vel']; s.m=np.log10(np.maximum(d[mass],1e6)); s.cen=d['cen']; s.ph=d['ph']; s.m200=d['m200'][d['ph']]; s.r=d['r200'][d['ph']]
    gr=d['g']-d['r']; no=d['g']>90; s.nolight=no; gr=gr.copy()
    if nolight=='red': gr[no]=9.
    s.gr=gr; s.age=d['age']; q=np.log10(np.maximum(d['sfr'],1e-7))-s.m
    s.ssfr=np.where(d['sfr']>0,q,-30)-1e-3*np.minimum(gr,9.)      # highest star formation per star mass, ties by colour
    s.halo=np.log10(np.maximum(s.m200,1e9)); s.ms=d['ms']; s.sfr=d['sfr']; s.nstar=d['nstar']; return s
def build(s,sky,nkeep=1,seed=5,depth=2.,frac=.804,hostok=None,iso=.15,depth_iso=False,comp_shift=0.,mfix=None):
    """list of three samples: dict with hosts (galaxy index, mass), pairs with depth."""
    out=[]
    for (n,z0,z1,mc) in SAMPLES:
        o=sky[n]; m=massmap(s.m,s.V,(o['grid'],o['n'])) if mfix is None else mfix[n]
        rng=np.random.default_rng(seed); g=[];pi=[];R=[];dv=[];dz=[];cj=[];los_=[];N=0
        for k in range(nkeep):
            for los in range(3):
                kp=rng.random(len(m))<frac
                h,a,j,r,v,d=sim_pairs(s.pos,s.vel,s.L,s.a,s.H,m,mc+comp_shift,los,kp,rng,hostok=hostok,iso=iso,depth_iso=depth_iso)
                g.append(h);pi.append(a+N);R.append(r);dv.append(v);dz.append(d);cj.append(j);los_.append(np.full(len(h),los));N+=len(h)
        f=np.concatenate; out.append(dict(m=m,g=f(g),pi=f(pi),R=f(R),dv=f(dv),dz=f(dz),cj=f(cj),los=f(los_)))
    return out
def tab_of(b,bluegal,depth=None,rin=150.,sel=None):
    k=np.ones(len(b['pi']),bool) if depth is None else abs(b['dz'])<depth
    if sel is not None: k&=sel
    return make_tab(b['m'][b['g']],bluegal[b['g']],b['pi'][k],b['R'][k],b['dv'][k],np.ones(k.sum()),gid=b['g'],rin=rin)
STEPS=np.linspace(0,.9,6)
def link_labels(s,B,sky,rng,m_,score=None):
    """one draw of colours for every sample: blue = light halo at fixed star mass, strength m_."""
    L=[]
    for (n,*_),b in zip(SAMPLES,B):
        m=b['m']; use=np.where(m>10.2)[0]
        sc=-m_*score[n][use]+np.sqrt(1-m_*m_)*rng.normal(size=len(use)); bl=np.zeros(len(m),bool); bl[use]=top_share(sc,m[use],share_fn(sky[n])); L.append(bl)
    return L
def halo_score(s,B,rng):
    H={}
    for (n,*_),b in zip(SAMPLES,B):
        m=b['m']; use=np.where(m>10.2)[0]; x=np.zeros(len(m)); x[use]=ranknorm(s.halo[use],m[use],rng); H[n]=x
    return H
def line_points(s,B,sky,depths=(None,2.),nd=4,seed=11,steps=STEPS,hostsel=None,rin=150.):
    """points (steps*nd, 27) for each depth."""
    rng=np.random.default_rng(seed); H=halo_score(s,B,rng); P={d:[] for d in depths}; T={d:[tab_of(b,np.zeros(len(b['m']),bool),d,rin) for b in B] for d in depths}
    for m_ in steps:
        for _ in range(nd):
            L=link_labels(s,B,sky,rng,m_,H)
            for d in depths:
                for t,b,l in zip(T[d],B,L): set_blue(t,l[b['g']])
                P[d].append(three(T[d])[0])
    return {d:np.array(v) for d,v in P.items()}
def read_line(P,r,order=2):
    """read y and p of each class at the sky's ln ratio r (9)."""
    out=np.empty(18)
    for i in range(9):
        x=P[:,18+i]
        for o in (0,9):
            k=np.isfinite(x)&np.isfinite(P[:,o+i]); out[o+i]=np.polyval(np.polyfit(x[k],P[k,o+i],order),r[i])
    return out
def cells(s,g,nc=3):
    c=np.minimum((np.mod(s.pos[g],s.L)/s.L*nc).astype(int),nc-1); return c[:,0]*nc*nc+c[:,1]*nc+c[:,2]
def cell_draws(s,T,nd,seed,nc=3):
    """same redrawn cells for the three samples. returns (nd,27)."""
    rng=np.random.default_rng(seed); M=np.array([np.bincount(rng.integers(0,nc**3,nc**3),minlength=nc**3) for _ in range(nd)],float)
    return three(T,lambda t:M[:,cells(s,t.gid,nc)])
def host_draws(T,nd,seed):
    """galaxies redrawn (a galaxy keeps its three lines of sight and all its draws together)."""
    ng=max(t.gid.max() for t in T)+1; rng=np.random.default_rng(seed); M=[rng.poisson(1,ng).astype(float) for _ in range(nd)]
    return three(T,lambda t:[x[t.gid] for x in M])
