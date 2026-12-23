"""from sums per pair to alpha"""
from common import *
np.seterr(all='ignore') # numpy on this machine warns falsely in matmul
mdl=np.load(X+'wgh1/model.npz'); MT,MR,Mr=mdl['T'],mdl['R'],mdl['red']; Ml=np.log10(10**mdl['l1']+10**mdl['l2'])
DR=np.array([50,100,200,350,500.]); LM=np.arange(10.8,11.81,.2); SV=[(.02,.13),(.13,.20),(.20,.30)]
def cell(r,l): return np.clip(np.digitize(r,DR)-1,0,3)*20+np.digitize(l,LM)
def tmodel(rec,r,l,wt=None,red=None):
    """simulated signal weighted to these pairs in distance and total star mass; red: True both, False not both"""
    s=np.ones(len(MR),bool) if red is None else (Mr==2)==red
    h=np.bincount(cell(r,l),wt,minlength=140).astype(float); c=cell(MR,Ml); n=np.bincount(c[s],minlength=140); w=np.where(s,(h/np.maximum(n,1))[c],0)
    return (MT[rec]*w[:,None]).sum(0)/w.sum()
class Lane:
    """D,Q: pair and random sums [pair,bin,ring,4], random already summed over 20; HL,HR light galaxies and theirs"""
    def __init__(s,G,Z,S,LT,red,D,Q,HL,HR,nr=20):
        s.G,s.Z,s.r,s.l,s.red,s.D,s.Q,s.HL,s.HR,s.nr=G,Z,S,LT,red,D,Q,HL,HR,nr
    def boost(s,g,u):
        t=lambda A,k:np.tensordot(u[g],A[g][...,1],1)*k
        C=t(s.D,s.nr)/t(s.Q,1); H=t(s.HL,4)/t(s.HR,1); C=C/C[:,-1:]; H=H/H[:,-1:]; return C/H,C,H
    def setup(s,sel=None,rec=0,gap=.2,bins=(0,1,2,3),boost=True,s_nz=None,rings=range(11),red=None,lensw=False):
        s.sel=np.ones(len(s.G),bool) if sel is None else sel; st=(s_nz if s_nz is not None else S0(s.Z))
        ok=(ZM[None]>s.Z[:,None]+gap)&np.isin(np.arange(4),bins)[None]; s.st=st*ok; s.useb=boost; s.rings=list(rings); s.T=np.zeros((3,NR))
        for g in range(3):
            i=s.sel&(s.G==g)
            if i.any(): s.T[g]=tmodel(rec,s.r[i],s.l[i],((s.st**2)[:,:,None]*s.D[:,:,4:11,1]).sum((1,2))[i] if lensw else None,red)
        s.A={k:(s.st[:,:,None]*s.D[...,k],s.st[:,:,None]*s.Q[...,k]) for k in (2,3)}; s.B=((s.st**2)[:,:,None]*s.D[...,1]).sum(1),((s.st**2)[:,:,None]*s.Q[...,1]).sum(1)
        u=s.sel.astype(float); s.w=np.zeros((3,NR)); y,v=s.profile(3,u); k=np.isfinite(v)&(v>0); s.w[k]=(s.T/np.where(k,v,1))[k]; s.w[:,[r for r in range(NR) if r not in s.rings]]=0; return s
    def profile(s,k,u,var=True):
        y=np.zeros((3,NR)); v=np.full((3,NR),np.nan)
        for g in range(3):
            i=np.flatnonzero((s.G==g)&(u>0))
            if not len(i): continue
            b=s.boost(i,u)[0] if s.useb else np.ones((4,NR)); a,q=s.A[k][0][i],s.A[k][1][i]; ui=u[i]
            x=(a*b).sum(1); d=ui@s.B[0][i]; y[g]=ui@x/d-(ui@q.sum(1))/(ui@s.B[1][i])
            if var: v[g]=(ui**2)@x**2/d**2*(1+1/s.nr)
        return y,v
    def alpha(s,k=2,u=None):
        u=s.sel.astype(float) if u is None else u; y=s.profile(k,u,False)[0]; return (s.w*y).sum()/(s.w*s.T).sum()
    def forecast(s): return ((s.w*s.T).sum())**-.5
    def errors(s,ra,k=2,nb=1000,seed=1):
        i=np.flatnonzero(s.sel); o=i[np.argsort(ra[i])]; J=[]
        for p in np.array_split(o,20): u=s.sel.astype(float); u[p]=0; J.append(s.alpha(k,u))
        jk=np.sqrt(19/20*((np.array(J)-np.mean(J))**2).sum()); r=np.random.default_rng(seed)
        B=[s.alpha(k,np.bincount(r.choice(i,len(i)),minlength=len(s.G)).astype(float)) for _ in range(nb)]; return jk,np.std(B)
_n0=nz(); S0=lambda z:strength(z,_n0)
def load(which='D'):
    p=np.load(O+'pts.npz'); q=np.load(O+'sums.npz'); f=lambda a:a.reshape(len(p['G']),2,4,NR,4).sum(1)
    L=Lane(p['G'],p['Z'],p['S'],np.log10((10**p['m']).sum(1)),p['q'].sum(1)==2,f(q[which]),f(q['Q']),f(q['HL']),f(q['HR'])); return p,L,f,q
