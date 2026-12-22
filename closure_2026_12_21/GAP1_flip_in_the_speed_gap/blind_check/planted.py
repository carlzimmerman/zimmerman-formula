"""Blind check: plant the law's own shear into the source catalogue (through every pair, all WIDE lenses together) and re-measure.
args: region N noise(0/1) suffix. N 'step' = 1 below and 12 above log M* 11.3."""
import sys
from common import *
import law
reg,NN,noise,suf=sys.argv[1],sys.argv[2],int(sys.argv[3]),sys.argv[4]
T=np.load(TMP+'W.npz'); s=load_src(reg); d=C.c_double; f=C.c_float
q=T['central']&(T['south']==(reg=='south'))&np.isfinite(T['med']); q&=(np.nan_to_num(T['med'])>=10.6)&(np.nan_to_num(T['med'])<12.2); i=np.flatnonzero(q)
m=T['med'][i]; lm=m+(np.where(m>=11.3,np.log10(12.),0.) if NN=='step' else np.log10(float(NN)))
g=np.linspace(10.,14.,81); R=np.exp(np.linspace(np.log(5.),np.log(1700.),160)); tab=np.ascontiguousarray(np.log(np.array([law.dsig(R,10**x,law.A0['can']) for x in g])))
rng=np.random.default_rng(99 if reg=='north' else 100)
if noise:
    a=rng.random(len(s['e1']))*2*np.pi; c,n=np.cos(a),np.sin(a); e1=(s['e1']*c-s['e2']*n).astype(np.float32); e2=(s['e1']*n+s['e2']*c).astype(np.float32)
else: e1=np.zeros_like(s['e1']); e2=np.zeros_like(s['e2'])
A=[np.ascontiguousarray(x,dtype=float) for x in(T['ra'][i],T['dec'][i],T['z'][i],chi(T['z'][i]),lm)]
lib.plant(C.c_long(len(i)),*[P(x,d) for x in A],P(s['ra'],f),P(s['dec'],f),P(e1,f),P(e2,f),P(s['chi'],f),P(s['zb'],f),*s['g'].args(),d(10.),d(1600.),d(0.2),d(1.),d(-1.),d(SCFAC),P(tab,d),C.c_long(len(g)),d(g[0]),d(g[1]-g[0]),C.c_long(len(R)),d(np.log(R[0])),d(np.log(R[1]/R[0])))
o=stack(s,T['ra'][i],T['dec'][i],T['z'][i],e1,e2,1.,-1.); np.savez(TMP+f'sum_W_{reg}{suf}.npz',k=i,o=o)
Q=np.load(TMP+f'rand_W_{reg}.npz'); o=stack(s,Q['ra'],Q['dec'],T['z'][Q['own']],e1,e2,1.,-1.); np.save(TMP+f'rsum_W_{reg}{suf}.npy',o); print(reg,suf,len(i))
