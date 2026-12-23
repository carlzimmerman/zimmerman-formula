"""LHL2 review: the lane's own reading, unchanged, fed with DESI's star masses on one scale (MSS2's columns), and near and far halves of it. A variant test, not an independent one."""
import sys,os; sys.dont_write_bytecode=True; H=os.path.dirname(os.path.abspath(__file__)); sys.argv=['x']; sys.path[:0]=[os.path.dirname(H)]; import lhl2_core as L, lhl2_crowds as C, numpy as np
O=L.EXT+'/lhl2_review/'; bx=C.Box()
def rd(T,k,nm):
    D=dict(R=T['r'][k],dv=T['dv'][k],N=T['N'][k],rm=L.patches(T['u'])[k]); r=C.reading(L.hist(D,40),bx,cls=C.CL); print(f"{nm:34s} t {r['t']:.2f} ({r['lo']:.2f} to {r['hi']:.2f}); {r['n0']:+.1f} from 0, {r['n1']:+.1f} from 1, {r['nS']:+.1f} from 1.56: {C.wordA(r)}",flush=True)
for n in ('old','new','ownnew'):
    T=dict(np.load(O+f'desi_{n}.npz')); a=np.ones(len(T['r']),bool); rd(T,a,n+' all')
    if n!='ownnew': rd(T,T['z']<.12,n+' z<.12'); rd(T,T['z']>=.12,n+' z>.12')
T=dict(np.load(O+'desi_new.npz')); own=(T['fh']==0)
for a,b in ((.02,.08),(.08,.10),(.10,.12),(.12,.14),(.14,.16),(.16,.18),(.18,.20)): rd(T,(T['z']>=a)&(T['z']<b),f'new z {a} to {b}')
rd(T,own,'new, host with DESI redshift'); rd(T,~own,'new, host with SDSS redshift')
nc=T['fj']==0; rd(T,own&nc,'new, both DESI, crowds from all'); rd(T,~(own&nc),'new, either SDSS')
