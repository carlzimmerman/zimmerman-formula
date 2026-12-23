"""LHL2 review: the lane's own reading with SDSS pairs standing in for the galaxies still unmeasured (weights by ring as in rv_fill.py; two sizes of the unmeasured share), and halves of the sky without SDSS pairs."""
import sys,os; sys.dont_write_bytecode=True; H=os.path.dirname(os.path.abspath(__file__)); sys.argv=['x']; sys.path[:0]=[os.path.dirname(H)]; import lhl2_core as L, lhl2_crowds as C, numpy as np
T=dict(np.load(L.EXT+'/lhl2_review/desi_old.npz')); bx=C.Box(); pt=L.patches(T['u']); sd=(T['fh']!=0)|(T['fj']!=0); v=T['cl']<3; n=T['z']<.12
def rd(w,nm): h=np.zeros((40,4,4,100)); np.add.at(h,(pt,T['ring'],T['cl'],np.minimum(np.abs(T['dv'])//20,99).astype(int)),w); r=C.reading(h,bx,cls=C.CL); print(f"{nm:46s} t {r['t']:.2f} ({r['lo']:.2f} to {r['hi']:.2f}); {r['n0']:+.1f} from 0, {r['n1']:+.1f} from 1, {r['nS']:+.1f} from 1.56: {C.wordA(r)}",flush=True)
def wt(near,far):
    un=np.where(n[:,None],near,far)[np.arange(len(n)),T['ring']]; w=np.ones(len(n))
    for q in (n,~n):
        for r in range(4): k=q&(T['ring']==r)&v; w[k&sd]=1+un[k][0]/(1-un[k][0])/sd[k].mean()
    return w
a=wt([.157,.126,.107,.106],[.157,.126,.107,.106]); b=wt([.219,.158,.146,.136],[.346,.30,.247,.213])
rd(a,'unmeasured (listed share) like SDSS pairs'); rd(b,'unmeasured (by brightness) like SDSS pairs'); rd((~sd&n)*1.,'near, DESI pairs'); rd((~sd&~n)*1.,'far, DESI pairs')
