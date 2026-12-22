"""Copy of s38_est2.py with an external field switch (written after the real fit). SHO38, second estimator: SHO37's own (s37_core, unchanged), with the predicted curve blurred before it meets the data. Whole curve is predicted and blurred, then cut to the zone."""
import sys,os
import numpy as np, s38_core as C
sys.path.insert(0,os.path.join(C.SW,"SHO37_inner_discs")); import s37_core as S
class GalB(S.Gal):
    """b: (B, c) from s38_core.matrix on the points of k; sel: which of them are compared"""
    def __init__(s,x,k,b=None,sel=None,**kw):
        S.Gal.__init__(s,x,k,**kw); s.b2=b; s.sel=np.ones(k.sum(),bool) if sel is None else sel; s.V=s.V[s.sel]; s.e=s.e[s.sel]; s.lag=s.lag[np.ix_(s.sel,s.sel)]; s.Vf=s.V.copy()
    def pred(s,t,A,la,jac=False):
        r=S.Gal.pred(s,t,A,la,jac)
        if s.b2 is None: return (r[0][:,s.sel],r[1][:,s.sel]) if jac else r[:,s.sel]
        B,c=s.b2; lV=r[0] if jac else r; V=np.exp(lV); Vb=np.maximum(V@B.T+c,1.)
        if not jac: return np.log(Vb)[:,s.sel]
        J=np.einsum("ij,mjk->mik",B,r[1]*V[...,None])/Vb[...,None]; return np.log(Vb)[:,s.sel],J[:,s.sel]
def raw(V=None):
    r=S.load(); return r if V is None else [dict(x,V=V[x["name"]].astype(float)) for x in r]
_K={}
def mat(z,k,b,tag):
    """(B, c) on the points k of galaxy z, kept in memory per beam variant"""
    q=(z["n"],tag,k.tobytes())
    if q not in _K: _K[q]=C.matrix(z,k,b)
    return _K[q]
def sample(rw,beams=None,tag="main",cut=None,names=None,gam=0.,eN=0.,wl=.1,**kw):
    """beams: name -> per-point beam (s38_beams.per_point) ; cut(x of s38_core) -> bool for every radius: which points are compared (the whole curve is always blurred)"""
    out=[]
    for x,y in zip(rw,S.K.prepare(rw,**kw)):
        z=C.NAME[x["name"]]
        if names is not None and x["name"] not in names: continue
        k=x["keep"]&(x["g"]+.5*x["d"]+.7*x["b"]>0)&(y["g"]+y["Yd"]*y["d"]+y["Yb"]*y["b"]>0); sel=None if cut is None else cut(z)[k]
        if not k.any() or (sel is not None and not sel.any()): continue
        if gam: y["grad"]=C.grad(z,gam)
        out.append(GalB(y,k,None if beams is None else mat(z,k,beams[x["name"]],tag),sel,wl=wl,**(dict(eN=eN if np.isscalar(eN) else eN[x["name"]]) if np.any(eN) or not np.isscalar(eN) else {})))
    return out
def fit(G,fr=C.LANE,coarse=True,nb=0):
    """table on SHO37's grid (coarse: every second node in A, inside -3..3); returns best A for a0 free, canonical, alt"""
    fr=S.noise(G,list(fr)); AG,LAG=S.AG,S.LAG
    if coarse: S.AG=np.arange(-3,3.01,1.); S.LAG=np.linspace(np.log(.5e-10),np.log(2.2e-10),8); S._fa=np.linspace(-3,3,361); S._fl=np.linspace(S.LAG[0],S.LAG[-1],221)
    try:
        T=S.table(G,fr); r=[S.best(T.sum(0),l)[0] for l in (None,S.L0,S.LALT)]
        if not nb: return r
        w=np.random.default_rng(1).multinomial(len(T),np.ones(len(T))/len(T),nb).astype(float); return r,[float(np.diff(np.percentile([S.best(np.tensordot(q,T,1),l)[0] for q in w],[16,84]))[0]/2) for l in (None,S.L0,S.LALT)],S.best(T.sum(0))[1:]
    finally: S.AG,S.LAG=AG,LAG; S._fa=np.linspace(AG[0],AG[-1],361); S._fl=np.linspace(LAG[0],LAG[-1],221)
