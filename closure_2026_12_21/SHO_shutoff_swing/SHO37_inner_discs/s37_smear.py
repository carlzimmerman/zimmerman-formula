"""SHO37: undo beam smearing. Each fitted curve is smeared on an inclined thin disc, weighted with its gas map; the difference is added to the data. fac times the proxy beam (FWHM = 2 x spacing of the first radii)."""
import s37_core as S, numpy as np, os
def smeared(raw,G,FR,a0,fac):
    out=[]; D={g.name:g for g in G}; la=np.array([np.log(a0)])
    for x in raw:
        g=D.get(x["name"])
        if g is None: out.append(x); continue
        W,ld=g.white(*FR); g.m2([.5],la,W,ld); Vm=np.exp(g.pred(g.t,np.array([.5]),la))[0]; R=x["R"]; r=np.concatenate([[0],R[g.k]]); v=np.concatenate([[0],Vm]); sg=np.load(os.path.join(S.K.F.TD,x["name"]+".npz"))["sig"]; sg=np.maximum(sg,.05*sg.max()+1e-6)
        s=fac*x["beam"]/2.355; q=np.linspace(-3,3,41); dx,dy=np.meshgrid(q*s,q*s,indexing="ij"); w=np.exp(-(q[:,None]**2+q[None]**2)/2); ci=max(np.cos(np.radians(x["inc"])),.15)
        X=R[:,None,None]+dx; Rp=np.hypot(X,dy/ci)+1e-9; ww=w*np.interp(Rp,R,sg)*np.where(Rp>R[-1],np.exp(-(Rp-R[-1])/x["h"]),1); vs=(ww*np.interp(Rp,r,v)*X/Rp).sum((1,2))/ww.sum((1,2)); out.append(dict(x,V=np.maximum(x["V"]+np.interp(R,r,v)-vs,1.)))
    return out
