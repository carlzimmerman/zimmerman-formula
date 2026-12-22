# what is left of the dwarf today: bound mass, line-of-sight spread within 1 kpc-ish and half-light radius (stars trace mass)
import sys; _a=sys.argv[:]; sys.argv=["x"]
from direct import *
def remnant(o,M,p):
    q=relook(o); mb,b=bound_mass(q['x'],q['v'],q['c'],q['u'],M); los=(q['c']-SUN)/np.linalg.norm(q['c']-SUN); X=q['x']-q['c']; R=np.linalg.norm(X-np.outer(X@los,los),axis=1); vl=(q['v']-q['u'])@los
    k=b&(R<1.0); s=np.linalg.norm(X,axis=1); return dict(bound=mb,frac=mb/M,sig_los_1kpc=float(vl[k].std()) if k.sum()>10 else np.nan,sig_los_all=float(vl[b].std()),Rhalf_proj=float(np.median(R[b])),M_in_5kpc=float((s<5).sum()/len(s)*M))
if __name__=="__main__":
    for f in _a[1:]:
        J=json.load(open(WORK+f)); pp=J['params']; p=mu0.copy()
        for i,n in enumerate(NAMES):
            if n in pp: p[i]=pp[n]
        v2=field("NFW2",M200=10**p[9],c=p[10]) if J['field']=="NFW2" else field(J['field']); w0,wl=target(p); o,inf=simulate(v2,w0,wl,p[8]*1e11,10**p[5],p[6],p[7],6000,3,dtmyr=2.0); r=np.linalg.norm(inf['cs'],axis=1); print(f,"M0 %.2e a %.2f T %.2f"%(10**p[5],p[6],p[7]),{k:(float('%.3g'%v)) for k,v in remnant(o,10**p[5],p).items()},"orbit min/max r %.1f %.1f"%(r.min(),r.max()),"numbers",np.round(J['numbers'],1),"chi2 %.2f"%J['chi2'],flush=True)
