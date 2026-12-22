"""After the numbers: why the round and hollow clouds differ from the lead's. Compares ingredients with ../cache/e4_*.npz and lists the galaxies that decide (clean, set B)."""
from r1_fit import *
G=load(("B",)); L=("round","settle","hollow","ball"); S={q:[] for q in L}; N=[]; J=[]
lead={q:None for q in L}
def tab5(A): return CubicSpline(K.A0T,CubicSpline(K.MLT,A,axis=0)(np.log10(.5)+MD),axis=1)(np.log10(A0))[:,None]
_c=curves
def with_lead(g,o,part):
    """my curves with one of the lead's ingredients: ms = mass in the sphere, fl = quasi-linear flux, gN = SHO23's Newton pull (all at fixed bulge ratio 1.4)"""
    z=np.load(os.path.join(K.L,"cache","e4_"+g["nm"]+".npz")); R=g["R"]; C,hT=_c(g,o); a=A0[:,None]*U; s2=Z[g["nm"]+"|s2"]
    gN=tab5(z["gN"]); gs=np.maximum(tab5(z["msph"])*G4/R**2,1e-4*U); fl=G4*tab5(z["mph"])/R**2; gm=np.maximum(((.5*10**MD[:,None,None]*g["vd"]+.7*10**(MB if np.any(g["vb"]!=0) else np.zeros(1))[None,:,None]*g["vb"]+g["vg"]+Z[g["nm"]+"|d"])/R),1e-4*U)[:,:,None]
    rnd=nu(gm/a)*gm; act=rnd*np.exp(2*hT); gc=nu(gs/a)*gs-gs; t=2*np.pi*R/np.sqrt(rnd*R)*.977792; w=1/(1+(t*H0/.02)**2); c=.5*g["Rd"]
    P=dict(round=rnd,settle=gm+w*(act-gm)+(1-w)*gc,hollow=gm+gc*R**2/(R**2+c*c),ball=gm+fl); return {q:.5*np.log(np.maximum(v*R+s2,.1*v*R)) for q,v in P.items()},hT
import r1_fit
for tag in ("mine","lead's sphere mass and flux"):
    if tag!="mine": r1_fit.curves=lambda g,o:with_lead(g,o,0)
    X=[(g["nm"],like(g,"clean",L,{})[0]) for g in G if K.masks(g)["clean"].any()]; N=[x[0] for x in X]
    for q in L[1:]:
        A,B=np.array([x[1]["round"] for x in X])[:,:,I0],np.array([x[1][q] for x in X])[:,:,I0]; d=A[:,A.sum(0).argmin()]-B[:,B.sum(0).argmin()]; i=np.argsort(d)
        print(f"{tag:28s}{q:7s} total {d.sum():+6.1f}; losers "+" ".join(f"{N[k]} {d[k]:+.0f}" for k in i[:4])+"; winners "+" ".join(f"{N[k]} {d[k]:+.0f}" for k in i[::-1][:4]))
r=[]
for g in G:
    z=np.load(os.path.join(K.L,"cache","e4_"+g["nm"]+".npz")); m=Z[g["nm"]+"|m"]; ms=.5*m[0]+m[1]+.7*Z[g["nm"]+"|b"]; x=g["R"]/g["Rd"]; F=np.load(os.path.join(H,"fields",g["nm"]+".npz")); gs=z["msph"][2,2]*G4/g["R"]**2; a=.9*U
    r.append((np.median(ms/z["msph"][2,2]-1),np.median(ms[x>2]/z["msph"][2,2][x>2]-1) if (x>2).any() else np.nan,np.median((np.exp(F["E"][2,2])*nu(gs/a)-1)*gs/(G4*z["mph"][2,2]/g["R"]**2)-1)))
print("my sphere mass / lead's - 1, median galaxy: all radii %.3f, beyond two lengths %.3f; my flux cloud (from the action's field) / lead's (quasi-linear field) - 1: %.3f"%tuple(np.nanmedian(np.array(r),0)))
