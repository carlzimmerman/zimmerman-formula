"""Q3: sign of the energy of every motion (sign of the response's residue), and how things move with lam and with wavelength."""
from patches import *
def resid(M,act,fld,w2):
    """1/Z of field fld at the root w2: G_ff(w2') (w2'-w2) just beside the root"""
    i=act.index(fld); d=w2*mp.mpf(10)**-60; w=mp.sqrt(w2+d); A=mp.matrix(at(MP,M,w)); e=mp.zeros(len(act),1); e[i]=1
    x=mp.lu_solve(A,e); return x[i]*d
if __name__=="__main__":
    lam=mp.mpf("0.001")
    for nm,pf in (("i",P1),("ii",P2),("iii",P3)):
        p=pf()
        for form in "AB":
            for L in (lam,-lam):
                deg,z,r,odd,(act,M)=roots(form,L,p,"h",need=True)
                line=[]
                for x in r:
                    if abs(x-1)<1e-3: continue
                    fl="x02" if abs(x)<1e-2 else "h00"
                    line.append((f(x if abs(x)>1e-2 else x/p["rt"],6),fl,f(resid(M,act,fl,x),4)))
                print(f"patch {nm} form {form} lam {f(L,3)}: (w^2 [matter: /4piG rho; extra: /k^2], field, 1/Z)",line,flush=True)
        # gravity waves
        act,M,_,_=build(MP,"A",lam,p["kinds"],p["ords"],"h")
        r=[x for x in roots("A",lam,p)[2] if abs(x-1)<1e-3]
        print("   gravity waves: 1/Z of h01:",[f(resid(M,act,"h01",x),4) for x in r])
    print("\nlam scan: w^2/(4piG rho) of matter ; the rest as w^2/k^2")
    for nm,pf in (("i",P1),("iii",P3)):
        p=pf()
        for form in "AB":
            for L in ("1e-1","1e-3","1e-5","1e-7","1e-8","1e-9","1e-10","1e-12","0"):
                deg,z,r,odd=roots(form,mp.mpf(L),p)
                print(f"patch {nm} form {form} lam {L:6s} degree {deg} zero {z}:",[f(x/p['rt'],8) for x in r if abs(x)<1e-3],"|",[f(x,6) for x in r if abs(x)>=1e-3],flush=True)
    print("\nwavelength (form B): extra motion w^2/k^2")
    for lk in ("0.01","0.1","1","10","100","1000"):
        o=[]
        for D,rc,ro in ((DofE(mp.mpf("0.3")),3e6,1e6),(mp.mpf("0.055"),3e3,1e4)):
            p=patch(mp.mpf(lk),[(D,mp.mpf(rc),45,0)],[mp.mpf(ro)]); r=roots("B",lam,p)[2]
            x=[y for y in r if abs(y)>10][0]; w=mp.sqrt(abs(x.real))*p["k"]*c
            o.append((f(x,6),"1/|w| =",mp.nstr(1/w/86400,4),"days"))
        print("  lambda",lk,"kpc:",o)
    print("\nangle (form B, patch i and wall): extra motion w^2/k^2; form A: Q = effective push")
    for th in ("0.001","1","10","45","80","90"):
        o=[]
        for D,rc,ro in ((DofE(mp.mpf("0.3")),3e6,1e6),(mp.mpf("0.055"),3e3,1e4)):
            p=patch(10,[(D,mp.mpf(rc),mp.mpf(th),0)],[mp.mpf(ro)]); r=roots("B",lam,p)[2]
            o.append([f(y,6) for y in r if abs(y)>10])
        print("  angle",th,o)
