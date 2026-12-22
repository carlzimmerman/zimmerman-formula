"""E7: robustness of the gain beyond one disc length; gas holes; the gas layer's thickness in the action's own field. Set A. Rerun: python3 e7_last.py > e7_last.out"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path[:0]=[H,L]; os.chdir(L)
import numpy as np, s39_try as Y, s39_fit as F, s39_ord as O, e7_who as Z
if __name__=="__main__":
    for z in ("clean >1 Rd","beyond, 2 to 4 Rd"):
        for lab,kw in (("standard",{}),("gam 0",dict(gam=0.))):
            r=Y.one(z,Z.R0,**kw); e=sorted(r["each"].values(),reverse=True); print(f"E7round {z}, {lab}: over round {r['gain']:+.1f}, without best three {sum(e[3:]):+.1f}, better in {sum(q>0 for q in e)}/{len(e)}, best three {[n for n,_ in sorted(r['each'].items(),key=lambda q:-q[1])[:3]]}",flush=True)
    hole=[n for n in F.names("A") if (F.NM[n]["g"][Z.IN(F.NM[n])&F.C.used(F.NM[n])]<=0).any()]; rest=[n for n in F.names("A") if n not in hole]
    for lab,g in (("gas pulls outwards somewhere inside",hole),("no such point",rest)): Y.score(f"E7round, galaxies: {lab}",Z.R0,"E7 cause",constants="diagnostic",log="E7",samples=("clean inside",),gal=g)
    print("action's field with a gas layer half as thick (its stronger vertical pull) against the round relation with the shared layer: -2 ln L difference, action minus round")
    for z in ("clean","clean inside","beyond"):
        S=F.build(F.names("A"),tabs=[Y.T,O.ord_("10"),O.ord_("half10")],cut=Y.SAM[z]); f=lambda *A:F.fit(S,A=list(A),q=None)["f"]; r=f(0.,1.,0.); print(f"   {z:13s} shared layer {f(1.,1.,0.)-r:+.1f}, half layer {f(1.,0.,1.)-r:+.1f}",flush=True)
