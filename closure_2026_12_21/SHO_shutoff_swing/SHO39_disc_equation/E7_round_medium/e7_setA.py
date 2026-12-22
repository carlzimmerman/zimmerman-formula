"""E7 step 3 on set A. Rerun: python3 e7_setA.py KEY > e7_setA_KEY.out, KEY in round shaped iso bk0 bk; python3 e7_setA.py checks E7round E7shaped"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path[:0]=[H,L]; os.chdir(L)
import numpy as np, s39_try as Y, s39_fit as F, e7_media as E
EQ=dict(round=("E7round",E.round_extra,"E7 shape","a0 only; the enclosed mass is read about the galaxy's centre"),shaped=("E7shaped",E.shaped,"E7 medium","a0; mass per shell by hand"),iso=("E7iso",E.iso,"E7 medium","a0; total mass by hand; edge 5.89 r_M"),bk0=("E7bk0",E.bk0,"E7 superfluid","a0; phonons only"),bk=("E7bk",E.bk,"E7 superfluid","a0; m 0.6 eV, alpha 2.51, beta 2 (paper's fiducial)"))
if __name__=="__main__":
    k=sys.argv[1]
    if k!="checks":
        n,f,fam,c=EQ[k]; t=Y.tables(n,f,procs=1); Y.score(n,t,fam,constants=c,log="E7",procs=1)
    else:
        for n in sys.argv[2:]:
            t=Y.load(n)
            for z in ("clean","clean inside","beyond"):
                for lab,kw in (("standard",{}),("gam 0",dict(gam=0.)),("a0 canonical",dict(la=F.L0)),("a0 alt",dict(la=F.LALT))):
                    r=Y.one(z,t,**kw); e=sorted(r["each"].values(),reverse=True); print(f"{n} {z:13s}{lab:13s} over round {r['gain']:+6.1f}, without best three {sum(e[3:]):+6.1f}, over action {r['over_action']:+6.1f}, galaxies better {sum(q>0 for q in e)}/{len(e)}, size {r['size'][0]:+.2f} +- {r['size'][1]:.2f}, leftover T {r['left'][0]:+.2f} +- {r['left'][1]:.2f}",flush=True)
