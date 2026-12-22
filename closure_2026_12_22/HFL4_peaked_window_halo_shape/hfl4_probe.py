"""HFL4, after the fact, decides nothing. (1) Why the peaked weight rounds a halo: the law against a probe whose weight cannot see any flatness (c read off the round part of the smoothed matter). Suggested by REVIEW_1.md.
(2) The repair at the distances the fit uses: default cuts (l to 16, windows down to a fifth of their distance) against l to 24 and a twelfth. python3 -B hfl4_probe.py [processes]"""
import sys,multiprocessing as mp,numpy as np; import hfl4_peak as P, hfl1_tables as TB
S=P.H1.sersic; G=[("half-light radius 0.4 r_M, axis ratio 0.6, outer factor 0.5",[(1,.4,.6,S(4))],(1.5,.5)),("0.8 r_M, axis ratio 0.4, outer factor 0.74",[(1,.8,.4,S(4))],(1.5,.74))]
C=[("size 1, axis ratio 0.25",[(1,TB.TR[1],.25,S(4))],None),("size 4, axis ratio 0.25",[(1,TB.TR[4],.25,S(4))],None),("size 2, axis ratio 0.4, Sersic 2.5",[(1,TB.TR[2],.4,S(2.5))],None),("size 4, axis ratio 0.4, outer light x 1.5",[(1,TB.TR[4],.4,S(4))],(3,1.5))]
JOBS=[("why",g,ms,b) for g in range(2) for ms,b in (((0,3),False),((3,),True))]+[("cut",c,(3,4),v) for c in range(4) for v in (0,1)]
def one(j):
    k,i,ms,v=JOBS[j]; X=[4.,8.,16.] if k=="why" else [4.,12.,26.,70.]; n,p,o=(G if k=="why" else C)[i]; r,T,_=P.table(P.H1.Body(p,outer=o),ms=ms,**(dict(blind=v) if k=="why" else dict(lmax=24,zc=12.) if v else {})); return j,[np.array([[np.interp(x,r,t[a]) for x in X] for a in (0,1)]) for t in T]
if __name__=="__main__":
    [P.strength(m,1.) for m in (0,3,4)]
    with mp.get_context("fork").Pool(int(sys.argv[1]) if len(sys.argv)>1 else 3) as Q: R=dict(Q.imap_unordered(one,range(len(JOBS))))
    f=lambda a: "  ".join("%.4f"%x for x in a)
    for g in range(2):
        a,b=R[2*g],R[2*g+1]; print(G[g][0]+": shape over round signal at 4, 8, 16 r_M"); [print("    %-34s %s"%(n,f(t[0]/t[1]))) for n,t in (("m = 0",a[0]),("m = 3, the law",a[1]),("m = 3, weight blind to flatness",b[0]))]; print("    round signal, blind weight over law: "+f(b[0][1]/a[1][1]))
    for c in range(4):
        a,b=R[4+2*c],R[5+2*c]; print("cuts, "+C[c][0]+": default over finer, minus one, at 4, 12, 26, 70 r_M: "+" | ".join(f"m = {m} "+"  ".join("%+.3f"%x for x in a[i][0]/b[i][0]-1) for i,m in enumerate((3,4))))
