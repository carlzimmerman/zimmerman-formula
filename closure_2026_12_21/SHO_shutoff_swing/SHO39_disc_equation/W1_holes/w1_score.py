"""W1: score mechanisms on set A. python3 w1_score.py KEY [KEY ...]; tables in ../cache/eq_W1_*, rows in ../parts/trials_W1.tsv"""
import os,sys,time
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
import w1_lib as W
os.chdir(os.path.join(H,".."))
import numpy as np, s39_try as Y
def fresh(f):
    def eq(g,M,a0):
        if len(W._K)>1 and not any(k[2]==round(g.dx,9) for k in W._K): W._K.clear()
        return f(g,M,a0)
    return eq
EQ={
"geo50":(W.comp5(.5,"geo"),"companion","A = sqrt(|g_N| U), exponent 1/2, pure number chosen"),
"geo67":(W.comp5(2/3,"geo"),"companion","A = |g_N|^(2/3) U^(1/3), exponent 2/3 = smallest with a finite flux at g_N = 0"),
"geo75":(W.comp5(.75,"geo"),"companion","exponent 3/4"),
"geo25":(W.comp5(.25,"geo"),"companion","exponent 1/4"),
"geo90":(W.comp5(.9,"geo"),"companion","exponent 0.9"),
"geo00":(W.comp5(0.,"geo"),"companion","law reads U only"),
"sq50":(W.comp5(.5),"companion","A^2 = (g_N^2 + U^2)/2"),
"seqhh":(W.seq(W.half,W.half),"sequence","none"),
"seqinv":(W.seq(W.Gi,lambda y:W.Gn(W.Gn(y))),"sequence","none"),
"axis1":(W.axis(1.),"axis","none (k = 1)"),
"axis75":(W.axis(.75),"axis","k = 0.75"),
"axis50":(W.axis(.5),"axis","k = 0.5"),
"past70":(W.past(.7,1.,"q"),"history","size 0.7 of today's, FITTED"),
"past85":(W.past(.85,1.,"q"),"history","size 0.85, FITTED"),
"past7070":(W.past(.7,.7,"q"),"history","size 0.7 and mass 0.7, FITTED"),
"past8585":(W.past(.85,.85,"q"),"history","size 0.85 and mass 0.85, FITTED"),
"yukm3":(W.yuk(-.2,3.,"q"),"screened field","-0.2, 3 kpc, FITTED"),
"yukm10":(W.yuk(-.2,10.,"q"),"screened field","-0.2, 10 kpc, FITTED"),
"yukp3":(W.yuk(1/3,3.,"q"),"screened field","+1/3, 3 kpc, FITTED"),
"yukp10":(W.yuk(1/3,10.,"q"),"screened field","+1/3, 10 kpc, FITTED"),
"yukp1":(W.yuk(1/3,1.,"q"),"screened field","+1/3, 1 kpc, FITTED"),
"dep25":(W.depth(.25),"a0 from potential","p = 1/4, (150 km/s)^2, FITTED"),
"depm25":(W.depth(-.25),"a0 from potential","p = -1/4, (150 km/s)^2, FITTED"),
}
if __name__=="__main__":
    for k in sys.argv[1:]:
        e,f,c=EQ[k]; t=time.time(); tab=Y.tables("W1_"+k,fresh(e),procs=1)
        r=Y.score("W1_"+k,tab,f,constants=c,log="W1",procs=1)
        print("   clean, three largest gains:",sorted(((round(v,1),n) for n,v in r["clean"]["each"].items()),reverse=True)[:3],f"{time.time()-t:.0f} s",flush=True)
