"""W1: shape of each mechanism on ideal exponential discs, ln V - ln V_round. python3 w1_ideal.py [name part]"""
import sys,time,numpy as np, w1_lib as W, s39_ideal as I
S=W.S; A0=I.A0; RR=I.RR
def show(name,eq,ys=(.003,.3,3.),kinds=("exp",)):
    for k in kinds:
        for y0 in ys:
            t=time.time(); Rd=3.; M=y0*A0*Rd**2/S.G; g,m=I.disc(k,Rd,(.1 if k=="exp" else .05)*Rd,M); R=RR*Rd; gN=g.gplane(g.newton(m),R); rd=S.nu_s(gN/A0)*gN; P=eq(g,m,A0); f=g.gplane(P,R)
            print(f"{name:34s} {k} {y0:<6g}"+" ".join(f"{q:+.3f}" for q in .5*np.log(np.maximum(f,1e-9)/rd))+f"  {time.time()-t:.1f}s",flush=True)
if __name__=="__main__":
    w=sys.argv[1] if len(sys.argv)>1 else ""
    J=[("action",lambda g,M,a:g.aqual(M,a)[0]),("sequence: half, half",W.seq(W.half,W.half)),("sequence: law, law, inverse",W.seq(W.Gn,W.Gn,W.Gi)),("sequence: inverse, law, law",W.seq(W.Gi,lambda y:W.Gn(W.Gn(y)))),("sequence: law twice, inverse",W.seq(lambda y:W.Gn(W.Gn(y)),W.Gi)),
       ("axis k=1",W.axis(1.)),("axis k=.5",W.axis(.5)),("axis k=-1",W.axis(-1.)),("past s=.7 f=1",W.past(.7,1.)),("past s=.5 f=1",W.past(.5,1.)),("past s=.7 f=.7",W.past(.7,.7)),
       ("yukawa -.2, 1 Rd",W.yuk(-.2,3.)),("yukawa -.2, 3 Rd",W.yuk(-.2,9.)),("yukawa +.3, 1 Rd",W.yuk(.3,3.)),("yukawa +.3, 3 Rd",W.yuk(.3,9.)),("depth p=.25",W.depth(.25)),("depth p=-.25",W.depth(-.25))]
    print(" "*45+" ".join(f"{q:6.2f}" for q in RR))
    for n,e in J:
        if w in n: show(n,e)
        if n.startswith(("sequence","axis")) and w in n: show(n,e,ys=(.003,),kinds=("kuz",))
