"""SHO39: controls printed beside H1 to H3 (ADDENDUM_A13, asked for by lane D1). They decide nothing.   s39_beside.py SETS      SETS = A (rehearsal), B, AB, X
Size A of the action's disc effect in the clean sample and beyond two disc lengths: second noise setting (.11, .99), steeper and no mass-to-light gradient, sharp curves alone (class S), beam-corrected curves alone (class C), without CamB; and how many galaxies prefer each law.
Refuses B, AB and X unless ADDENDUM_A13.md is committed."""
import sys,numpy as np, s39_fit as F, s39_ord as O, s39_final as Z
T=Z.T; W0=F.Gx.white; CUT={"clean":O.CLEAN,"beyond":F.OUT}; VAR=[("as in the test",{}),("noise .11, .99",dict(nz=(.11,.99))),("gradient .055",dict(gam=.055)),("gradient 0",dict(gam=0.)),("class S alone",dict(cls="S")),("class C alone",dict(cls="C")),("without CamB",dict(drop=("CamB",)))]
def job(a):
    s,z,i=a; k=dict(VAR[i][1]); nz=k.pop("nz",None); d=k.pop("drop",()); F.Gx.white=(lambda g:W0(g,nz)) if nz else W0; S=F.build([n for n in F.names(s) if n not in d],tabs=[T,O.ordfix("10")],cut=CUT[z],**k)
    if len(S)<4: return a,None
    r=F.fit(S,A=[None,1.],q=None); x=F.fit(S,A=[0.,1.],q=None); y=F.fit(S,A=[1.,1.],q=None); e=np.array(y["each"])-np.array(x["each"]); j=r["keys"].index("A0"); return a,(r["val"][j],r["err"][j],y["f"]-x["f"],int((e>0).sum()),len(e))
if __name__=="__main__":
    s=sys.argv[1]
    if s!="A" and not Z.frozen(): sys.exit("refused: ADDENDUM_A13.md is not committed")
    from multiprocessing import get_context
    J=[(s,z,i) for z in CUT for i in range(len(VAR))]
    with get_context("fork").Pool(6) as p: D=dict(p.imap_unordered(job,J,chunksize=1))
    print(f"SET {s}. Controls beside the test: size of the action's disc effect (0 = round relation, 1 = the action's field)")
    for a in J:
        r=D[a]; print(f"   {a[1]:7s} {VAR[a[2]][0]:16s} "+("too few galaxies" if r is None else f"{r[0]:+.2f} +- {r[1]:.2f} | -2 ln L of the action minus round {r[2]:+.0f} | {r[3]} of {r[4]} galaxies prefer the round relation"))
