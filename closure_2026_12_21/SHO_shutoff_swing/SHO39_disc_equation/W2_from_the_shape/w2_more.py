"""W2: four last questions, full fits, set A. (a) contact term on top of the action with free sign; (b) is the inner dip tied to the beam or to the disc length; (c) outer fall: which ordinary causes take it away; (d) inner rise and outer fall together."""
import w2_vars as v, w2_eq as Q, numpy as np
F,W,O,C,T=v.F,v.W,v.O,v.C,v.T; N=F.names("A"); X=F.NM; o10=O.ord_("10")
def go(l,sm,tabs,A,cutx=None,g=N):
    cut=v.SAM[sm]; S=F.build(g,tabs=[T]+tabs+[o10],cut=cut if cutx is None else (lambda x:cut(x)&cutx(x))); z=[0.]*len(A); b=F.fit(S,A=z+[1.],q=None,nb=2)["f"]; r=F.fit(S,A=A+[1.],q=None); print(f"{sm:12s} {l:58s} gain over round {b-r['f']:+6.1f} | "+", ".join(f"{k} {a:+.2f} +- {e:.2f}" for k,a,e in zip(r["keys"],r["val"],r["err"]) if k!="la"),flush=True)
con=lambda x:Q.contact(1.,1.)(x)-np.nan_to_num(x["T"])
nm=lambda k:(lambda x:v.var(x)[k])
def rb(x): b=np.maximum(F.P[x["n"]]["beam"],1e-3)*x["D"]/206.265; return np.where(F.P[x["n"]]["beam"]>0,x["R"]/b,99.)
hR=W.tabf(lambda x,i,j:np.interp(np.log(x["R"]/x["Rd"]),np.log([.3,.5,.8]),[0,1,0])); hB=W.tabf(lambda x,i,j:np.interp(rb(x),[0,1,2.],[1,1,0]))
if __name__=="__main__":
    for s in ("clean","beyond"): go("(a) action + contact, ell free (kpc)",s,[con],[1.,None])
    go("(b) dip at half a length",s:="clean",[hR],[0.,None]); go("(b) points within 1 to 2 beams",s,[hB],[0.,None]); go("(b) both (A1 length, A2 beam)",s,[hR,hB],[0.,None,None])
    s="beyond"; go("(c) T alone",s,[],[None]); go("(c) T, stars and gas mass free",s,[nm("stars' mass-to-light offset"),nm("gas mass offset")],[None,None,None]); go("(c) T, size of random motion free",s,[nm("random motion, size free")],[None,None])
    for l,c in (("inclination to 55",lambda n:np.degrees(X[n]["inc"])<=55),("55 to 70",lambda n:55<np.degrees(X[n]["inc"])<=70),("above 70",lambda n:np.degrees(X[n]["inc"])>70)): go("(c) T, "+l,s,[],[None],g=[n for n in N if c(n)])
    for c in (4.,6.): go(f"(c) T, only out to {c:.0f} lengths",s,[],[None],cutx=lambda x:x["R"]<c*x["Rd"])
    go("(d) T and the stars' rise","clean",[nm("stars' pull rises with radius")],[None,None]); go("(d) the stars' rise, T = 1 (action)","clean",[nm("stars' pull rises with radius")],[1.,None])
