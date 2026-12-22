"""D1: UGC 731 and CamB by hand: best curves of both laws, at the sample's a0 and with every nuisance free, and what single changes do to the difference. python3 d1_hand.py"""
import d1_core as D,d1_effects as E,numpy as np
F,C=D.F,D.C; off=D.O.ord_("10",1.,0.)
def two(n,V=None,ord_=None,x_e=None,cut="clean",nz=None,la=np.log(1.08e-10),**b):
    x=F.NM[n]; e0=x["e"].copy()
    try:
        if x_e: x["e"]=np.hypot(e0,x_e*x["V"])
        S=F.build([n],tabs=[D.T,ord_ or D.ORD],V=V,cut=D.SAM[cut],**b); g=S[0]
        if nz: g.white(nz)
        o=[]
        for A in (0.,1.): g.t=np.zeros(4); f=g.eval(dict(la=la,A=[A,1.],q=[.65,1.]),[0])[0]; M=g.inner(dict(la=la,A=[A,1.],q=[.65,1.]))[2]; o.append((f,g.t.copy(),M))
        return g,o
    finally: x["e"]=e0
for n in ("UGC00731","CamB"):
    D.base(n)
    x=F.NM[n]; g,o=two(n); k=np.flatnonzero(g.k)[g.c]; z=np.load(D.HERE+"/../cache/gas2_"+n+".npz"); print(f"== {n}: inclination {np.degrees(x['inc']):.0f}, distance {x['D']}, points {len(x['R'])}, used {len(k)}, disc length {x['Rd']*206.265/x['D']:.0f} arcsec")
    print(" R/Rd      ",(x["R"]/x["Rd"])[k].round(2)); print(" speed     ",g.V.round(1)); print(" error     ",x["e"][k].round(1)); print(" pull gas/all",(x["g"]/(x["g"]+x["d"]+x["b"]))[k].round(2)); print(" T, % in V ",(50*x["T"][2,2][k]).round(1)); print(" ord, % in V",(50*D.ORD(x)[2,2][k]).round(1))
    for A,(f,t,M) in zip("01",o): print(f" A={A}: -2lnL {f:.1f}, nuisances (disc m/l, bulge, distance, inclination, in prior widths) {t.round(1)}, data/model -1 in %",(100*(g.V/M-1)).round(1))
    P=lambda nm,**kw:print(f"   {nm:52s} round over action {(lambda q:q[1][0]-q[0][0])(two(n,**kw)[1]):+.1f}")
    P("as quoted"); P("random-motion term off",ord_=off); P("extra error 5 % per point",x_e=.05); P("extra error 10 % per point (half the 20 % between sides)",x_e=.10); P("noise r .9",nz=(.155,.9)); P("noise f .25",nz=(.25,.98)); P("noise .3, r .98",nz=(.3,.98))
    for c in (1.,.5): B=E.beamfac(c,"CU"); q=F.beam; F.beam=lambda y,kk,B=B:B(y); P(f"whole beam left in, share {c}"); F.beam=q
    for w in (1,2,3): P(f"without the first {w} used points",cut="clean",V=None) if 0 else None
    for r0 in (1.,1.5,2.): D.SAM["h"]=lambda y:y["R"]>=r0*y["Rd"]; P(f"only beyond {r0} disc lengths",cut="h")
    for nm,h in (("gas profile not smoothed",E.ptable("raw")),("gas layer in full",E.layer()),("molecular gas 7 %",E.M("molecular gas 7 %")),("line of sight",E.los()),("gas beyond the last point",E.M("gas beyond the last point"))): P(nm+" corrected (action's size)",V={n:x["V"]*np.exp(-h(x,1.,None))})
    P("inner speeds rising 10 % faster (H-alpha side)",V={n:x["V"]*(1+.1*np.exp(-x["R"]/x["Rd"]))}); P("inner speeds 10 % lower (receding side)",V={n:x["V"]*(1-.1*np.exp(-(x["R"]/x["Rd"])**2/2))}); P("mass-to-light prior .3 dex",ml=.3)
