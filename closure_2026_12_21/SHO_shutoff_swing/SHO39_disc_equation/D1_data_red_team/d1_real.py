"""D1: the two real set-A numbers when a suspect is corrected in the prediction, or the galaxies it touches are dropped. python3 d1_real.py FIRST LAST | print"""
import sys,json,os,time,numpy as np,d1_core as D,d1_effects as E
F,C,Y,N,NM=D.F,D.C,D.Y,D.N,D.F.NM; z0=np.random.default_rng(0)
V0=C.LANE; ONLY=lambda f:[n for n in N if f(NM[n])]
def corr(eff,A=0.):
    """divide the effect out of the observed speeds (before the beam, first order)"""
    return {n:NM[n]["V"]*np.exp(-np.where(np.isfinite(e:=eff(NM[n],A,z0)),e,0)) for n in N}
def withrd(f,k):
    s={n:NM[n]["Rd"] for n in N}
    try:
        for n in N: NM[n]["Rd"]=s[n]*f
        return D.ana(**k)
    finally:
        for n in N: NM[n]["Rd"]=s[n]
def withnoise(nz,k,byR=None):
    old=F.Gx.white
    def white(s,_=None):
        if byR: s.lag0=s.lag; r=s.R[s.c]/byR/s.x["Rd"]; s.lag=abs(r[:,None]-r[None])
        old(s,nz)
        if byR: s.lag=s.lag0
    F.Gx.white=white
    try: return D.ana(**k)
    finally: F.Gx.white=old
eff=lambda f:(lambda:D.ana(V=corr(f),nb=600)); effA=lambda f:(lambda:D.ana(V=corr(f,1.),nb=600)); gal=lambda f:(lambda:D.ana(gal=ONLY(f),nb=600)); bk=lambda **b:(lambda:D.ana(build=b,nb=600)); K=dict(nb=600); npt=lambda x:int((C.used(x)&np.isin(F.P[x["n"]]["cls"],list("SCU"))).sum()); hi=lambda x:F.P[x["n"]]["opt"].any(); hR=lambda x:np.median((E.height(x)/x["R"])[x["R"]>=min(2*x["Rd"],x["R"][-1])])
L=[("as quoted",lambda:D.ana(nb=600)),("ripple factor 1",lambda:D.ana(q=1.,nb=600)),("ripple factor .65",lambda:D.ana(q=.65,nb=600)),("ripple factor .3",lambda:D.ana(q=.3,nb=600)),("ripple width .25",bk(w=.25)),("ripple width 1",bk(w=1.)),
("canonical a0",lambda:D.ana(la=F.L0,nb=600)),("alt a0",lambda:D.ana(la=F.LALT,nb=600)),
("molecular gas 7 % corrected",eff(E.M("molecular gas 7 %"))),("molecular gas 16 % corrected",eff(E.M("molecular gas 16 %"))),("helium and metals corrected",eff(E.M("helium and metals"))),("HI mass +10 %",eff(E.M("gas mass +10 %"))),
("gradient 0",bk(gam=0.)),("gradient .055",bk(gam=.055)),("gradient -.02",bk(gam=-.02)),("gradient .1",bk(gam=.1)),
("stars 1.5 x thicker",eff(E.M("stars 1.5 x thicker"))),("stars half as thick",eff(E.M("stars half as thick"))),("gas layer in full, round",eff(E.layer())),("gas layer in full, action",effA(E.layer())),("gas layer twice as thick in full, action",effA(E.layer("2h"))),
("gas beyond the last point, round",eff(E.M("gas beyond the last point"))),("gas beyond the last point, action",effA(E.M("gas beyond the last point"))),("gas profile not smoothed",effA(E.ptable("raw"))),
("dispersion falling 16 to 6",eff(E.decl(16,6))),("no random-motion term",eff(E.rnd(None,None))),("7 already corrected for random motion",eff(E.four)),("line of sight through the layer",eff(E.los())),
("inner speeds +4.5 % inside 1.3 lengths",eff(E.bar(a=.045,share=2,always=-1))),
("external field .0061",eff(E.efe(.0061))),("external field .02",eff(E.efe(.02))),
("corrected curves half smeared",None),("no blur",bk(blur=False)),("mass-to-light prior .2 dex",bk(ml=.2)),("mass-to-light prior .05 dex",bk(ml=.05)),
("disc length x .8",lambda:withrd(.8,K)),("disc length x 1.25",lambda:withrd(1.25,K)),
("noise .08",lambda:withnoise((.08,.98),K)),("noise .25",lambda:withnoise((.25,.98),K)),("noise r .9",lambda:withnoise((.155,.9),K)),("noise r .95",lambda:withnoise((.155,.95),K)),("noise r .995",lambda:withnoise((.155,.995),K)),("noise by radius, exp(-dR / 5 lengths)",lambda:withnoise((.10,np.exp(-1.)),K,5.)),("noise by radius, exp(-dR / 15 lengths)",lambda:withnoise((.155,np.exp(-1.)),K,15.)),
("without points-poor galaxies (< 8)",gal(lambda x:npt(x)>=8)),("without galaxies of over 40 points",gal(lambda x:npt(x)<=40)),
("without UGC 731",gal(lambda x:x["n"]!="UGC00731")),("without V < 80 km/s",gal(lambda x:x["V"].max()>=80)),("only V < 120 km/s",gal(lambda x:x["V"].max()<120)),("without thick layers, h/R > .1 outside",gal(lambda x:hR(x)<.1)),
("inclination 30 to 65 only",gal(lambda x:E.deg(x)<=65)),("inclination over 65 only",gal(lambda x:E.deg(x)>65)),("inclination 45 to 80",gal(lambda x:45<=E.deg(x)<=80)),
("without points beyond 4.6 lengths (warps)",None),("without points beyond 6 lengths",None),("without points inside 1.3 lengths (bars)",None),("beyond from 2.5",None),("beyond from 3",None),("sharp points only",bk(cls="S")),("corrected points only",bk(cls="C")),("not corrected and sharp",bk(cls="SU")),("without Ursa Major",gal(lambda x:"VS01" not in x["refs"])),("without Swaters",gal(lambda x:"Sw09" not in x["refs"])),
("distance error under 20 %",gal(lambda x:x["sD"]<=.2))]
def cutrun(lo=0,hi=1e9,b=2.):
    s=dict(D.SAM); r={}
    for z in ("clean","beyond"):
        D.SAM[z]=(lambda c:(lambda x:c(x)&(x["R"]>=lo*x["Rd"])&(x["R"]<hi*x["Rd"])))(s[z] if z=="clean" else (lambda x:x["R"]>=b*x["Rd"])); r.update(D.ana(sams=(z,),nb=600))
    D.SAM.update(s); return r
def half():
    [D.base(n) for n in N]; b=E.beamfac(.5); o=F.beam; F.beam=lambda x,k:b(x)
    try: return D.ana(nb=600)
    finally: F.beam=o
SP={"corrected curves half smeared":half,"without points beyond 4.6 lengths (warps)":lambda:cutrun(hi=4.6),"without points beyond 6 lengths":lambda:cutrun(hi=6),"without points inside 1.3 lengths (bars)":lambda:cutrun(lo=1.3),"beyond from 2.5":lambda:cutrun(b=2.5),"beyond from 3":lambda:cutrun(b=3)}
G=os.path.join(D.HERE,"parts","real.json")
if __name__=="__main__":
    o=json.load(open(G)) if os.path.exists(G) else {}
    if sys.argv[1]!="print":
        for n,f in L[int(sys.argv[1]):int(sys.argv[2])]:
            if n in o: continue
            try: o[n]=(f or SP[n])()
            except np.linalg.LinAlgError: print("no fit",n); continue
            json.dump(o,open(G,"w")); D.log([(z,*v["A"],f"q {v['q'][0]:.2f} a0 {np.exp(v['la'][0])*1e10:.2f}, {v['n']} gal {v['pts']} pts, -2lnL {v['f']:.1f}") for z,v in o[n].items()],"real set A",n)
    else:
        for n,_ in L:
            if n in o: print(f"{n:46s}"+"  |  ".join(f"{z} {v['A'][0]:+.2f} +- {v['A'][1]:.2f} q {v['q'][0]:+.2f} a0 {np.exp(v['la'][0])*1e10:.2f} n {v['n']}/{v['pts']} f {v['f']:.0f}" for z,v in o[n].items()))
