"""R2 red team on the settling cloud: simulated speeds for sets A, B and X (radii, errors, inclinations, beams and mass models of the real galaxies; no observed speed), truth = round relation, the action's field or the rule,
plus ordinary effects at factor f times their published size; analysed with the frozen test (s39_cand.judge's fits: a0, ripple factor, four nuisances per galaxy free for each law).
Set X is analysed as s39_x.py does it: class X points, no beam correction."""
import os,sys,json
H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path[:0]=[L,os.path.join(L,"D1_data_red_team")]; sys.dont_write_bytecode=True
import numpy as np, d1_core as D, d1_effects as E, s39_cand as K, s39_attack as AT, s39_settle as R
F,C,O,T=D.F,D.C,D.O,D.T; ORDF=O.ordfix("10"); SET={s:F.names(s) for s in "ABX"}; ZERO=lambda x:np.zeros_like(x["T"])
def mass(n):
    if n not in E._m:
        f=[p for p in (os.path.join(H,"parts",f"mass_{n}.npz"),os.path.join(L,"D1_data_red_team","parts",f"mass_{n}.npz")) if os.path.exists(p)][0]; z=np.load(f); E._m[n]={k:z[k] for k in z}
    return E._m[n]
E.mass=mass; _t={}
def memo(k,f):
    def g(x):
        if (k,x["n"]) not in _t: _t[k,x["n"]]=f(x)
        return _t[k,x["n"]]
    return g
FAM=AT.FAM; RULE=memo("rule",K.FIN["settling cloud"]); FIN={k:memo(k,f) for k,f in K.FIN.items()}; TT=memo("T",T); OO=memo("O",ORDF); MEM=[memo(m,R.settle(*m)) for m in FAM]
def base(n):
    if n not in D._c: x=F.NM[n]; D._c[n]=F.Gx(x,[TT(x),OO(x),RULE(x)],cls="SCUX")
    return D._c[n]
def motion(a,b):
    """random motion falling outward from a to b km/s; none where the published curve is already corrected for it (the frozen test leaves the term out there)"""
    f=E.decl(a,b); return lambda x,A,r:np.zeros(len(x["R"])) if x["n"] in O.DONE else f(x,A,r)
ONE={"molecular gas 7 %":E.M("molecular gas 7 %"),"helium and metals":E.M("helium and metals"),"thick gas solved in full":E.layer("h10"),"gas beyond the last point":E.M("gas beyond the last point"),"dispersion 16 to 6 km/s":motion(16,6),"line of sight through the layer":E.los(1.),"stars 1.5 x thicker":E.M("stars 1.5 x thicker"),"stars half as thick":E.M("stars half as thick"),"gradient -.02 (dwarf sign)":E.gradient(-.02),"gradient .055":E.gradient(.055),"gradient 0.005":E.gradient(.005)}
RND={"bars 20 %, 60 % of discs, random angle":E.bar(),"warps":E.warp(),"streaming 4.5 %":E.stream(),"gradient scatter .05":E.grad_scatter(),"distance and inclination":E.tot(E.scale("D",1.1),E.scale("i",1.1))}
LOW={"bars, 60 % of discs, all lowering by 10 %":E.bar(a=.1,share=.6,always=-1)}
NH=lambda r:(.11*np.exp(.5*r.normal()),r.uniform(.97,.995))
PUB=[ONE[k] for k in ("molecular gas 7 %","helium and metals","thick gas solved in full","gas beyond the last point","dispersion 16 to 6 km/s","line of sight through the layer","stars 1.5 x thicker")]+list(RND.values())
def halfbeam(f):
    """curves of classes C and X keep a share .5 f of their beam; above f = 2 the beam itself grows"""
    sc=min(1.,.5*f); w=max(1.,(f/2)**.5); d={}
    def b(x):
        if x["n"] not in d: P=dict(F.P[x["n"]]); s=P["scale"].copy(); k=np.isin(P["cls"],["C","X"]); s[k]=sc; P["scale"]=s; P["beam"]=np.where(k,P["beam"]*w,P["beam"]); d[x["n"]]=C.matrix(x,base(x["n"]).k,P)
        return d[x["n"]]
    return b
def curve(n,A,q,t,la,ln,B):
    g=base(n); s,c=g.B,g.c; g.B=None; g.c=np.ones(len(g.R),bool); v=g.curve(t,dict(la=la,A=A,q=[q,1.]))[0]; g.B,g.c=s,c
    if ln is not None: v=v*np.exp(np.clip(np.where(np.isfinite(ln),ln,0),-1,1)[g.k])
    b=g.B if B is None else B; return np.maximum(b[0]@v+b[1],1.) if b is not None else v
def speeds(sets,truth,seed,effs=(),f=1.,beam=None,q=.65,la=F.L0,noise="lane",nuis=True):
    """truth: 'round', 'action', 'rule'. seed None: no noise, no nuisances. Noise and nuisances have their own random stream, so sets with and without effects are paired"""
    A={"round":[0.,1.,0.],"action":[1.,1.,0.],"rule":[0.,1.,1.]}[truth]; m=float(truth=="action"); o={}
    for i,n in enumerate(SET[sets]):
        x=F.NM[n]; g=base(n); sd=0 if seed is None else seed; r=np.random.default_rng([9100+ord(sets),sd,i]); r2=np.random.default_rng([77+ord(sets),sd,i]); t=r.normal(size=4)*(nuis and seed is not None)
        ln=sum(f*e(x,m,r2) for e in effs) if len(effs) else None; M=curve(n,A,q,t,la,ln,None if beam is None else beam(x)); k=np.flatnonzero(g.k); z=r.normal(size=len(M)); V=np.full(len(x["V"]),50.)
        if seed is not None:
            e=x["e"][g.k]; s,c=NH(r2) if noise=="het" else C.LANE if noise=="lane" else noise; M=np.maximum(M+np.linalg.cholesky(np.diag(e**2+1e-9)+s*s*np.outer(M,M)*c**abs(k[:,None]-k[None]))@z,2.)
        V[k]=M; o[n]=V
    return o
def test(sets,V=None,z="clean",laws=None,gam=.03,size=False,cut=None):
    """gain of each law over the round relation, frozen test (the action first, as there: the noise matrix is built round half of its effect); returns name -> (gain, per galaxy)"""
    laws={"rule":RULE} if laws is None else laws; bk=dict(cls="X",blur=False) if sets=="X" else {}; kw=dict(q=None,nb=2); o={}
    S=F.build(SET[sets],tabs=[TT,ZERO,OO],V=V,cut=cut or K.ZON[z],gam=gam,**bk); r=F.fit(S,A=[0.,0.,1.],**kw)          # one table slot, refilled law by law: same numbers as separate builds, faster
    for k in ["action"]+list(laws):
        if k!="action":
            for g in S: g.E[1]=laws[k](g.x)[:,:,g.k]
        try: c=F.fit(S,A=[1.,0.,1.] if k=="action" else [0.,1.,1.],**kw)
        except np.linalg.LinAlgError: o[k]=(float("nan"),[]); continue
        o[k]=(r["f"]-c["f"],(np.array(r["each"])-np.array(c["each"])).tolist())
        if size and k=="rule": s=F.fit(S,A=[0.,None,1.],q=None,nb=200); i=s["keys"].index("A1"); o["size"]=(s["val"][i],s["err"][i])
    o["names"]=r["names"]; o["p"]=dict(la=r["p"]["la"],q=r["p"]["q"][0]); return o
