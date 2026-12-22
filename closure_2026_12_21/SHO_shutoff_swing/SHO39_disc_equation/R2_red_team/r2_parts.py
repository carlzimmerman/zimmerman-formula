"""R2 question 2: which part of the rule carries the gain. r2_parts.py A (real set A: the rule taken apart, ordinary templates) | sim (the same on simulated set A) | gal (frozen rule only: gain by galaxy and by radius, sets A B X)
Ordinary templates have no free size: they are the change of ln V computed from published effects with the round relation true."""
import r2_core as Q,r2_sim as M,json,sys,os,numpy as np
from multiprocessing import get_context
F,R,T=Q.F,Q.R,Q.TT; E=R.E; w=lambda q,r:R.FORM["sq"](R.torb(q,r)/.02); cl=lambda q,r:q["gN"]+R.CLOUD["s"](q,r)
def add(f,g): return lambda x:f(x)+g(x)
def dip(depth=.10,at=.5,wd=.35): return lambda x:np.broadcast_to(-2*depth*np.exp(-np.log(x["R"]/x["Rd"]/at)**2/2/wd**2),x["T"].shape).copy()
def eff(effs,f=1.):
    """published effects as a table: twice the change of ln V, round relation true"""
    return lambda x:np.broadcast_to(2*f*np.clip(np.nan_to_num(sum(e(x,0.,np.random.default_rng(0)) for e in effs)),-.5,.5),x["T"].shape).copy()
OUT=E.tab(lambda q,r:w(q,r)*E.rnd(q)+(1-w(q,r))*cl(q,r)); INS=E.tab(lambda q,r:w(q,r)*q["act"]+(1-w(q,r))*E.rnd(q)); FLIP=E.tab(lambda q,r:(1-w(q,r))*q["act"]+w(q,r)*cl(q,r))
DET=[Q.ONE[k] for k in ("molecular gas 7 %","helium and metals","thick gas solved in full","gas beyond the last point","dispersion 16 to 6 km/s","line of sight through the layer","stars 1.5 x thicker")]; PUS=M.PUSH[:5]
LAW={"full rule":Q.RULE,"action inside, round relation outside":INS,"round relation inside, round cloud outside":OUT,"dip of 10 % at half a length, round relation outside":dip(),"dip of 10 %, round cloud outside":add(dip(),OUT),"published effects (fixed)":eff(DET),"effects pushed for the rule (fixed)":eff(PUS),"published effects + full rule":add(eff(DET),Q.RULE),"pushed effects + full rule":add(eff(PUS),Q.RULE),"pushed effects x 2":eff(PUS,2.),"pushed effects x 3":eff(PUS,3.),"round cloud alone":Q.FIN["round cloud"]}
LAW={k:Q.memo(k,f) for k,f in LAW.items()}; ZN=("clean","clean inside","beyond")
def real(z): return z,Q.test("A",z=z,laws=LAW)
def sim(a):
    t,k=a; return a,{n:v[0] for n,v in Q.test("A",Q.speeds("A",t,k),laws={n:LAW[n] for n in list(LAW)[:5]}).items() if n not in ("names","p")}
def bins(s,z="clean"):
    """frozen rule: each galaxy's gain split over its points by whitened residuals, inner points first; the rest (nuisances, volume term) is kept apart"""
    bk=dict(cls="X",blur=False) if s=="X" else {}; S=F.build(Q.SET[s],tabs=[T,Q.RULE,Q.OO],cut=Q.K.ZON[z],**bk); o=[]; kw=dict(q=None,nb=2); P=[F.fit(S,A=A,**kw)["p"] for A in ([0.,0.,1.],[0.,1.,1.])]
    e=[[(g.inner(p)[0]**2,g.eval(p,[1])[0]) for g in S] for p in P]; ed=[0,.35,.7,1,2,4,7,99]; b=np.zeros(8); n=np.zeros(8,int)
    for g,a,c in zip(S,*e):
        d=a[0]-c[0]; i=np.digitize(g.R[g.c]/g.x["Rd"],ed)-1; np.add.at(b,i,d); np.add.at(n,i,1); b[7]+=a[1]-c[1]-d.sum(); o.append((g.x["n"],a[1]-c[1],len(d)))
    return s,ed,b,n,o
if __name__=="__main__":
    m=sys.argv[1]; q=os.path.join(Q.H,"parts",f"parts_{m}.json")
    with get_context("fork").Pool(3) as p:
        if m=="A":
            r=dict(p.imap_unordered(real,ZN,chunksize=1)); json.dump(r,open(q,"w"))
            for k in ["action"]+list(LAW): print(f"{k:52s}"+" | ".join(f"{z} {r[z][k][0]:+6.1f} ({sum(sorted(r[z][k][1])[:-3]):+6.1f} w/o best 3)" if r[z][k][1] else f"{z} no fit" for z in ZN))
        elif m=="sim":
            J=[(t,k) for t in ("round","action","rule") for k in range(101,113)]; r=dict(p.imap_unordered(sim,J))
            for k in ["action"]+list(LAW)[:5]: print(f"{k:52s}"+" | ".join(f"truth {t}: {np.mean(v):+6.1f} ({min(v):+.0f} to {max(v):+.0f})" for t in ("round","action","rule") for v in [[r[t,i][k] for i in range(101,113)]]))
        else:
            r=list(p.imap(bins,"ABX")); G={s:o for s,_,_,_,o in r}; json.dump(G,open(q,"w"))
            for s,ed,b,n,o in r:
                print(f"SET {s}: total {b.sum():+.1f}; by R/Rd (points): "+"  ".join(f"{ed[i]:g}-{ed[i+1]:g}: {b[i]:+.1f} ({n[i]})" for i in range(7))+f"  rest {b[7]:+.1f}"); o=sorted(o,key=lambda v:-v[1]); print("   most gained:",", ".join(f"{a} {v:+.1f}" for a,v,_ in o[:12])); print("   most lost:",", ".join(f"{a} {v:+.1f}" for a,v,_ in o[:-9:-1]))
