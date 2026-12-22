"""HFL2, after the fact, decides nothing: how the flattening should change with distance, for every law, and what Euclid's red points say when cut in two. python3 hfl2_radius.py TABLES2.npz HFL1_TABLES.npz
Unit: the halo's stretch over the starlight's (f), measured locally: a halo with the same axis ratio at all distances has the same f at all distances."""
import sys,os,runpy; import numpy as np
T2,T1=sys.argv[1:3]; HERE=os.path.dirname(os.path.abspath(__file__)); D1=os.path.join(HERE,"../HFL1_halo_flattening"); sys.path.insert(0,D1); sys.path.insert(0,HERE)
sys.argv=["x",T1]; import hfl1_predict as P1
sys.argv=["x",T2,"x"]; import hfl2_predict as P2
import hfl1_template as TP
B=TP.load(); RR=np.array([45.,70.,100.,150.,230.]); LAWS=["FLAT-A","ROUND"]+P2.LAW
def sig(n,z,m,foot,r): return P1.model("red",z,m,foot,r)[P1.LAW[n],0] if n in P1.LAW else P2.model("red",z,m,foot,r)[P2.LAW.index(n),0]
def part(S,lo,hi):
    """S(z,m) -> weighted f between lo and hi kpc/h, all red cells"""
    v=[];e=[]
    for z in range(3):
        for m in range(3): b=B["red",z,m]; k=b["ok"]&(b["r"]>=lo)&(b["r"]<hi); w=k/b["e"]**2; q=(w*b["T"]**2).sum(); s=np.where(b["ok"],S(z,m),0); v.append((w*s*b["T"]).sum()/q); e.append(q**-.5)
    return TP.comb(v,e)
CUT=[(40,95),(95,250)]; print("red cells, points between 40 and 250 kpc/h, cut at 95 kpc/h (141 kpc)")
d=[part(lambda z,m:B["red",z,m]["s"],*c) for c in CUT]; print("measured f inside %.3f +- %.3f, outside %.3f +- %.3f; outside over inside %.2f +- %.2f"%(*d[0],*d[1],d[1][0]/d[0][0],d[1][0]/d[0][0]*np.hypot(d[1][1]/d[1][0],d[0][1]/d[0][0])))
for z in (None,):
    for foot in ("canonical","alt"):
        for n in LAWS:
            p=[part(lambda z,m:sig(n,z,m,foot,B["red",z,m]["r"]),*c)[0] for c in CUT]; loc=[]
            for m in range(3):
                b=B["red",1,m]; t=TP.nfw(10**b["lm"],b["z"],RR)[1]*RR/1e3; loc.append(sig(n,1,m,foot,RR)/t)
            k=(d[0][0]*p[0]/d[0][1]**2+d[1][0]*p[1]/d[1][1]**2)/(p[0]**2/d[0][1]**2+p[1]**2/d[1][1]**2)
            print(f"{foot:9s} {n:9s} law inside {p[0]:.3f} outside {p[1]:.3f}, outside over inside {p[1]/p[0]:.2f} | local f at",RR.astype(int),"kpc/h, z 0.5, by mass:"," | ".join(" ".join(f"{x:.3f}" for x in l) for l in loc))
# power law: template times (r/100 kpc/h)^-p with free height, all red points
ps=np.linspace(-1.5,3,451); c2=[]
for p in ps:
    n=q=0; 
    for z in range(3):
        for m in range(3): b=B["red",z,m]; w=b["ok"]/b["e"]**2; U=b["T"]*(b["r"]/100)**-p; s=np.where(b["ok"],b["s"],0); n+=(w*s*U).sum(); q+=(w*U*U).sum()
    c2.append(sum((((np.where(B["red",z,m]["ok"],B["red",z,m]["s"],0)-n/q*B["red",z,m]["T"]*(B["red",z,m]["r"]/100)**-p*B["red",z,m]["ok"])/B["red",z,m]["e"])**2)[B["red",z,m]["ok"]].sum() for z in range(3) for m in range(3)))
c2=np.array(c2); i=c2.argmin(); ok=ps[c2<c2[i]+1]; print(f"measured f falling as distance to the power -p, one height for all red cells: p = {ps[i]:.2f} (+{ok[-1]-ps[i]:.2f} -{ps[i]-ok[0]:.2f}), chi2 {c2[i]:.1f} against {c2[abs(ps).argmin()]:.1f} for p = 0; points {sum(B['red',z,m]['ok'].sum() for z in range(3) for m in range(3))}")
# how much of the fading hangs on what is least known (stars, sizes, outer light)
VAR=[dict(ups=1.7),dict(ups=.8),dict(dsize=.1),dict(dsize=-.1),dict(mode="vdw"),dict(var="n6"),dict(var="n2.5"),dict(var="out1.5"),dict(var="out0.7"),dict(qm=.60),dict(qm=.75),dict(dm=.1),dict(dm=-.1),"seen"]
def sv(n,z,m,foot,r,v):
    M=P1 if n in P1.LAW else P2; l=P1.LAW[n] if n in P1.LAW else P2.LAW.index(n); return M.seen(z,m,foot,r)[l] if v=="seen" else M.model("red",z,m,foot,r,**v)[l,0]
for foot in ("canonical","alt"):
    for n in LAWS:
        q=[]
        for v in VAR: p=[part(lambda z,m:sv(n,z,m,foot,B["red",z,m]["r"],v),*c)[0] for c in CUT]; q.append(p[1]/p[0])
        print(f"{foot:9s} {n:9s} outside over inside in 14 variants: {min(q):.2f} to {max(q):.2f}")
