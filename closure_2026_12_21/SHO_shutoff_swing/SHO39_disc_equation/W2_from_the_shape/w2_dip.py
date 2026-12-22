"""W2: which galaxies make the dip near half a disc length (clean inside sample)? One template: a hat between 0.3 and 0.8 disc lengths (value 1 at 0.5). Gain galaxy by galaxy, then without the top ones, then by property."""
import w2_vars as v, numpy as np
F,W,O,C,T=v.F,v.W,v.O,v.C,v.T; N=F.names("A"); X=F.NM; cut=v.SAM["clean"]
hat=W.tabf(lambda x,i,j:np.interp(np.log(x["R"]/x["Rd"]),np.log([.3,.5,.8]),[0,1,0])); ord10=O.ord_("10")
def ft(g,**k): S=F.build(g,tabs=[T,hat,ord10],cut=cut,**k); b=F.fit(S,A=[0.,0.,1.],q=None,nb=2); r=F.fit(S,A=[0.,None,1.],q=None); return b,r
def out(l,b,r): print(f"{l:34s} dip in ln V {50*r['val'][1]:+.1f} +- {50*r['err'][1]:.1f} per cent, gain {b['f']-r['f']:.1f}, {r['n']} gal",flush=True)
b,r=ft(N); out("all",b,r); d=np.array(b["each"])-np.array(r["each"]); I=np.argsort(-d)
has=[n for n in N if (hat(X[n])[2,2][C.used(X[n])&cut(X[n])]>.2).any()]; print(len(has),"galaxies have a point in the dip")
for k in I[:8]: x=X[r["names"][k]]; print(f"   {x['n']:10s} {d[k]:+.1f}  D {x['D']:.1f} Mpc, inc {np.degrees(x['inc']):.0f}, Rd {x['Rd']:.2f}, bulge {x['b'].max()>0}, classes {sorted(set(F.P[x['n']]['cls'][x['R']<x['Rd']]))}, V at 2 Rd {np.interp(2*x['Rd'],x['R'],x['V']):.0f}")
for k in (1,3): dr=[r["names"][q] for q in I[:k]]; out(f"without the top {k}",*ft([n for n in N if n not in dr]))
out("no beam",*ft(N,blur=False)); out("no gradient",*ft(N,gam=0.)); out("with a bulge",*ft([n for n in N if X[n]["b"].max()>0])); out("no bulge",*ft([n for n in N if X[n]["b"].max()==0]))
