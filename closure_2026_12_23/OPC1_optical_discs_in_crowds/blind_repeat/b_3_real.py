"""Real numbers: main table, rows, placebos, second route."""
from b_common import *
import sys,json
foot=sys.argv[1]; a0=A0[foot]; Q=samples(); cub=Cubes(); O={nm:prep(nm,q["t"],raw(nm,q["t"],a0)) for nm,q in Q.items()}
RAD=("fashi","alfalfa"); res={}
def three(nm,sel,lone=None,yk="y",O=O,comp=None):
    q=Q[nm]; y=np.where(np.isfinite(q[yk]),q[yk],0); L=q["lone"] if lone is None else lone; K=(q["comp"] if comp is None else comp)&~L; o=O[nm]
    return dict(b=fit(o,sel&L,[y],cub),s=fit(o,sel&(L|K),[K*1.,y],cub),a=fit(o,sel,[y],cub))
def show(lab,F,only=None):
    rad=[F[n] for n in RAD if n in F]; r={}; t=f"{lab:34s}"
    for k in "bsa":
        if rad: j=join([x[k] for x in rad]); r[k+"_rad"]=[j.val[0],j.err[0],j.n]; F["j"+k]=j
        if "optical" in F: f=F["optical"][k]; r[k+"_opt"]=[f.val[0],f.err[0],f.n]
    fs=([F["jb"]] if rad else [])+([F["optical"]["b"]] if "optical" in F else []); sc=([F_RAD] if rad else [])+([F_OPT] if "optical" in F else [])
    p=join(fs,0,sc); r["P"]=[p.val[0],p.err[0],wordP(p.val[0],p.err[0])]
    if rad: r["sword"]=wordS(*r["s_rad"][:2])
    for k in ("b_rad","b_opt","a_rad","a_opt","s_rad","s_opt"):
        t+=f" {k} {r[k][0]:+.4f}+-{r[k][1]:.4f}({r[k][2]})" if k in r else f" {k} --"
    print(t+f" | P {r['P'][0]:+.2f}+-{r['P'][1]:.2f} {r['P'][2]} | step: {r.get('sword','--')}",flush=True); res[lab]=r; return r
U={n:q["use"] for n,q in Q.items()}; D={n:q["t"].D.values for n,q in Q.items()}
ALL={n:three(n,U[n]) for n in Q}; show("main",dict(ALL))
for n in Q: print("   ",n," ".join(f"{k} {ALL[n][k].val[0]:+.4f} (cubes {ALL[n][k].ecube[0]:.4f}, shuffles {ALL[n][k].eshuf[0]:.4f}, n {ALL[n][k].n})" for k in "bsa"))
# second route: one matrix, normal equations by lstsq
for n in Q:
    o=O[n]; i=np.where(U[n]&Q[n]["lone"]&o.keep)[0]; sw=np.sqrt(o.w[i]); X=np.c_[Q[n]["y"][i],o.T[i]]
    X=X[:,np.abs(X).sum(0)>0]; nr=np.sqrt(((X*sw[:,None])**2).sum(0)); print("    second route",n,"b %+.5f against %+.5f"%(np.linalg.lstsq(X*sw[:,None]/nr,o.m[i]*sw,rcond=1e-9)[0][0]/nr[0],ALL[n]["b"].val[0]))
rad=lambda sel:{n:three(n,U[n]&sel(n)) for n in RAD}
show("optical left out",{n:ALL[n] for n in RAD}); show("optical alone",{"optical":ALL["optical"]})
show("FASHI alone",{"fashi":ALL["fashi"]}); show("ALFALFA alone",{"alfalfa":ALL["alfalfa"]})
show("radio tilt 60 to 80",{**rad(lambda n:(Q[n]["t"].tilt>=60).values),"optical":ALL["optical"]})
show("radio beyond 60 Mpc",{**rad(lambda n:D[n]>60),"optical":ALL["optical"]})
show("most crowded tenth out",{n:three(n,U[n]&(Q[n]["y"]<=np.percentile(Q[n]["y"][U[n]],90))) for n in Q})
show("lone by 0.75 Mpc",{n:three(n,U[n],~(Q[n]["r1000"]<.75)) for n in Q})
z=Q["optical"]["t"].z.values; show("optical z below 0.05",{**{n:ALL[n] for n in RAD},"optical":three("optical",U["optical"]&(z<.05))}); show("optical z above 0.05",{**{n:ALL[n] for n in RAD},"optical":three("optical",U["optical"]&(z>=.05))})
print("  placebos"); 
for s in ("near","far"):
    show("placebo y 25 Mpc "+s,{n:three(n,U[n]&Q[n]["use_"+s],yk="y_"+s) for n in Q}); show("  true y, same discs",{n:three(n,U[n]&Q[n]["use_"+s]) for n in Q})
print("  rows not on the page")
O2={}
for n in Q: o=S(); o.__dict__.update(O[n].__dict__); o.keep=np.ones(len(o.m),bool); O2[n]=o
show("no 3-spread cut",{n:three(n,U[n],O=O2) for n in Q})
W=np.load(os.path.join(HERE,"b_neighbours_wide_own.npz")); F={"optical":ALL["optical"]}
for n in RAD: Q[n]["y_w"]=ylog(nbar(D[n],W[n+"_cnt"],U[n])); F[n]=three(n,U[n],~(W[n+"_r1000"]<1),"y_w",comp=W[n+"_r500"]<.5)
show("own 2MRS entry out to 1000 km/s",F)
json.dump(res,open(os.path.join(HERE,f"b_3_real_{foot}.json"),"w"),indent=1)
