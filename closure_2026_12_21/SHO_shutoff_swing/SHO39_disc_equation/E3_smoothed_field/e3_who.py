"""which galaxies make the difference between the action's own T and the same effect for a smooth exponential disc (clean sample). No score is logged; same fits as e3_ceiling. python e3_who.py"""
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import e3_core as E,numpy as np,s39_try as Y
    Y.score=lambda *a,**k:None; import e3_ceiling as C
F=Y.F; f=C.table(E.fixed(0)); a=Y.one("clean",Y.T)["each"]; b=Y.one("clean",f)["each"]; d={n:b[n]-a[n] for n in a}; s=sorted(d,key=lambda n:-d[n]); v=np.array([d[n] for n in s])
print(f"gain of the smooth-disc shape over the action's own field, sum {v.sum():.1f}; galaxies better {np.sum(v>0)} worse {np.sum(v<0)}; without the largest three {v[3:].sum():.1f}, without the largest and smallest three {v[3:-3].sum():.1f}")
q=np.array([1,2,3,4,5])
for n in s[:7]+s[-4:]:
    x=F.NM[n]; k=F.C.used(x); R=x["R"][k]/x["Rd"]; g=np.maximum(x["g"][k],0)/np.maximum(x["g"]+x["d"]+x["b"],1e-9)[k]; h=lambda t:np.round(np.interp(q,R,t[2,2][k]/2,left=np.nan,right=np.nan),3)
    print(f"{n:12s} gain {d[n]:+6.1f} (own T against round {a[n]:+.1f}, smooth {b[n]:+.1f}) inc {np.degrees(x['inc']):.0f} last R/Rd {R[-1]:.1f} gas share of pull at the end {g[-1]:.2f} | T/2 at 1..5 Rd {h(x['T'])} smooth {h(f(x))}")
