"""SYN24 grades by the frozen rules. python3 -B syn24_show.py -> syn24_return.out. Footings never pooled; kappa = 1/2 FITTED."""
import json,os,sys,io,contextlib
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); sys.path.insert(0,HERE+"/../SYN23_drift_with_halo")
from syn24_upper import lag
from scipy.optimize import brentq
OUT=[]
def say(t=""): print(t); OUT.append(t)
def get(p): return json.load(open(p)) if os.path.exists(p) else None
P=HERE+"/parts/"; Q=HERE+"/../SYN23_drift_with_halo/parts/"
MAIN=(32.,4.); OTHER={"Li":(24.0,3.8),"Yaaqib":(40.,7.),"Bystrom":(34.,10.6),"Brooks":(26.4,5.5)}          # as in SYN23
def word(v,e):
    z=(MAIN[0]-v)/np.hypot(MAIN[1],e); near=min(abs((a-v)/np.hypot(b,e)) for a,b in OTHER.values()); return "FAILS" if abs(z)>=3 and near>=2 else "STRAINED" if abs(z)>=2 else "MATCHES"
def spread(ft):
    g=lambda r:get(f"{Q}S_{ft}_{r}.json"); pr=lambda a,b:(g(a)["full"]-g(b)["full"])/2 if g(a) and g(b) else np.nan; m=g("main"); return float(np.sqrt(np.nansum([x*x for x in (pr("cl_hi","cl_lo"),pr("mw_hi","mw_lo"),pr("fast","slow"),(g("seed2")["full"]-m["full"]) if g("seed2") else np.nan)])))
def limits(x,v,e):
    """x: times, rising; v: drifts. Straight lines in log time -> largest time with FAILS, largest with STRAINED or worse, lowest-time word"""
    t=np.geomspace(x[0],x[-1],4001); y=np.interp(np.log(t),np.log(x),v); w=np.array([word(q,e) for q in y]); f=t[w=="FAILS"]; s=t[w!="MATCHES"]; return (f.max() if len(f) else None),(s.max() if len(s) else None),w[0]
def verdict(lo,first,up,free): return "CANNOT TELL (the free end fails)" if free=="FAILS" else "THE DRIFT DOES NOT LIMIT IT" if first!="FAILS" else "NO HOLDER WITH ONE RETURN TIME" if lo is None or lo>=up else "THE HOLDER MUST BE SLOW, WINDOW OPEN"
UP=brentq(lambda t:lag(t,.1)-.068,.05,200); num=lambda z:"none" if z is None else f"{z:.2f}"
say("SYN24. How fast may the thing act that holds a halo to the law? Drift of the disc, km/s, against 32 +- 4, with one return time tau"); say(f"Soft upper limit tau_up {UP:.2f} Gyr (lag 0.068 dex at 0.1 a0), the same on both footings; CFG763's line 3.47 Gyr")
for ft in ("canonical","alt"):
    g=lambda t:get(f"{P}{ft}_{t}.json"); S,H=get(f"{Q}S_{ft}_main.json"),get(f"{Q}H_{ft}_main.json"); e=spread(ft); R={t:g("t"+t) for t in ("0.1","0.3","1","3","10")}; X=[t for t in R if R[t]]
    say(); say(f"{ft}. Forecast error {e:.1f} km/s, from SYN23's free end"); show=lambda n,r:say(f"  {n:<26s} {r['full']:5.1f}  toward {r['toward'][0]:4.0f},{r['toward'][1]:4.0f}   line of sight {r['los']:5.1f}   plain {r['plain']:5.1f}   {word(r['full'],e):<9s} by distance "+" ".join(f"{v:.0f}" for v in r["bins"].values())+(f"   start {r['start'][0]:.0f} kpc, off {r['off'][0]:.1f} {r['off'][1]:.1f}" if "off" in r else ""))
    show("stiff end (SYN23 H)",H)
    for t in X: show(f"tau {t} Gyr",R[t])
    show("free end (SYN23 S)",S)
    for t in ("k0.5","k1","k2","k5","k10"):
        if g(t): show(f"own turns, k {t[1:]}",g(t))
    for t in ("i0.1","i1","i3"):
        if g(t): show(f"inside R_3, tau {t[1:]} Gyr",g(t))
    C={t:g("w"+t) for t in ("0.1","0.3","1","3","10")}
    for t in C:
        if C[t]: show(f"(c) whole, tau {t} Gyr",C[t])
    V={"g":"(g) gravity only","u":"far stars pushed too, ordinary matter takes it","y":"far stars pushed too, whole galaxy takes it"}; TS=("0.1","0.3","1","3","10"); hp=get(f"{Q}Hp_{ft}_main.json")
    if hp: show("H+ stiff, far stars too",hp)
    for k in V:
        for t in (("0.03",)+TS+("300",) if k=="g" else TS):
            if g(k+t): show(f"{k} {t} Gyr",g(k+t))
    for k in V:
        r=[g(k+t) for t in TS]
        if all(r): lo,st,first=limits([float(t) for t in TS]+[300.],[q["full"] for q in r]+[S["full"]],e); say(f"  {V[k].upper() if k=='g' else V[k]} (addendum {'A3, named there as the version for form B, corrected by A4' if k=='g' else 'A2'}): tau_low {num(lo)} Gyr, tau_strain {num(st)} Gyr -> {verdict(lo,first,UP,word(S['full'],e))}"); [say(f"      {n}: tau_low {num(l2[0])}, tau_strain {num(l2[1])} -> {verdict(l2[0],l2[2],UP,word(S[f2],e))}") for n,f2 in (("line of sight","los"),("plain fit","plain")) for l2 in [limits([float(t) for t in TS]+[300.],[q[f2] for q in r]+[S[f2]],e)] if k=="g"]
    ov=[t for t in TS if g("u"+t) and word(g("u"+t)["full"],e)=="FAILS"]
    if ov: say(f"      far stars pushed too, ordinary matter takes it: comes out too HIGH and FAILS at tau {', '.join(ov)} Gyr; the rule's word looks at 0.1 Gyr only and misleads here")
    for k,n in (("h","own turns, gravity only, k"),("j","inside R_3, gravity only, all other tracers take the push, tau")):
        for t in ("0.03","0.1","0.3","0.5","1","2","5"):
            if g(k+t): show(f"{n} {t}",g(k+t))
    TM=("0.03","0.1","0.3","1","3"); [show(f"(m) form B, tau {t} Gyr",g("m"+t)) for t in TM if g("m"+t)]
    r=[g("m"+t) for t in TM]
    if all(r):
        for n,k in (("main fit","full"),("line of sight","los"),("plain fit","plain")): lo,st,first=limits([float(t) for t in TM]+[300.],[q[k] for q in r]+[S[k]],e); w1=word(g("m0.1")[k],e); say(f"  (M) FORM B'S RULES 1, 3 AND 6 (addendum A4, the closing word for form B), {n}: at 0.1 Gyr {w1}, at 0.03 Gyr {first}; fails below {num(lo)}, strained below {num(st)} Gyr -> {verdict(lo,w1,UP,word(S[k],e))}")
    if g("g300"): say(f"      (g) at tau 300 Gyr differs from the free end by {abs(g('g300')['full']-S['full']):.1f} (line 1.5)"+(f"; at 0.03 Gyr from the pinned stiff ball of SYN23 by {g('g0.03')['full']-H['full']:+.1f}" if g("g0.03") else ""))
    a,b=g("t0.03"),g("t300"); T1=[abs(a["full"]-H["full"]) if a else np.nan,abs(b["full"]-S["full"]) if b else np.nan]; say(f"  T1 ends: tau 0.03 differs from the stiff end by {T1[0]:.1f} (line 3), tau 300 from the free end by {T1[1]:.1f} (line 1.5) -> {'PASS' if T1[0]<3 and T1[1]<1.5 else 'not run' if np.isnan(T1).any() else 'FAIL'}")
    for t in ("t1","k1","w1","g1","g0.1","h1","j0.3","m1","m0.1"):
        q=get(f"{P}alone_{ft}_{t}.json")
        if q: say(f"  T2 alone, {t}: largest drift {max(q['drift'])}, mass over start at the end {q['mass_ratio'][-1]} -> {'PASS' if q['passes'] else 'FAIL'}")
    A=[r for r in list(R.values())+[g(t) for t in ("k0.5","k1","k2","k5","k10","i0.1","i1","i3","t0.03","t300","w0.1","w0.3","w1","w3","w10","w0.03","w300")]+[g(k+t) for k in "guyhjm" for t in ("0.03","0.1","0.3","1","3","10","300")] if r]
    if A: say(f"  T3 books: momentum off by at most {max(r['momentum'] for r in A):.3f}, centre of mass by {max(r['centre_of_mass'] for r in A):.3f} (line 0.03)")
    d=[g(t)["full"] for t in ("t1","t1_s2","t1_s3") if g(t)]; d4=[g(t)["full"] for t in ("t1_quarter","t1_q2","t1_q3") if g(t)]
    if len(d)==3 and len(d4)==3: say(f"  T4 with three random draws each, tau 1: all tracers {np.mean(d):.1f} ({', '.join(f'{x:.1f}' for x in d)}), a quarter {np.mean(d4):.1f} ({', '.join(f'{x:.1f}' for x in d4)}): apart by {np.mean(d4)-np.mean(d):+.1f} (line 2)")
    if g("t1"): say("  T4 grain at tau 1: "+", ".join(f"{n} {g('t1_'+n)['full']-g('t1')['full']:+.1f}" for n in ("quarter","half") if g("t1_"+n))+" (line 2)")
    cw=None
    if all(C.values()): lo,st,first=limits([float(t) for t in C]+[300.],[q["full"] for q in C.values()]+[S["full"]],e); cw=verdict(lo,first,UP,word(S["full"],e)); say(f"  (c) WHOLE GALAXY takes the opposite change (addendum A1, added after two rows had been seen): tau_low {num(lo)} Gyr, tau_strain {num(st)} Gyr -> {cw}")
    if len(X)<5: say("  main rows still missing"); continue
    x=[float(t) for t in X]; W={}
    for fit in ("full","los","plain"):
        lo,st,first=limits(x+[300.],[R[t][fit] for t in X]+[S[fit]],e); W[fit]=verdict(lo,first,UP,word(S[fit],e)); say(f"  {dict(full='WORD',los='line of sight',plain='plain fit')[fit]}: tau_low {num(lo)} Gyr, tau_strain {num(st)} Gyr -> {W[fit]}")
    r=[g(t) for t in ("k0.5","k1","k2","k5","k10")]
    if all(r): lo,st,first=limits([.5,1,2,5,10],[q["full"] for q in r],e); W["own turns"]=(W["full"] if first=="FAILS" else "THE DRIFT DOES NOT LIMIT IT"); say(f"  (a) own turns: fails up to k {num(lo)}, strained up to k {num(st)}; October's settling equation has k 0.5 to 2 -> {', '.join(f'k {t} '+word(q['full'],e) for t,q in zip(('0.5','1','2','5','10'),r))}")
    r=[g(t) for t in ("i0.1","i1","i3")]
    if all(r): lo,st,first=limits([.1,1,3,300],[q["full"] for q in r]+[S["full"]],e); W["inside R_3"]=verdict(lo,first,UP,word(S["full"],e)); say(f"  (b) only what lives inside R_3 is called back: tau_low {num(lo)} Gyr, tau_strain {num(st)} Gyr -> {W['inside R_3']}")
    main=W["full"]; frag=[{"los":"line of sight","plain":"plain fit"}.get(n,n) for n,w in W.items() if w!=main]; say("  "+("FRAGILE: "+", ".join(frag) if frag else "no side version turns the word"))
open(HERE+"/syn24_return.out","w").write("\n".join(OUT)+"\n")
