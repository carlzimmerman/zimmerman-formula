"""SYN23 grades by the frozen rules. python3 -B syn23_show.py -> syn23_drift.out. Footings never pooled; kappa = 1/2 FITTED."""
import json,os,glob
import numpy as np
P=os.path.dirname(os.path.abspath(__file__))+"/parts/"; OUT=[]
def say(t=""): print(t); OUT.append(t)
def get(n): return json.load(open(P+n+".json")) if os.path.exists(P+n+".json") else None
MAIN=(32.,4.); OTHER={"Li et al. 2026, 50-120 kpc":(24.0,3.8),"Yaaqib et al. 2024, beyond 50":(40.,7.),"Bystrom et al. 2025, beyond 50":(34.,10.6),"Brooks et al. 2025, beyond 50, model-based":(26.4,5.5)}
LI={"50-60":(18.1,3.6),"60-80":(20.0,4.4),"80-120":(44.0,5.4)}
def word(v,e):
    z=(MAIN[0]-v)/np.hypot(MAIN[1],e); zo={k:(a-v)/np.hypot(b,e) for k,(a,b) in OTHER.items()}; near=min(zo,key=lambda k:abs(zo[k]))
    return ("FAILS" if abs(z)>=3 and abs(zo[near])>=2 else "STRAINED" if abs(z)>=2 else "MATCHES"),z,zo,near
say("SYN23. Drift of the Milky Way's disc against halo stars at 40 to 120 kpc, km/s, when cold dark energy carries momentum. Measured 32 +- 4.")
say(); say("Checks")
for ft in ("canonical","alt"):
    k=get("k1_"+ft)
    if k: say(f"  K1 {ft}: galaxy alone 3 Gyr, largest drift {max(k['drift'])}, cold mass inside 20, 50, 100, 200 kpc at the end over the start {k['mass_ratio'][-1]} -> {'PASS' if k['passes'] else 'FAIL'}")
k=get("k2")
if k and "mean" in k: o,w=k["syn22_speeds"],k["own_speeds"]; say(f"  K2 textbook halos that bend, SYN22's starting speeds, four draws: {k['mean'][0]:.1f} (scatter {k['scatter'][0]:.1f}), line of sight {k['mean'][1]:.1f} ({k['scatter'][1]:.1f}); SYN22's grid program, one draw: 28.1, 31.7; line 3 -> {'PASS' if k['passes'] else 'FAIL'}. With this program's own speeds {w['full']:.1f}, {w['los']:.1f}: a ball cut that sharply cannot be settled (cold mass inside 100 kpc at the end {w['mass_inside_100_end_over_start']:.2f} of the start; {o['mass_inside_100_end_over_start']:.2f} with SYN22's speeds)")
k=get("k2stiff")
if k: r=k["repeat"]; say(f"  K2 stiff textbook balls, plain fit {r.get('plain',float('nan')):.1f} (blind repeat of SYN22, same fit, 2.7 +- 1.0); main fit {r['full']:.1f} -> {'PASS' if k['passes'] else 'FAIL'}")
for ft in ("canonical","alt"):
    m=get(f"S_{ft}_main")
    if not m: continue
    say(f"  K3 {ft}: momentum lost, share of the Clouds' own, main {m['momentum']:.3f}, largest of all rows {max(json.load(open(f))['momentum'] for f in glob.glob(P+f'S_{ft}_*.json')):.3f} (line 0.03)")
    say(f"  K4 {ft}: "+", ".join(f"{t} {q['full']-m['full']:+.1f}" for t,q in ((t,get(f"S_{ft}_{t}")) for t in ("quarter","order6","halfstep")) if q)+" (line 2)")
SIDE=("alone","stream","rc","beta","far","r3","wide","mw250","inside")
NAME=dict(alone="Clouds alone 3.2e9",stream="Clouds plus Stream 6.73e9",rc="Milky Way's mass from its curve",beta="stars on more radial orbits",far="start 1.3 times farther out",r3="Clouds' halo only to R_3",wide="Clouds' halo to twice r_t",mw250="Milky Way's halo to 250 kpc",inside="only what lies inside R_3")
for rd,title in (("S","S, streams: the halos bend"),("H","H, held: each halo one stiff ball")):
    for ft in ("canonical","alt"):
        g=lambda r:get(f"{rd}_{ft}_{r}"); m=g("main")
        if not m: continue
        v=m["full"]; pr=lambda a,b:(abs(g(a)["full"]-g(b)["full"])/2 if g(a) and g(b) else float("nan")); e=dict(clouds=pr("cl_hi","cl_lo"),mw=pr("mw_hi","mw_lo"),speed=pr("fast","slow"),start=abs(g("seed2")["full"]-v) if g("seed2") else float("nan")); err=float(np.sqrt(np.nansum([x*x for x in e.values()]))); w,z,zo,near=word(v,err)
        say(); say(f"{title}. {ft}"); say(f"  forecast {v:.1f} +- {err:.1f} ("+", ".join(f"{a} {b:.1f}" for a,b in e.items())+f"); toward {m['toward'][0]:.0f}, {m['toward'][1]:.0f}; line of sight {m['los']:.1f}; plain fit {m['plain']:.1f}")
        say("  "+(f"start {m['start'][0]:.0f} kpc, {m['ends']['t']/1000:.2f} Gyr ago; closest {m['ends']['low']:.1f}; speeds today off by {m['off'][0]:.1f}, {m['off'][1]:.1f}; Clouds' halo cut at {m['info']['cut']:.0f} kpc, {m['info']['cold'][1]:.3g} Msun at the start, {m['clouds_mass_inside_33_50_100'][1]:.3g} left inside 50 kpc" if rd=="S" else f"start {m['start'][0]:.0f} kpc, {m['time']/1000:.2f} Gyr ago; masses {m['masses'][0]:.3g}, {m['masses'][1]:.3g}"))
        say("  by distance: "+", ".join(f"{a} {b:.0f}" for a,b in m["bins"].items())+"; Li et al.: "+", ".join(f"{a} {b[0]:.0f}+-{b[1]:.0f}" for a,b in LI.items())+f"; DR4, model-based, 100 kpc: 44 to 49")
        say(f"  WORD {w}: z {z:+.1f} on 32 +- 4; others "+", ".join(f"{k.split(' et')[0]} {q:+.1f}" for k,q in zo.items()))
        frag=[]
        for r in SIDE:
            q=g(r)
            if not q: 
                if not (rd=="S" and r=="inside") and not (rd=="H" and r=="far"): say(f"     {NAME[r]}: not run")
                continue
            a=word(q["full"],err); say(f"     {NAME[r]}: {q['full']:.1f}, z {a[1]:+.1f} -> {a[0]}"+(f"   (speeds today off by {q['off'][0]:.0f}, {q['off'][1]:.0f}: outside the 4 km/s asked for)" if "off" in q and max(map(abs,q["off"]))>4 else "")); frag+=[NAME[r]] if a[0]!=w else []
        for n,x in (("line of sight",m["los"]),("plain fit (added after the freeze)",m["plain"])): a=word(x,err); say(f"     {n}: {x:.1f}, z {a[1]:+.1f} -> {a[0]}"); frag+=[n] if a[0]!=w else []
        say(f"  {'FRAGILE: '+', '.join(frag) if frag else 'no side version changes the word'}")
say(); say("Addendum A2, after the results: H+, the far stars take the push that keeps the disc in the middle of its stiff ball")
for ft in ("canonical","alt"):
    g=lambda r:get(f"Hp_{ft}_{r}"); m=g("main")
    if m: pr=lambda a,b:abs(g(a)["full"]-g(b)["full"])/2; err=float(np.sqrt(pr("cl_hi","cl_lo")**2+pr("mw_hi","mw_lo")**2+pr("fast","slow")**2+(g("seed2")["full"]-m["full"])**2)); w=word(m["full"],err); say(f"  {ft}: {m['full']:.1f} +- {err:.1f}, line of sight {m['los']:.1f}, plain {m['plain']:.1f}, toward {m['toward'][0]:.0f}, {m['toward'][1]:.0f}; z {w[1]:+.1f} -> {w[0]}; Clouds plus Stream {g('stream')['full']:.1f}, alone {g('alone')['full']:.1f}; by distance "+", ".join(f"{a} {b:.0f}" for a,b in m["bins"].items()))
open(os.path.dirname(P[:-1])+"/syn23_drift.out","w").write("\n".join(OUT)+"\n")
