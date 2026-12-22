"""SYN22: grades by the frozen rules. python3 -B syn22_show.py -> syn22_lmc.out, syn22_live.out"""
import json,glob,os,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); J=lambda n:(lambda p:json.load(open(p)) if os.path.exists(p) else None)(f"{H}/parts/{n}.json")
MEAS=[("Petersen and Penarrubia 2021, 40-120 kpc (primary)",32.,4.,"full"),("Li et al. 2026, 50-120 kpc (lowest)",24.,3.8,"50-120"),("Brooks et al. 2025 (search summary, PROVISIONAL)",26.4,5.,"full"),("Bystrom et al. 2025, beyond 50 kpc",34.,10.6,"50-120"),("Yaaqib et al. 2024, 40-50 kpc",23.,7.,"40-50"),("Yaaqib et al. 2024, beyond 50 kpc",40.,7.,"50-120"),("Li et al. 2026, 50-60 kpc",18.1,3.6,"50-60"),("Li et al. 2026, 60-80 kpc",20.,4.4,"60-80"),("Li et al. 2026, 80-120 kpc",44.,5.4,"80-120")]
O=open(H+"/syn22_lmc.out","w"); w=lambda t:(print(t),print(t,file=O)); w("SYN22 D. Drift of the Milky Way's disc against halo stars, km/s, ordinary matter only"); W={}
c=J("lmc_control"); w(f"   control, ordinary gravity with textbook halos: {c['full']:.1f} toward {c['toward'][0]:.0f}, {c['toward'][1]:.0f}; line of sight {c['los']:.1f}; by distance "+", ".join(f"{k} {v:.0f}" for k,v in c["rows"].items())+f" -> {'PASS' if 25<=c['full']<=60 else 'FAIL'} (25 to 60)")
h=J("lmc_control_live")
if h: q=h["at_today"]; w(f"   the same with halos of particles that can bend (after the blind repeat's objection, not in the rules; forces equal and opposite, momentum kept to {100*h['momentum']:.0f} per cent of the Clouds'): {q['full']:.1f}, line of sight {q['los']:.1f}, at {q['d']:.0f} kpc on the way out (closest {h['closest']:.0f}); 40-50 kpc {q['near']:.0f}, 80-120 kpc {q['far']:.0f}")
for ft in ("canonical","alt"):
    m=J(f"lmc_{ft}_main_main"); g=lambda n,k="full":(lambda o:np.nan if o is None else o[k] if k in o else o["rows"][k])(J(f"lmc_{ft}_{n}"))
    def err(k): p=[abs(g(a,k)-g(b,k))/2 for a,b in (("cloud_hi_main","cloud_lo_main"),("mw_hi_main","mw_lo_main"),("main_fast","main_slow"))]+[abs(g("main_main",k)-g("main_seed2",k))/np.sqrt(2)]; return np.sqrt(np.nansum(np.square(p))),p
    e,p=err("full"); z=(32-m["full"])/np.hypot(4,e); lo=g("main_main","50-120"); z2=(24-lo)/np.hypot(3.8,err("50-120")[0]); word=lambda a,b:"FAILS" if a>=3 and b>=2 else "STRAINED" if a>=2 else "MATCHES" if abs(a)<2 else "TOO MUCH"; W[ft]=word(z,z2)
    w(f"{ft}: forecast {m['full']:.1f} +- {e:.1f} (Clouds' mass {p[0]:.1f}, Milky Way's {p[1]:.1f}, speed today {p[2]:.1f}, stars {p[3]:.1f}) toward {m['toward'][0]:.0f}, {m['toward'][1]:.0f}; line of sight {m['los']:.1f}; momentum bound {m['bound']:.1f}; last far point {m['far']:.0f} kpc, {m['back']} Myr ago; by distance "+", ".join(f"{k} {v:.0f}" for k,v in m["rows"].items()))
    for n,v,s,k in MEAS: w(f"      {n}: {v} +- {s}, z {(v-g('main_main',k))/np.hypot(s,err(k)[0]):+.1f}")
    w(f"   WORD {ft}: {W[ft]} (z {z:.1f} on the primary, {z2:.1f} on the lowest)"); fl=[]
    for n,t in (("alone_main","Clouds alone 3.2e9"),("stream_main","Clouds plus Stream 6.73e9"),("rc_main","Milky Way's mass from the curve"),("main_beta","stars on more radial orbits"),("main_early","start one turn earlier"),("main_los","line of sight")):
        q=J(f"lmc_{ft}_{n}") if n!="main_los" else m
        if q is None: w(f"      {t}: missing"); continue
        a=q["los"] if n=="main_los" else q["full"]; b=q["rows"]["50-120"]; r=max(a/m["full"],1.); za,zb=(32-a)/np.hypot(4,e*r),(24-b)/np.hypot(3.8,err("50-120")[0]*r); x=word(za,zb); fl+=[t] if x!=W[ft] else []; w(f"      {t}: {a:.1f}, bound {q['bound']:.1f}, z {za:+.1f}, {zb:+.1f} -> {x}")
    w(f"   {'FRAGILE: '+', '.join(fl) if fl else 'no side version changes the word'}")
    q=J(f"lmc_{ft}_qumond_main")
    if q: w(f"   after the frozen rows, decides nothing: the same under QUMOND {q['full']:.1f} toward {q['toward'][0]:.0f}, {q['toward'][1]:.0f}; bound {q['bound']:.1f}; by distance "+", ".join(f"{k} {v:.0f}" for k,v in q["rows"].items()))
O=open(H+"/syn22_live.out","w"); w("\nSYN22 B, C. Live galaxies, 3 Gyr (ring 1 Gyr)")
import glob as g_
for f in sorted(g_.glob(H+"/first_run_missing_peaks/*.json")):
    o=json.load(open(f))
    if o["what"]=="C": w(f"   first run of C {o['ft']}, does not count (the program lost peaks that were about to melt together, and the energy of particles off the grid): energy {o['energy']:.2f}, momentum {o['momentum']:.3f}")
    elif not o["twin"]: w(f"   first run of B3 {o['ft']}, same fault: largest wave {max(o['end']['waves']):.2f}")
for what in ("B1","B2","B3","C"):
    for ft in ("canonical","alt"):
        t=J(f"live_{what}_{ft}_twin")
        for q in ("","_quarter"):
            o=J(f"live_{what}_{ft}{q}")
            if o is None: 
                if not q: w(f"{what} {ft}: not run")
                continue
            if what=="C": s=o["sep"]; n=np.array(s); ok=o["energy"]<=.03 and o["momentum"]<=.01; m=np.flatnonzero(n<1.5); w(f"C {ft}: energy {o['energy']:.1e}, momentum {o['momentum']:.1e} -> {'PASS' if ok else 'FAIL'}; closest {n.min():.1f} kpc, farthest after it {n[n.argmin():].max():.1f}, at the end {n[-1]:.1f}; particles off the grid {o['out']}; distance every 300 Myr "+" ".join(f"{v:.0f}" for v in n[4::5])); continue
            a,b=o["start"],o["end"]
            if what=="B3": T=t["end"]; v,u=max(b["waves"]),max(T["waves"]); w(f"B3 {ft}: largest of the first four waves {v:.2f}, twin {u:.2f} (waves {[round(x,2) for x in b['waves']]}, twin {[round(x,2) for x in T['waves']]}); energy {o['energy']:.1e} -> {'RING HOLDS' if v<=max(2*u,.3) else 'RING BREAKS'}"); continue
            T=t["end"]; gr,gt=b["thick"]/a["thick"],T["thick"]/t["start"]["thick"]; items=[("energy",o["energy"]<=.03),("drift",o["drift"]<=.01*o["flat"]),("speed curve",b["rms"]<=.05),("lumps",b["lump"]<=max(.02,T["lump"])),("thickness",gr<=1.5*gt)]; bad=[k for k,v in items if not v]
            w(f"{what} {ft}{q}: energy {o['energy']:.1e} (twin {t['energy']:.1e}), drift {o['drift']:.2f} of {o['flat']:.0f} km/s, speed curve off by {100*b['rms']:.2f} per cent, lumps {100*b['lump']:.2f} per cent, thickness x{gr:.2f} (twin x{gt:.2f}), bar {b['centre_waves'][0]:.2f} (twin {T['centre_waves'][0]:.2f}), particles off the grid {o['out']} -> {'HOLDS' if not bad else 'BREAKS AT '+', '.join(bad)}")
