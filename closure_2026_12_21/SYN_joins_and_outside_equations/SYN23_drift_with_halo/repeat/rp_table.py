"""SYN23 blind repeat: grades by the frozen words. python3 -B rp_table.py -> rp_table.out"""
import json,os,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); out=open(H+"/rp_table.out","w")
def say(*a): print(*a); print(*a,file=out)
def J(n):
    f=f"{H}/parts/{n}.json"; return json.load(open(f)) if os.path.exists(f) else None
OTH=[("Li",24.,3.8),("Yaaqib",40.,7.),("Bystrom",34.,10.6),("Brooks",26.4,5.5)]
def word(v,e):
    z=(32-v)/np.hypot(4,e); zs=[(m-v)/np.hypot(s,e) for _,m,s in OTH]; i=int(np.argmin([abs(m-v) for _,m,_ in OTH])); w="MATCHES" if abs(z)<2 else "FAILS" if abs(z)>=3 and abs(zs[i])>=2 else "STRAINED"; return z,zs[i],OTH[i][0],w
pu=lambda l,b:np.array([np.cos(np.radians(b))*np.cos(np.radians(l)),np.cos(np.radians(b))*np.sin(np.radians(l)),np.sin(np.radians(b))])
ER={}
for rd in ("S","H","H+"):
    for ft in ("can","alt"):
        N=(lambda c,ft=ft,rd=rd:f"H_{ft}_plus"+("" if c=="main" else "_"+c)) if rd=="H+" else (lambda c,ft=ft,rd=rd:f"{rd}_{ft}_{c}"); m=J(N("main")); say(f"\n===== reading {rd}, {ft} =====")
        if not m: say("not run"); continue
        q="_quarter" if rd=="S" and ft=="can" else ""; g=lambda c,k:(lambda j:j[k][0] if j else None)(J(N(c)) or J(N(c)+"_"))
        Q={}
        for kd,nm in (("3d","whole velocity, rotation about any axis off"),("s22","whole velocity, SYN22's own fit"),("gc","line of sight, from the centre"),("sun","line of sight, from the Sun")):
            k=kd+"_40_120"; v=m[k][0]; p={}
            for a,b,t in (("cl_hi","cl_lo","Clouds 25%"),("mw_hi","mw_lo","Milky Way 10%"),("v_hi","v_lo","speed 24")):
                x,y=g(a,k),g(b,k); 
                if x is not None and y is not None: p[t]=abs(x-y)/2
                elif x is not None or y is not None: p[t+" (one side)"]=abs((x if x is not None else y)-v)
            s=g("seed2",k); 
            if s is not None: p["second start"]=abs(s-v)
            if rd=="S":                      # rows lost to the restart: Clouds' term on alt from canonical S; the others from H+ on the same footing
                if "Clouds 25%" in p: ER[kd]=p["Clouds 25%"]
                else: p["Clouds 25% (from canonical)"]=ER[kd]
                hp=lambda c:J(f"H_{ft}_plus"+c)[k][0]; p["Milky Way 10% (from H+)"]=abs(hp("_mw_hi")-hp("_mw_lo"))/2; p["speed 24 (from H+)"]=abs(hp("_v_hi")-hp("_v_lo"))/2; p["second start (quarter run, canonical)"]=abs(J("S_can_main_quarter")[k][0]-J("S_can_main")[k][0])
            p["star noise"]=m["star_noise"]; e=float(np.sqrt(sum(a*a for a in p.values()))); z=word(v,e); say(f"{nm}: {v:.1f} +- {e:.1f} toward {m[k][1:]}; z {z[0]:.2f}; nearest other {z[2]} z {z[1]:.2f}; {z[3]}   parts "+str({a:round(b,2) for a,b in p.items()}))
            if kd=="3d": E=e
            Q[kd]=e
            say("   bins "+" ".join(f"{a}-{b}: {m[f'{kd}_{a}_{b}'][0]:.1f}" for a,b in ((20,40),(40,50),(50,60),(60,80),(80,120),(50,120),(90,110))))
        f=np.array(m["vector_40_120"]); say("   angle to PP21 (56,-34), Li (-35,-38), Chandra (-80,-59), Bystrom (-73,-53): "+" ".join(f"{np.degrees(np.arccos(f@pu(*d)/np.linalg.norm(f))):.0f}" for d in((56,-34),(-34.8,-37.8),(-80,-59),(-72.7,-52.9)))+f" deg; part along PP21's direction {f@pu(56,-34):.1f}, along Li's {f@pu(-34.8,-37.8):.1f}")
        for t in ("t_today","start_D","start_vt","rt","peri","vr","vt","momentum_error","disc_minus_inner_tracers","clouds_halo_inside_50_own_all_start","clouds_halo_inside_20_own_start","mw_halo_inside_20_50_100_200_now_start","against_own_halo_40_120"): 
            if t in m: say("   ",t,m[t])
        say("  side: whole, z, nearest z, word | SYN22's fit, same | sight from the centre, z, nearest z, word | start kpc, in/out and sideways speed reached")
        for n in ("first_start","seed2","quarter","fine","like_o6","cl_hi","cl_lo","mw_hi","mw_lo","v_hi","v_lo","alone","stream","rc","beta","far13","turn2","clR3","cl2rt","mw250","R3both"):
            j=J(N(n)) or J(N(n)+"_") or J(N("main")+"_"+n)
            if not j or "3d_40_120" not in j: continue
            a,b,c=j["3d_40_120"][0],j["gc_40_120"][0],j["s22_40_120"][0]; x,y,u=word(a,Q["3d"]),word(b,Q["gc"]),word(c,Q["s22"]); say(f"  {n:8s} {a:5.1f} {j['3d_40_120'][1:]} {x[0]:5.2f} {x[1]:5.2f} {x[3]:8s} | {c:5.1f} {u[0]:5.2f} {u[1]:5.2f} {u[3]:8s} | {b:5.1f} {y[0]:5.2f} {y[1]:5.2f} {y[3]:8s} | {j['start_D']:.0f} {j.get('vr',68.2):.1f} {j.get('vt',312.7):.1f}  80-120: {j['3d_80_120'][0]:.1f}")
