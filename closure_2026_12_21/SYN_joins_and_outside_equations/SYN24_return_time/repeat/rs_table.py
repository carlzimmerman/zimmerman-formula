"""table of the full runs -> parts/rs_table.out. Only runs whose two speeds are within 4 km/s of today's count; (n) says how many. Size = mean of the sizes; [mean of the arrows]. Footings never pooled."""
import json,os
import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); R=[json.loads(l) for l in open(H+"/parts/runs.jsonl")]; f=open(H+"/parts/rs_table.out","w")
def say(*a): print(*a); print(*a,file=f)
lb=lambda v:"(%.0f, %.0f)"%(np.degrees(np.arctan2(v[1],v[0])),np.degrees(np.arcsin(v[2]/np.linalg.norm(v))))
TV=np.array([68.2,312.7]); EV=lambda y:np.array([(y[0]**2+y[1]**2)/600,y[1]])
def start(q):
    """best start: rough slopes known beforehand, corrected by the runs themselves"""
    A=np.array([[float(r["D"]),r["start_vt"]] for r in q]); B=np.array([EV([r["vr"],r["vt"]]) for r in q]); c=A.mean(0); J0=np.array([[.52*(230/c[0])**2,.83],[267/c[0],395/c[1]]]); M=np.c_[np.ones(len(A)),A-c]
    x=np.linalg.lstsq(np.r_[M,[[0,15,0],[0,0,3]]],np.r_[B-(J0@(A-c).T).T,np.zeros((2,2))],rcond=None)[0]; J=J0+x[1:].T; e=B-x[0]-(J@(A-c).T).T; return c+np.linalg.solve(J,EV(TV)-x[0]),J,A,B,e
def size(rr,k):
    """mean of the sizes +- scatter/sqrt(n) (scatter of one run); size and direction of the mean arrow"""
    s=np.array([r[k][0] for r in rr]); v=np.mean([r["vec_"+k] for r in rr],0); n=len(s); d=s.std(ddof=1) if n>1 else float("nan"); return "%.1f +- %.1f (one run %.1f) arrow %.1f to %s"%(s.mean(),d/n**.5,d,np.linalg.norm(v),lb(v))
def line(rr,k):
    A=np.array([[r["vr"]-TV[0],r["vt"]-TV[1]] for r in rr]); y=np.array([r[k][0] for r in rr]); return np.linalg.lstsq(np.r_[np.c_[np.ones(len(A)),A],[[0,20,0],[0,0,20]]],np.r_[y,0,0],rcond=None)[0]
NM=(("J","version (j) GRAVITY ONLY, holder only inside R_3, all staying tracers take the opposite change"),("M","version (m) GRAVITY ONLY, holder only inside R_3"),("G","version (g) GRAVITY ONLY: the tracers not called back take the opposite change"),("P","MAIN version: the ordinary matter alone takes the opposite change"),("W","version (c) WHOLE: ordinary matter and all halo tracers share it"),("PS","MAIN, far stars take the disc's shift and kick too"),("WS","WHOLE, far stars take the shift and kick too"),("R","as MAIN, but home with the speed at which the galaxy's place changes"))
for rd,nm in NM:
    say("== "+nm)
    for ft in ("can","alt"):
        for tau in ("0.03","0.1","0.3","1","3","10","inf"):
            q=[r for r in R if r["name"]==f"{ft}_{tau}_{rd}" and r["d"]<49.6]
            if not q: continue
            if len(rd)==1:
                s,J,A,B,e=start(q); near=[r for r,a in zip(q,A) if abs(a[0]-s[0])<20 and abs(a[1]-s[1])<4 and abs(r["vr"]-68.2)<25 and abs(r["vt"]-312.7)<15]
            else: near=q; s=np.array([float(q[0]["D"]),q[0]["start_vt"]])
            if len(near)<2: say(ft,tau,"runs",len(q),"near the best start",len(near)); near=q
            hit=[r for r in q if abs(r["vr"]-68.2)<4 and abs(r["vt"]-312.7)<4]; m=lambda k:np.mean([r[k] for r in near]); vr,vt=[np.array([r[k] for r in near]) for k in ("vr","vt")]; n=len(near); sd=lambda a:a.std(ddof=1) if n>1 else float("nan")
            say(f"{ft} tau {tau:>4s} Gyr: {n} full runs near the best start (D {s[0]:.0f} kpc, {s[1]:.1f} km/s sideways, {m('t'):.0f} Myr ago), {len(hit)} of them within 4 km/s in both; closest pass {m('dmin'):.1f} kpc")
            for k,lab in (("main","main fit"),("plain","plain fit"),("los","line of sight")): c=line(near,k); say(f"     {lab:13s} {size(near,k)}; by straight lines at today's speeds {c[0]:.1f}"+(f"; runs within 4 only {np.mean([r[k][0] for r in hit]):.1f}" if hit else ""))
            say("     bins (main)   "+"  ".join(b[1:].replace("_","-")+": %.1f"%m0 for b,m0 in ((b,np.mean([r["main"+b][0] for r in near])) for b in ("_40_50","_50_60","_60_80","_80_120")))+"; mean speeds off today's: out %.1f (one run %.1f), sideways %.1f (one run %.1f)"%(vr.mean()-TV[0],sd(vr),vt.mean()-TV[1],sd(vt))+"; pair's momentum-speeds %.0f, %.0f; Clouds' halo inside 50 kpc %.1f of %.1f e10"%(m("vr_mom"),m("vt_mom"),m("clouds_left_50"),np.mean([r["MT"][1] for r in near])))
            say("     worst run: momentum lost %.2f per cent of the Clouds' own, centre of mass %.2f per cent of that times the time"%(100*max(r["mom_err"]/r["clouds_mom_ref"] for r in q),100*max(r["com_err"]/(r["clouds_mom_ref"]*r["t"]/977.8) for r in q)))
            if rd.endswith("S"): say("     if the stars' speed leaves the shift out:",{k:(round(float(np.mean([np.linalg.norm(r["stars_without_shift_in_their_speed"][k]) for r in near])),1),lb(np.mean([r["stars_without_shift_in_their_speed"][k] for r in near],0))) for k in ("main","plain","los")})
for nm,file in (("alone, 3 Gyr","alone"),("checks on the pair","checks")):
    p=f"{H}/parts/{file}.jsonl"
    if os.path.exists(p):
        say("== "+nm)
        for r in map(json.loads,open(p)): say(r["name"],r["ft"],"tau",r["tau"],r["read"],"seed",r["seed"],"mass inside 20,50,100,200 now/start",r["mass_ratio"],"main",r["main"],"plain",r["plain"],"speeds",[round(r[k],1) for k in ("vr","vt") if k in r],"disc speed, place",[round(z,3) for z in r.get("disc",[])],"mom %.2g com %.2g"%(r["mom_err"],r["com_err"]))
