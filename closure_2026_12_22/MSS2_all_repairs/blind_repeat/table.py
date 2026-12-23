"""MSS2 blind: all words and rows side by side, from the saved json of each run."""
import json,os
import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); B=os.path.join(H,"..","..","..","_external_data","mss2_blind")
def J(*p):
    f=os.path.join(B,*p); return json.load(open(f)) if os.path.exists(f) else None
CF=["main","old","idx","f0","dex07","gr","cat","dex10","pub","r1","r2","r4"]
COUNT={"old","idx","f0"}
R1=["matched in S cells","slope from red alone","pairs weighted","extra: pairs 30-200","extra: pairs 75-300","z below 0.1","z above 0.1","extra: v as it stands","orbits: beta red +0.25, blue -0.25","orbits: beta red -0.25, blue +0.25","S less its star mass trend"]
R2=["JAM table 2","JAM table 3","JAM table 5","extra: Qual 3 only","extra: MaNGA z above 0.04","W +0.05 dex","W -0.05 dex","two-body force"]
WR=["pair weighted","window 1000","window 3000","pairs 30 to 200 kpc","pairs 75 to 300 kpc","z below 0.1","z above 0.1","red star masses +0.15 dex (same hosts)","blue star masses -0.2 dex (same hosts)","GAP1 scale: red -0.055, blue -0.10 (same hosts)"]
def rb(t,o): print("  %-50s hosts %d/%d N %.2f [%.2f, %.2f] / %.2f [%.2f, %.2f]  X %.2f [%.3f, %.3f] (2.275 points %.3f, %.3f)  %s"%(t,o["red"]["hosts"],o["blue"]["hosts"],o["red"]["N"],o["red"]["N_pc"][0],o["red"]["N_pc"][4],o["blue"]["N"],o["blue"]["N_pc"][0],o["blue"]["N_pc"][4],o["X"],o["X_pc"][0],o["X_pc"][4],*o["X_2275"],o["word"]))
def kn(t,o): print("  %-38s X0 %.2f [%.2f, %.2f] X_S %.2f [%.2f, %.2f] %-24s N %.2f/%.2f W %.2f/%.2f left red %.2f+-%.2f blue %+.2f+-%.2f %s"%(t,o["X0"],*o["X0_2sig"],o["XS"],*o["XS_2sig"],o["word1"],o["N_blue_red"][1],o["N_blue_red"][0],o["W_blue_red"][1],o["W_blue_red"][0],o["R_blue_red"][1],o["R_err"][1],o["R_blue_red"][0],o["R_err"][0],o["word2"]))
def lv(t,j): print("  %-38s red %.2f+-%.2f blue %.2f+-%.2f joint %.2f+-%.2f %s"%(t,j["red"][0],np.hypot(*j["red"][1:]),j["blue"][0],np.hypot(*j["blue"][1:]),j["f"],j["s"],j["word"]))
def sh(w): return w.split(",")[0]
for f in ("canonical","alt"):
    print("\n==== RBS1",f,"(red / blue; 2.5 to 97.5 per cent)"); w0=None; ch=[]
    for c in CF:
        o=J("rbs1_"+c,"real.json")
        if o:
            rb(c,o[f]["main"]); w0=w0 or sh(o[f]["main"]["word"])
            if c in COUNT|{"dex07","gr"} and sh(o[f]["main"]["word"])!=w0: ch.append(c)
    o=J("rbs1_main","real.json"); r=J("rbs1_main","robust.json"); al={**(o[f] if o else {}),**(r[f] if r else {})}
    for n,x in al.items():
        if n!="main":
            rb(("(w) " if n in WR else "    ")+n,x)
            if n in WR and sh(x["word"])!=w0: ch.append(n)
    print("  WORD",w0,"FRAGILE, changed by: "+"; ".join(ch) if ch else "")
    print("==== KND1",f,"(2 sigma for X, 1 sigma for the rest)"); w=None; c1=[];c2=[]
    for c in CF:
        o=J("knd1_"+c,"knd1_blind.json")
        if o and "headline" in o:
            x=o["headline"][f]; kn(c,x); w=w or (x["word1"],x["word2"])
            if c in COUNT|{"gr"}: c1+=[c]*(x["word1"]!=w[0]); c2+=[c]*(x["word2"]!=w[1])
    o=J("knd1_main","knd1_blind.json") or {}
    for n in o:
        if isinstance(o[n],dict) and f in o[n] and n not in("headline","KA4"):
            x=o[n][f]; kn(("(1) " if n in R1 else "(2) " if n in R2 else "    ")+n,x)
            if n in R1: c1+=[n]*(x["word1"]!=w[0]); c2+=[n]*(x["word2"]!=w[1])
            if n in R2: c2+=[n]*(x["word2"]!=w[1])
    if o and J("knd1_main","nmotion.json"):
        N=J("knd1_main","nmotion.json")["N_HAND"]["headline"][f]; x=o["headline"][f]; print("  (2) N of LVM1's full sample: left red %.2f blue %+.2f"%(N[0]-x["W_blue_red"][1],N[1]-x["W_blue_red"][0]))
    if w: print("  WORD 1",w[0],"changed by: "+"; ".join(c1) if c1 else ""); print("  WORD 2",w[1],"changed by: "+"; ".join(c2) if c2 else "")
    print("==== LVM1",f,"(1 sigma)"); w=None; ch=[]
    for c in CF+["pub_r6"]:
        o=J("lvm1_"+c,"lvm1_blind.json"); n=J("knd1_"+c,"nmotion.json")
        if o:
            j=o[f]["headline"]; lv(c+("  N %.2f/%.2f"%tuple(n["N_HAND"]["headline"][f]) if n else ""),j); w=w or j["word"]
            if c in COUNT and j["word"]!=w: ch.append(c)
    o=J("lvm1_main","lvm1_blind.json")
    if o:
        for n,j in o[f]["stress"].items(): lv("(s) "+n,j); ch+=[n]*(j["word"]!=w)
        for n,j in o[f]["reported"].items(): lv("    "+n,j)
        print("  WORD",w,"changed by: "+"; ".join(ch) if ch else "")
