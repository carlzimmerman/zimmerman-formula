"""MSS2 blind: what each repair does alone, from the published sample; and RBS1's X with each colour's own slope beside the frozen rule
(one common slope if the two agree within 2 errors). R5: the same sample with the old average."""
import json,os
H=os.path.dirname(os.path.abspath(__file__)); B=os.path.join(H,"..","..","..","_external_data","mss2_blind")
def J(*p):
    f=os.path.join(B,*p); return json.load(open(f)) if os.path.exists(f) else None
for f in ("canonical","alt"):
    print("==",f)
    for c in ("pub","r1","r2","r4","main","old","idx","f0","dex07","gr","cat","dex10"):
        r,k,n,l=J("rbs1_"+c,"real.json"),J("knd1_"+c,"knd1_blind.json"),J("knd1_"+c,"nmotion.json"),J("lvm1_"+c,"lvm1_blind.json"); s="%-6s"%c
        if r: m=r[f]["main"]; s+=" X %.2f [%.2f, %.2f] slope %s; own slopes X %.2f [%.2f, %.2f] (apart %.1f errors)"%(m["X"],m["X_pc"][0],m["X_pc"][4],"common" if m["common_gamma"] else "own",m["X_own_gamma"],m["X_own_gamma_pc"][0],m["X_own_gamma_pc"][4],m["gamma_sep_sigma"])
        if k and "headline" in k: h=k["headline"][f]; s+=" | gas left red %.2f blue %+.2f"%(h["R_blue_red"][1],h["R_blue_red"][0])
        if n: s+=" | N %.2f/%.2f (old average %.2f/%.2f)"%(*n["N_HAND"]["headline"][f],*n["OLD"][f])
        if l: j=l[f]["headline"]; s+=" | f %.2f+-%.2f (%.2f, %.2f)"%(j["f"],j["s"],j["red"][0],j["blue"][0])
        print(s)
    l=J("lvm1_pub_r6","lvm1_blind.json")
    if l: j=l[f]["headline"]; print("pub with 60 random points: f %.2f+-%.2f (%.2f, %.2f)"%(j["f"],j["s"],j["red"][0],j["blue"][0]))
    l=J("lvm1_pub_r5old","lvm1_blind.json")
    if l: j=l[f]["headline"]; print("pub with the old average: f %.2f+-%.2f (%.2f, %.2f)"%(j["f"],j["s"],j["red"][0],j["blue"][0]))
