"""MSS2 blind: published masses, labels and rule through the new copies against the three earlier blind reports (largest difference)."""
import json,os
H=os.path.dirname(os.path.abspath(__file__)); L=os.path.join(H,"..",".."); B=os.path.join(H,"..","..","..","_external_data","mss2_blind")
J=lambda *p:json.load(open(os.path.join(*p)))
def d(x,y):
    if isinstance(x,dict): return max([d(x[k],y[k]) for k in x if k in y] or [0])
    if isinstance(x,list): return max(map(d,x,y))
    if isinstance(x,(str,bool)) or x is None: return 0 if x==y else 9
    return abs(x-y)
print("RBS1 main and window rows:",d(J(B,"rbs1_pub_rep/real.json"),J(L,"RBS1_red_blue_satellite_speeds/blind_repeat/rbs1_blind.json")["real"]))
a,b=J(B,"knd1_pub_rep/knd1_blind.json"),J(L,"KND1_what_kind/blind_repeat/knd1_blind.json"); print("KND1 headline and KA4:",{k:d(a[k],b[k]) for k in ("KA4","headline")})
print("LVM1, all but the later checks:",d(J(B,"lvm1_pub_rep/lvm1_blind.json"),J(L,"LVM1_light_and_motion/blind_repeat/lvm1_blind.json")))
