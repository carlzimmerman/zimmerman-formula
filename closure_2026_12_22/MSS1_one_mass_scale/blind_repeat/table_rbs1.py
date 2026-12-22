"""MSS1 blind: RBS1 rows side by side. usage: table_rbs1.py ; reads the saved json of each run"""
import json,os
H=os.path.dirname(os.path.abspath(__file__)); B=os.path.join(H,"..","..","..","_external_data","mss1_blind")
old=json.load(open(os.path.join(H,"..","..","RBS1_red_blue_satellite_speeds","blind_repeat","rbs1_blind.json")))
def L(t,f):
    p=os.path.join(B,"rbs1_"+t,f+".json"); return json.load(open(p)) if os.path.exists(p) else None
def d(x,y):
    if isinstance(x,dict): return max(d(x[k],y[k]) for k in x)
    if isinstance(x,list): return max(map(d,x,y))
    if isinstance(x,(str,bool)) or x is None: return 0 if x==y else 9
    return abs(x-y)
print("published masses against the earlier report, largest difference:",d(L("pub","real"),old["real"]))
for f in ("canonical","alt"):
    for t,J in (("earlier report",dict(real=old["real"],robust=old["robust"])),("corrected",dict(real=L("cor","real"),robust=L("cor","robust"))),("flag 0 only",dict(real=L("f0","real"),robust=None))):
        for s in ("real","robust"):
            if J[s]:
                for n,o in J[s][f].items():
                    print("%-9s %-14s %-48s hosts %d/%d N %.2f/%.2f X %.2f median %.2f [%.3f, %.3f] %s"%(f,t,n,o["red"]["hosts"],o["blue"]["hosts"],o["red"]["N"],o["blue"]["N"],o["X"],o["X_pc"][2],o["X_pc"][0],o["X_pc"][4],o["word"]))
