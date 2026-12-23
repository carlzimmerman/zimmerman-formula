from core import *
import sys
out={}
which=sys.argv[1]
if which=="main":
    print("%-14s %8s %7s | boot  stars   gas    size   n scatter word"%("model","slope","err"))
    for mo in MODELS:
        for wh in ("d","edge","in"):
            a=measure(mo,"main",1000,wh); out[mo+"/"+wh]=a
            print("%-14s %-4s %+.4f %.4f %+.1f | %.4f %+.4f %+.4f %+.4f %d %.3f %s %s"%(mo,wh,a["slope"],a["err"],a["slope"]/a["err"],a["boot"],a["shift_stars"],a["shift_gas"],a["shift_size"],a["n"],a["scatter"],modelword(a["slope"],a["err"]),laneword(a["slope"],a["err"]) if wh=="d" else ""),flush=True)
else:
    for v in ["e1","e2","e3","e4","e5","e6","e7","e8","WALLABY","flag1"]:
        for mo in MODELS:
            a=measure(mo,v,400,"d"); out[mo+"/"+v]=a
            print("%-8s %-14s %+.4f %.4f %+.1f n %d %s %s"%(v,mo,a["slope"],a["err"],a["slope"]/a["err"],a["n"],modelword(a["slope"],a["err"]),laneword(a["slope"],a["err"]) if mo.startswith("law") else ""),flush=True)
json.dump(out,open("run_%s.json"%which,"w"),indent=1)
