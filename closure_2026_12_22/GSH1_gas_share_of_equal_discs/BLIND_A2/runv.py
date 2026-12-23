from core import *
import sys
# usage: runv.py var1,var2 nboot ; appends to all.json
fn="all.json"; out=json.load(open(fn)) if os.path.exists(fn) else {}
for v in sys.argv[1].split(","):
    for mo in MODELS:
        for wh in (("d","edge","in") if v=="main" else ("d",)):
            if mo+"/"+v+"/"+wh in out: continue
            a=measure(mo,v,int(sys.argv[2]),wh); a["model_word"]=modelword(a["slope"],a["err"]); a["lane_word"]=laneword(a["slope"],a["err"]) if (wh=="d" and mo.startswith("law")) else None
            out[mo+"/"+v+"/"+wh]=a; json.dump(out,open(fn,"w"),indent=1)
            print("%-8s %-14s %-4s %+.4f %.4f %+.1f n %d %s %s"%(v,mo,wh,a["slope"],a["err"],a["slope"]/a["err"],a["n"],a["model_word"],a["lane_word"]),flush=True)
