#!/usr/bin/env python3
"""WDS1, added later (DEPARTURES.md, 12): wds1_strict.py's question (only CALM charge may pay for letting a bit go) asked again with both repairs of wds1_feet.py: every foot followed by steps, the cluster's climb from its settled charge alone.
python3 -B wds1_strict2.py run GAL ORB DRAW OUT.json     alt, set P"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); arg = sys.argv[:]; sys.argv = ["x"]; sys.path.insert(0, HERE); src = open(os.path.join(HERE, "wds1_feet.py")).read(); exec(compile(src[:src.index('if a[1:2] == ["run"]')], "wds1_feet.py", "exec"))
def rep(x, y):
    assert L.SRC.count(x) == 1, (L.SRC.count(x), x); L.SRC = L.SRC.replace(x, y)
rep("d s=own(c,i,j,w);s=lgo(c,i,si,w,s,tch);s=lgo(c,j,sj,w,s,tch);", "d s=own(c,i,j,w);if(si!=3&&sj!=3){s=lgo(c,i,si,w,s,tch);s=lgo(c,j,sj,w,s,tch);}")
rep("d s=clus(c,i,k,p,w);s=lgo(c,i,si,w,s,tch);", "d s=clus(c,i,k,p,w);if(k==1||k==2)s=lgo(c,i,si,w,s,tch);")
if arg[1:2] == ["run"]:
    r = L.run("P", arg[2], arg[3], 10000, int(arg[4]), rule="place_t", grid=dict(lm=6, ns=256, nth=16), snap=arg[5][:-5]); r["rule"] = "place_t, shapes to l = 6, the way down to the stars, both repairs, only calm charge pays"; r["feet"] = COUNT.tolist()
    json.dump(r, open(arg[5]+".tmp", "w")); os.replace(arg[5]+".tmp", arg[5])
elif __name__ == "__main__": sys.exit(__doc__)
