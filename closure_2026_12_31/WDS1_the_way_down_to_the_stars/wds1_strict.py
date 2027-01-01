#!/usr/bin/env python3
"""WDS1, added after the freeze and before any outcome was in (see DEPARTURES.md, 4): the same law, but only CALM charge may pay for letting a bit go. TOR1 found that with RULES.md's count its word hangs on this: most of the cluster's cold bits are broken, and by RULES.md a fast broken bit passes through calm charge.
python3 -B wds1_strict.py run GAL ORB DRAW OUT.json [LMAX]     as wds1.py"""
import json, os, sys
import wds1 as W
L = W.L
def rep(a, b):
    assert L.SRC.count(a) == 1, (L.SRC.count(a), a); L.SRC = L.SRC.replace(a, b)
rep("d s=own(c,i,j,w);s=lgo(c,i,si,w,s,tch);s=lgo(c,j,sj,w,s,tch);", "d s=own(c,i,j,w);if(si!=3&&sj!=3){s=lgo(c,i,si,w,s,tch);s=lgo(c,j,sj,w,s,tch);}")
rep("d s=clus(c,i,k,p,w);s=lgo(c,i,si,w,s,tch);", "d s=clus(c,i,k,p,w);if(k==1||k==2)s=lgo(c,i,si,w,s,tch);")
if __name__ == "__main__":
    a = sys.argv
    if a[1:2] != ["run"]: sys.exit(__doc__)
    W.LF = int(a[6]) if len(a) > 6 else 6
    r = L.run("P", a[2], a[3], 10000, int(a[4]), rule="place_t", grid=dict(lm=W.LF, ns=256, nth=16 if W.LF <= 6 else 2*W.LF+6), snap=a[5][:-5]); r["rule"] = f"place_t, shapes to l = {W.LF}, the way down to the stars, only calm charge pays"
    json.dump(r, open(a[5]+".tmp", "w")); os.replace(a[5]+".tmp", a[5])
