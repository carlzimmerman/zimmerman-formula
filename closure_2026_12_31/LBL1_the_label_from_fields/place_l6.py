#!/usr/bin/env python3
"""LBL1, a check of numbers, no vote: the frozen law at the place (place_t) with the fields that decide a label read with shapes up to l = 6 in place of l = 2.
Nothing else differs; the frozen program lbl1.py is used as it is. Decided after the burst of letting go was seen and tail_wall.py had shown that l = 2 reads the tail's own wall too low.
python3 -B place_l6.py SET GAL ORB N DRAW OUT.json place_t"""
import json, os, sys
import lbl1 as L
old = L.Sim.__init__
def new(s, *a, **k): old(s, *a, **k); s.lf = 6
L.Sim.__init__ = new; a = sys.argv; assert a[7] == "place_t"
r = L.run(a[1], a[2], a[3], int(a[4]), int(a[5]), rule=a[7], grid=dict(lm=6, ns=256, nth=16), snap=a[6][:-5]); r["rule"] = "place_t, labels read with shapes to l = 6"
json.dump(r, open(a[6]+".tmp", "w")); os.replace(a[6]+".tmp", a[6])
