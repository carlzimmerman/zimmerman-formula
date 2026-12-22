#!/usr/bin/env python3
"""LSC1: CFF1's per-cluster table script (same text, read only) writing to this lane's tmp/.   python3 -I lsc1_tab2.py LAYOUT PART H SOL.json"""
import os
H = os.path.dirname(os.path.abspath(__file__)); C = os.path.join(os.path.dirname(H), "CFF1_any_baryon_function", "cff1_tab2.py"); t = open(C).read(); a = 'json.dump(O, open(os.path.join(HERE, "tmp",'
assert t.count(a) == 1; exec(compile(t.replace(a, f'json.dump(O, open(os.path.join({H!r}, "tmp",'), C, "exec"), {"__file__": C, "__name__": "__main__"})
