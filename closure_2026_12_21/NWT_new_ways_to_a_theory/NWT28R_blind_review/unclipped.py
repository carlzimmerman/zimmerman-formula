#!/usr/bin/env python3
"""NWT28R: the lane's own G11a harness (read-only) on the lowest budget before its clip at 6.41 M_b."""
import os, sys
H=os.path.dirname(os.path.abspath(__file__)); LN=os.path.join(os.path.dirname(H),"NWT28_halo_budget"); f=os.path.join(LN,"nwt28_g11a.py"); s=open(f).read(); sys.argv=[f]
g={"__file__":f,"__name__":"x"}; exec(compile(s[:s.index("ARMS = [")],f,"exec"),g); np=g["np"]; J=g["J"]; J["lgM200"]["low0"]=(g["LB"]+np.interp(g["LB"],J["show"],np.log10(J["table"]["low_unclipped"]))).tolist()
for q in g["FOOTS"]: print(q,"unclipped lowest: KRR",round(float(g["g_krr"](g["vec"](g["build"](q,g["M3_b"]("low0"))))["chi2"]),2),"law",dict(canonical=127.03,alt=95.08)[q])
