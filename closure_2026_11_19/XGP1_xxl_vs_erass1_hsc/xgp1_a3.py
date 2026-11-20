#!/usr/bin/env python3
"""XGP1 A3 (POST HOC, reported only): f2 with K18 stars on XXL at Umetsu's M500,MT instead of Eckert's.
    python3 -I xgp1_a3.py   -> xgp1_a3.out      (execs xgp1.py read-only up to its joint run; writes nothing else)"""
import os, sys, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); P = os.path.join(HERE, "xgp1.py")
src = open(P).read(); cut = src.index("# ---------------- joint run"); sys.argv = [P]
ns = {"__file__": P, "__name__": "xgp1_ro"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], "xgp1_ro", "exec"), ns)
k18, x_spec, stat, XHI, B, CA = ns["mstar_k18"], ns["x_spec"], ns["stat"], ns["XHI"], ns["B"], ns["CA"]
def xs(c):
    s = x_spec(c); s["fs"] = k18(c["M500MT_U"] * 1e14) / (c["Mgas"] * 1e14); return s
sel = [c for c in XHI if c["M500MT_U"]]; r = stat([xs(c) for c in sel]); r0 = stat([x_spec(c) for c in sel])
fsX = np.median([k18(c["M500MT_U"] * 1e14) / (c["Mgas"] * 1e14) for c in sel])
d = (B["E"]["L"] - CA["f2"]["LE"]) - (r0["L"] - r["L"])
line = f"A3: X_hi (n {len(sel)}) with K18 at Umetsu M500,MT: {r['L']:+.3f} vs chain {r0['L']:+.3f} (median f* {fsX:.3f}); f2 Delta variant {d:+.3f} (frozen f2 {CA['f2']['Delta']:+.3f})"
print(line); open(os.path.join(HERE, "xgp1_a3.out"), "w").write(line + "\n")
