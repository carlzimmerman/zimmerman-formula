"""PKW3 post hoc: how firm is the clusters' least width against the line of 90 pc? The width grid moved by 1.05, 1.1, 1.2; and a cut of 45 to 60 pc read against the clusters. -> pkw3_extra.out"""
import sys; sys.argv = ["x", "clusters"]
from pkw3_lib import *
import re
src = open(HERE + "/pkw3_bodies.py").read(); src = src.replace('/pkw3_{PART}{', '/pkw3_extra{'); i = src.index('X1 = list(csv'); src = src[:i]
body = src[src.index("    UPSG = np.geomspace"):]
out = []
for k in (1.05, 1.1, 1.2):
    s = src.replace("LG = np.geomspace(2., 500., 24)", f"LG = {k} * np.geomspace(2., 500., 24)").replace('REF[f, 0][0]}, without', 'REF[f, 0][0]}, grid times %s, without' % k).replace("O = open(HERE", "O = open(os.devnull, 'w') if True else open(HERE").replace("for im, L_ in enumerate(LL):", "for im, L_ in ((1, LL[1]), (2, LL[2])):")
    import io as _io, contextlib as _c; b = _io.StringIO()
    try:
        with _c.redirect_stdout(b): exec(compile(s, "bodies", "exec"), {"__file__": HERE + "/pkw3_bodies.py", "__name__": "m"})
    except SystemExit: pass
    sys.argv = ["x", "clusters"]
    for l in b.getvalue().splitlines():
        if "least L" in l and "pc;" in l: out.append(f"grid times {k}: " + l.strip().split("; WORD")[0])
open(HERE + "/pkw3_extra.out", "w").write("\n".join(out) + "\n"); print("\n".join(out))
