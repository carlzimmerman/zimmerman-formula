"""GWP2 known answers (a) and (b), section 5.  python3 -W ignore -B gwp2_check.py -> gwp2_check.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json; from concurrent.futures import ProcessPoolExecutor
from gwp2_lib import *; import numpy as np; T = L.T; LG = []; bad = 0
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s, flush=True); LG.append(s)
def one(a):
    k, old = a
    if old: L.CL, L.GA = OLD
    r = L.cluster("xcop", "canonical", 2., .35, .4, sc=1e7, form=1)["q"] if k == "cl" else [float(x) for x in L.galaxy("alt", 1e9, 5, 2., sc=1e7, form=1)[3]] if k == "gal" else cluster("clash", "alt", .4, sc=.001)["q"]; L.CL, L.GA = NEW; return r
if __name__ == "__main__":
    J = [("gal", 0), ("gal", 1), ("cl", 0), ("cl", 1), ("off", 0)]
    with ProcessPoolExecutor(5) as ex: R = {j: np.array(r) for j, r in zip(J, ex.map(one, J))}
    for k, n in (("gal", "galaxy alt 1e9, history 5"), ("cl", "cluster X-COP canonical, history 0.4")): d = np.abs(R[k, 0] / R[k, 1] - 1).max(); ok(d < 1e-3, "(a) %s: s_c 1e7 against GWP1's program with the loss everywhere, largest difference %.1e" % (n, d))
    s = np.array(json.load(open(T.BIG + "/runs/clash_alt_t0_j0.35_e0.4_nopush.json"))["q"]); o = R["off", 0]; ok(abs(o[1] / s[1] - 1) < .02, "(b) cluster CLASH alt, history 0.4: s_c 0.001 against the stored run without push and loss: at 100 kpc %.4f and %.4f times the law" % (o[1], s[1]))
    ok("ALL PASS" in open(os.path.join(G1, "gwp_stir.out")).read(), "(c) the random speed is GWP1's, whose own known answer passes")
    LG += ["ALL PASS" if not bad else "%d FAIL" % bad, END]; print(LG[-2]); open(HERE + "/gwp2_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)
