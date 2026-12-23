"""GWP4 known answers of T4.  python3 -W ignore -B gwp4_check.py -> gwp4_check.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json; from concurrent.futures import ProcessPoolExecutor
from gwp4_lib import *; LG = []; bad = 0
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s, flush=True); LG.append(s)
def strict(new):
    """both cluster programs compiled without -ffast-math, which reorders sums and lets rounding differ (DEPARTURES D2)"""
    s = W3.source("gwp_cluster.c"); s = W3.sub(s, CH["gwp_cluster.c"]) if new else s; c = BIG + "/strict%d_%d.c" % (new, os.getpid()); open(c, "w").write(s); subprocess.check_call(["clang", "-O2", "-shared", "-fPIC", "-o", c + ".dylib", c, "-lm"]); x = C.CDLL(c + ".dylib"); x.gwp_run.restype = C.c_long; os.remove(c); os.remove(c + ".dylib"); return x
def one(k):
    if k in ("st1", "st0"): L.CL = strict(k == "st1"); r = L.cluster("clash", "alt", TAU, .35, .4, sc=1e7, form=1, scale=1)["q"]; L.CL = NEW[0]; return r
    if k == "cl1": return cluster("clash", "alt", .4, "FIXED", sc=1e7)["q"]
    if k == "cl0": fall(0); L.CL = OLD[0]; r = L.cluster("clash", "alt", TAU, .35, .4, sc=1e7, form=1)["q"]; L.CL = NEW[0]; return r
    if k == "off": return cluster("clash", "alt", .4, "FIXED", sc=.001)["q"]
    if k == "g1": return galaxy("alt", 1e11, 3, "FIXED", sc=1e7)[3].tolist()
    if k == "g0": W3.fall(0); L.GA = OLD[1]; r = L.galaxy("alt", 1e11, 3, TAU, sc=1e7, form=1)[3].tolist(); L.GA = NEW[1]; return r
if __name__ == "__main__":
    J = ["cl1", "cl0", "off", "g1", "g0", "st1", "st0"]
    with ProcessPoolExecutor(7) as ex: R = {j: np.array(r) for j, r in zip(J, ex.map(one, J))}
    d = np.abs(R["st1"] / R["st0"] - 1).max(); ok(d < 1e-9, "cluster CLASH alt, history 0.4, s_c 1e7, both programs without -ffast-math, half the shells: largest difference %.1e" % d); d = np.abs(R["cl1"] / R["cl0"] - 1).max(); LG.append("     the same as run, with -ffast-math and all shells: largest difference %.1e (rounding, grown by crossing shells)" % d); print(LG[-1])
    d = np.abs(R["g1"] / R["g0"] - 1).max(); ok(d < 1e-9, "galaxy alt 1e11, history 3, s_c 1e7: against the old program, largest difference %.1e" % d)
    s = np.array(json.load(open(T.BIG + "/runs/clash_alt_t0_j0.35_e0.4_nopush.json"))["q"]); o = R["off"]; ok(abs(o[1] / s[1] - 1) < .02, "cluster CLASH alt, history 0.4, s_c 0.001: at 100 kpc %.4f, the stored run without a push %.4f times the law" % (o[1], s[1]))
    LG += ["ALL PASS" if not bad else "%d FAIL" % bad, END]; print(LG[-2]); open(HERE + "/gwp4_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)
