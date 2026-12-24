"""WOG1, companions of CGS1 in two coarse steps of the host's ordinary mass. python3 -W ignore -B wog1_comp.py forecast | run
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os; ARG = sys.argv[1]; sys.argv = ["x", "none"]
from wog1 import *; import cgs1 as C1; CUT = ((9.7, 10.5), (10.5, 11.31)); s = C1.Sky(); H = s.H
def slope_w(k, w): i = s.i[k]; f = 10 ** (H["mg"][i] - H["mb"][i]); return C1.lsq(.25 * L10(1 - f + w * f), s.x[k], s.mb[k]) + C1.PL["shift"] * 0
R = {}
for lo, hi in CUT:
    k = (s.mb >= lo) & (s.mb < hi); o = {}; say("ordinary mass 10^%.1f to 10^%.1f: %d companions of %d hosts" % (lo, hi, k.sum(), len(np.unique(s.i[k]))))
    for n, m, kw in C1.FC: o[n] = C1.lsq(C1.logsig(s.H, s.Q, m, s.K, **{**kw, "ft": "canonical"})[k], s.x[k], s.mb[k])
    for w in (0., .2, .4, .7, 1.): o["one weight %.1f" % w] = slope_w(k, w) - slope_w(k, 1.) + o["law"]
    for q in (.25, .5, .75):
        i = s.i[k]; ms = H["ms"][i] - q * s.x[k]; o["stars wrong %.2f" % q] = C1.lsq(.25 * L10(10 ** ms + 10 ** H["mg"][i]), s.x[k], s.mb[k]) - slope_w(k, 1.) + o["law"]
    say("   true slopes: " + "; ".join("%s %+.3f" % q for q in o.items())); R["%.1f" % lo] = o
    if ARG == "run":
        assert ok(); b = s.b(sub=k); rg = np.random.default_rng(3); nh = len(s.u); e = np.std([s.b(sub=k, w=np.bincount(rg.integers(0, nh, nh), minlength=nh)[s.inv] + 1e-9) for _ in range(60)]); sh, sf = C1.PL["share"], C1.PL["shift"]; bt = (b - sf) / sh; e = math.hypot(e, sf / 2) / sh; ws = np.array([slope_w(k, w) - slope_w(k, 1.) + o["law"] for w in WG]); w = float(np.interp(bt, ws, WG)) if bt > ws[0] else 0.
        d = {n: (bt - v) / e for n, v in o.items()}; say("   READ %+.4f, true %+.4f +- %.4f, weight %.2f (range %.2f to %.2f, 0 is the floor) | misses " % (b, bt, e, w, np.interp(bt - e, ws, WG), np.interp(bt + e, ws, WG)) + "; ".join("%s %+.1f" % q for q in d.items())); R["%.1f read" % lo] = dict(b=b, true=bt, err=e, w=w)
json.dump(R, open(os.path.join(HERE, "wog1_comp_%s.json" % ARG), "w"), indent=1); say(END); open(os.path.join(HERE, "wog1_comp_%s.out" % ARG), "w").write("\n".join(LG) + "\n")
