"""SMD2, step 1b: does the choice hold with other judges, and how large is the error of a distance? No rotation speed is read.
nice python3 -W ignore -B smd2_contest2.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED"""
import sys; sys.dont_write_bytecode = True
from smd2_contest import *
F = Flow()
def votes(near, emax, kinds=None, south=None):
    c, u, v = judges(F, near, emax); k = np.ones(len(v), bool)
    if kinds: k &= np.isin(c["kind"], kinds)
    if south is not None: k &= (c["dec"] < -8) == south
    c = {a: b[k] for a, b in c.items()}; u, v = u[k], v[k]; g = np.unique(c["grp"]); m = lambda x: np.array([np.median(x[c["grp"] == q]) for q in g]); return g, m(v), {w: m(np.log10(c["D"]) - np.log10(F(u, v, w))) for w in WAYS}, m(v + u @ APEX_LG)
rms = lambda x: np.sqrt(np.mean((x - np.median(x)) ** 2))
print("root mean square miss / 1.48 x middle miss, in dex, about each way's own middle over all speeds")
for lab, a in (("within 12 degrees", (12., .30)), ("within 20 degrees", (20., .30)), ("within 20, best judges only (error below 0.16 mag)", (20., .16)), ("within 20, red giants' tip only", (20., .3, ["TRGB"])), ("within 20, southern fields", (20., .3, None, True)), ("within 20, northern field", (20., .3, None, False))):
    g, v, o, vl = votes(*a); print("%s: %d groups, %d below 2000 km/s" % (lab, len(g), (v < 2000).sum()))
    for w in WAYS:
        x = o[w] - np.median(o[w]); n = v < 2000; print("   %-7s all %.3f / %.3f   below 2000 %.3f / %.3f, lean there %+.3f   beyond %.3f / %.3f" % (w, rms(x), mad(x), np.sqrt(np.mean(x[n] ** 2)), mad(x[n]), np.median(x[n]), np.sqrt(np.mean(x[~n] ** 2)), mad(x[~n])))
g, v, o, vl = votes(20., .30); print("error of a distance by frame of the Local Group (and the two others): s^2 = floor^2 + (0.4343 stray / speed)^2, most likely values, long tails pulled in at 3 errors")
for w in ("lg", "infall", "map150"):
    best = None; x = o[w]
    for st in np.arange(0, 401, 20.):
        for fl in np.arange(.02, .121, .005):
            s = np.hypot(fl, .4343 * st / np.maximum(vl, 300.)); 
            for m in np.arange(.06, .26, .005): z = np.minimum(abs(x - m) / s, 3); q = np.sum(.5 * z ** 2 + np.log(s)); best = min(best or (1e9,), (q, st, fl, m))
    print("   %-7s stray speed %3.0f km/s, floor %.3f dex, H %.1f" % (w, best[1], best[2], 100 / 10 ** best[3]))
