"""LTS1, part 1: a look at the runs after the grade; no vote.   python3 -W ignore -B lts1_look.py"""
import sys; sys.dont_write_bytecode = True
from lts1_grade import *
def look(s, t=""):
    for g in GAL:
        for o in OR:
            z = get(s, g, o, N0, t)
            if z is None: print("  %s %s %-9s %-4s not there" % (s, g, o, t)); continue
            a = last(get(s, g, "alone", N0, t if t == "_h4" else "_S" if t == "_S5" else "")); O = z["out"]; r = np.array([math.log10(max(sum(e[k][0] for k in ("stars", "g", "c", "b")), 1.)) for e in O]); T = np.array([e["t"] for e in O]); gone = np.array([e["share"][1] for e in O]); own = np.array([e["g"][0] for e in O]); hl = np.array([e["half"] for e in O])
            f = lambda c: "%.1f" % T[np.flatnonzero(c)[0]] if c.any() else "never"
            lost = (hl > 12) & (T > .2); k = np.flatnonzero(lost)[0] if lost.any() else len(T); q = np.array([e["away"] for e in O]); st = np.array([e["stars"][2] for e in O])
            print("  %s %s %-9s %-4s | less alone at 1, 2, 3, 4, 5: %s | half gone over at %s, own inner charge halved at %s | half-light %.1f to %.1f kpc, over 12 from %s | stars inside 30 kpc kept %.2f | halo off by over 10 kpc first at %s" % (s, g, o, t[1:], " ".join("%+.2f" % (r[np.argmin(abs(T - u))] - a) for u in (1, 2, 3, 4, 5)), f(gone > .5), f(own < .5 * own[0]), hl[0], hl[-1], f(lost), st[-1] / st[0], f(q > 10)))
def orbits():
    """by hand: a point on each orbit, no drag. How fast is it where the cluster can take charge over (inside 830 kpc, addendum A2)?"""
    T = Town("P"); h = .0005 / TU
    for o in OR:
        x, v = (np.atleast_2d(q).astype(float) for q in T.cl.start(*gic1.ORB[o])); q = []
        for i in range(10000): v += .5 * h * T.cl.pull(x); x += h * v; v += .5 * h * T.cl.pull(x); q.append((nrm3(x)[0], nrm3(v)[0]))
        q = np.array(q); k = q[:, 0] < 830; print("  orbit %-9s inside 830 kpc for %.2f of the time; there slower than 750 km/s for %.2f of it, mean speed %.0f, slowest %.0f; at 830 kpc about %s" % (o, k.mean(), (q[k, 1] < 750).mean(), q[k, 1].mean(), q[k, 1].min(), "%.0f" % q[np.argmin(abs(q[:, 0] - 830)), 1] if q[:, 0].max() > 830 else "never there"))
print("speeds of the three orbits, by hand"); orbits()
for s, t in (("P", ""), ("J", ""), ("P", "_k5"), ("P", "_k6"), ("P", "_Q5"), ("P", "_S5"), ("J", "_k5"), ("J", "_k6"), ("P", "_k1"), ("J", "_k1")): print("%s %s" % (s, t[1:] or "vote")); look(s, t)
print(END)
