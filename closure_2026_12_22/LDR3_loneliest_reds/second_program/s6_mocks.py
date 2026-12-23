"""Step 6: invented speeds on the real hosts and places, BEFORE any real speed is read.
usage: s6_mocks.py sample footing [level slope nsky]"""
from real import *
nm, ft = sys.argv[1:3]
lv, sl, ns = .76, 0., 100
if len(sys.argv) > 3:
    lv, sl, ns = float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng([ord(nm), len(ft), int(lv*100), int(100*sl), 7])
s = ready(nm, ft)
fl = TC["floor_" + nm][s["c"]]
M = np.exp(np.log(lv) + sl*(s["m"] - 11))*s["H"]*10**s["m"]
n = s["hid"].max() + 1
o, bt = [], []
for t in range(ns):
    x = sr_draw(s["p"], s["R"], M, A0[ft], rng) + rng.normal(size=len(M))*np.sqrt(s["e2"])
    f = rng.random(len(M)) < fl
    x = np.where(f, rng.uniform(-V, V, len(M)), x)
    x = np.where(np.abs(x) > V, rng.uniform(-V, V, len(M)), x)
    o.append(run(s, x))
    if t % 10 == 0:
        b = [run(s, x, mult=np.bincount(rng.integers(0, n, n), minlength=n).astype(float), start=o[-1]) for _ in range(20)]
        bt.append(np.std(b, 0))
o = np.array(o)
bt = np.sqrt(np.mean(np.array(bt)**2, 0))
P = Log("s6_%s_%s_%s_%s" % (nm, ft, lv, sl))
P("%s %s, %d hosts, %d pairs, planted level %.2f slope %+.2f, %d skies: level back %.3f, slope back %+.3f +- %.3f; errors of one sky: a %.3f, b %.3f (correlation %.2f); redrawn hosts give a %.3f, b %.3f" % (nm, ft, n, len(M), lv, sl, ns, np.exp(o[:, 0].mean()), o[:, 1].mean(), o[:, 1].std()/ns**.5, *o.std(0), np.corrcoef(o.T)[0, 1], *bt))
np.savez(os.path.join(CACHE, "mock_%s_%s_%s_%s.npz" % (nm, ft, lv, sl)), o=o, bt=bt)
