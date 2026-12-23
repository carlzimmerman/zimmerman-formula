"""KMP3 step 0b, on discs ALREADY READ: is the slope there with the width at 20 per cent of the peak, which a lopsided line does not cut short? No fresh disc is touched.
python3 -B -W ignore kmp3_old2.py -> kmp3_old2.out"""
from kmp3_old import *; OUT.clear()
a = B.atlas(); tree = cKDTree(B.unit(a.ra, a.dec)); q = lambda *k: 0; F0, A0_ = B.fashi(a, tree, log=q), B.alfalfa(a, tree, log=q); big = L.Big(); nr = np.load(TOP + "/_external_data/opc1/near_radio.npz"); fl = np.load(TOP + "/_external_data/opc1/radio.npz")
def wid(d, how):
    d = d.copy(); t = np.log10(np.maximum(d.W20, d.W) / d.W); d["shape"] = np.clip(t, 0, .6)
    if how == "W20": d["W"] = np.maximum(d.W20, d.W)
    if how == "W20 less the edges": d["W"] = np.maximum(np.maximum(d.W20, d.W) - 20., 20.)           # soft edges of a turning gas disc add about 20 km/s at 20 per cent
    if how == "wider of W50, W20 less 25": d["W"] = np.maximum(d.W, d.W20 - 25.)
    return d
def lone(P, s): T = cKDTree(B.unit(fl[s + "_ra"], fl[s + "_dec"])); r, i = T.query(B.unit(P.d.ra, P.d.dec)); return fl[s + "_lone"][i] & (r < 60 / 206265) & P.use
for ft in ("canonical",):
    for how in ("W50", "W20", "W20 less the edges", "wider of W50, W20 less 25"):
        for cut in (3., 1e9, 1.5):
            P = [L.Prep(wid(d, how), t, L.A0[ft], big, cut=cut) for d, t in ((F0, "F"), (A0_, "A"))]; r = L.result(L.both(*P, nb=300)); l = L.result(L.both(*P, uf=lone(P[0], "fashi"), ua=lone(P[1], "alfalfa"), nb=300)); z = [p.u_[p.use] for p in P]; y = [p.y[p.use] for p in P]
            say(f"{how:26s} cut {cut:.3g}: all F {r[0]['q']:+.3f} A {r[1]['q']:+.3f} both {r[2]['q']:+.3f} +- {r[2]['err']:.3f} ({r[2]['z']:+.1f}); lone both {l[2]['q']:+.3f} +- {l[2]['err']:.3f}; spread of log V {np.median(P[0].s):.4f} {np.median(P[1].s):.4f}" + ("; far too slow, empty / crowded third: " + "  ".join(f"{(z_[y_ < np.quantile(y_, 1 / 3)] < -2).mean():.3f} / {(z_[y_ > np.quantile(y_, 2 / 3)] < -2).mean():.3f}" for z_, y_ in zip(z, y)) if cut > 100 else ""))
open(HERE + "/kmp3_old2.out", "w").write("\n".join(OUT) + "\n")
