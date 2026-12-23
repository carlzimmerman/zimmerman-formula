"""OPC1, AFTER THE FACT: how much less gas lone discs in crowds hold (radio samples, gas measured), and what the place's share becomes with ordinary things taken out.
python3 -B -W ignore opc1_after_gas.py -> opc1_after_gas.out"""
from opc1_after_radio import *; import opc1_after as O; Q.L_.clear(); from opc1_sky import FULL
EX.update(extras()); g = []
for src in ("fashi", "alfalfa"):
    t = K.discs(src); u = f[src + "_use"]; z = lambda v: (v - v.mean()) / v.std()
    for tag, k in (("lone", u & f[src + "_lone"]), ("all", u)):
        m = t["ms"][k]; j = np.floor((m - 7.5) / .25).astype(int); D = z(np.log10(t["D"][k])); N = np.stack([(j == q) * 1. for q in np.unique(j)] + [z(m), D, D ** 2, D ** 3], 1); v = t["mg"][k]; r = v - N @ np.linalg.lstsq(N, v, rcond=None)[0]; b, h = slope(v, np.ones(k.sum()), N, f[src + "_y"][k]); e = cubes(t["pos"][k], h * r, np.random.default_rng(5), shifts=4); say(f"log gas mass at the same star mass and distance, per unit of y (2MRS), {src}, {tag}: {b:+.3f} +- {e:.3f}"); g += [(b, e)] if tag == "lone" else []
g = np.array(g); w = g[:, 1] ** -2.; G = (w * g[:, 0]).sum() / w.sum(); say(f"both, lone: {G:+.3f} +- {w.sum() ** -.5:.3f}")
R0, R1 = join(rad()), join(rad(("shape", "size"))); y0 = O.T0["y8"]; g0 = O.W.gas; o0 = join([O.go("optical as read")])
O.W.gas = lambda ms: g0(ms) * 10 ** (G * (y0 - y0.mean())); o1 = join([O.go("optical, gas down by that much")]); o2 = join([O.go("optical, gas down and size out", extra=("hl",))]); O.W.gas = g0
def P(r, o):
    p = np.array([r[2][0] / FULL[0], o[2][0] / FULL[1]]); e = np.array([max(r[3][0], .0066) / .0285, max(o[3][0], .0047) / .0096]); w = e ** -2; return (w * p).sum() / w.sum(), w.sum() ** -.5
for nm, r, o in (("as read", R0, o0), ("gas in the optical discs", R0, o1), ("line shape and size out of the radio discs", R1, o0), ("all of these", R1, o2)): p, e = P(r, o); say(f"place's share, {nm}: {p:+.2f} +- {e:.2f}  ({p / e:.1f} from 0, {(1 - p) / e:.1f} from 1)")
open(HERE + "/opc1_after_gas.out", "w").write("\n".join(Q.L_) + "\n")
