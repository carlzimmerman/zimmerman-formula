"""OPC1, AFTER THE FACT (the word is already read): radio discs. Does the slope among lone discs outlive the shape of the line and the disc's size? And: is a step hidden by the way companions are chosen?
python3 -B -W ignore opc1_after_radio.py -> opc1_after_radio.out"""
import sys; sys.argv = ["x"]; from opc1_sky import *; import opc1_sky as Q; Q.L_.clear(); from scipy.spatial import cKDTree
KB = os.path.join(HERE, "..", "..", "closure_2026_12_22", "KMP1B_blind_crowding"); sys.path[:0] = [KB, os.path.join(HERE, "..", "..", "closure_2026_12_22", "KMP1_kappa_as_a_gauge")]; import b_samples as B; import kmp1 as K
f = np.load(X + "/opc1/radio.npz"); nr = np.load(X + "/opc1/near_radio.npz"); a = B.atlas(); B0 = K.base; EX = {}; F_ = {}
def extras():
    tree = cKDTree(B.unit(a.ra.values, a.dec.values)); q = lambda *k: None; o = {}
    for src, d in (("fashi", B.fashi(a, tree, log=q)), ("alfalfa", B.alfalfa(a, tree, log=q))):
        d = d[0] if isinstance(d, tuple) else d; t = K.discs(src); r, i = cKDTree(B.unit(d.ra.values, d.dec.values)).query(t["n"]); ok = r < 60 / 206265; W20, W = np.maximum(d.W20.values[i], 1), d.W.values[i]; s = np.clip(np.log10(W20 / W), 0, .6); z = np.log10(d.d26.values[i] * t["D"]); s[~ok] = np.nan; z[~ok] = np.nan; o[src] = dict(shape=np.where(np.isfinite(s), s, np.nanmedian(s)), size=np.where(np.isfinite(z), z, np.nanmedian(z)), ok=ok); say(src, "discs", len(ok), "matched to their line shape and size", int(ok.sum()))
    return o
def rad(extra=(), sel=lambda t, u: True, ft="canonical"):
    o = []
    for src in ("fashi", "alfalfa"):
        t = K.discs(src); e = EX[src]
        def base(t, camera=True, decl=False):
            N, j = B0(t, camera, decl); z = lambda v: (v - v.mean()) / v.std(); return (np.c_[(N, *[c for q in extra for c in (z(e[q]), z(e[q]) ** 2)])] if extra else N), j
        K.base = base; m = K.Map(t, ft); K.base = B0; u = f[src + "_use"] & sel(t, src); N = m.N[u]; N = N[:, np.abs(N).sum(0) > 0]; o.append((src, (m.u * m.sd)[u], m.sd[u] ** -2., N, f[src + "_y"][u], f[src + "_lone"][u], t["pos"][u], m.cell[u], m.S[u], nr[src][1][u] < .5))
    return o
def put(nm, A): j = join(A); say(f"{nm:44s} n {sum(len(a[1]) for a in A):5d}  lone {j[2][0]:+.4f} +- {j[3][0]:.4f}  step {j[2][1]:+.4f} +- {j[3][1]:.4f}  all {j[2][2]:+.4f} +- {j[3][2]:.4f}")
if __name__ == "__main__":
    EX.update(extras()); put("as read", rad()); put("line shape out too", rad(("shape",))); put("size out too", rad(("size",))); put("line shape and size out", rad(("shape", "size")))
    put("star mass below 10", rad(sel=lambda t, s: t["ms"] < 10)); put("star mass above 10", rad(sel=lambda t, s: t["ms"] >= 10)); put("gas-rich half", rad(sel=lambda t, s: t["x"] >= np.median(t["x"]))); put("gas-poor half", rad(sel=lambda t, s: t["x"] < np.median(t["x"])))
    put("tilt 45 to 60", rad(sel=lambda t, s: t["inc"] < 60)); put("north of dec 20", rad(sel=lambda t, s: t["dec"] >= 20)); put("south of dec 20", rad(sel=lambda t, s: t["dec"] < 20))
    # does shape or size go with the crowd among lone discs?
    for q in ("shape", "size"):
        for a_, src in zip(rad(), ("fashi", "alfalfa")): v = EX[src][q][f[src + "_use"]]; k = a_[5]; N = a_[3][k]; y = v[k]; r = y - N @ np.linalg.lstsq(N, y, rcond=None)[0]; b, h = slope(y, np.ones(k.sum()), N, a_[4][k]); say(f"   lone discs, log {q} per unit of y, {src}: {b:+.4f} +- {cubes(a_[6][k], h * r, np.random.default_rng(3), shifts=4):.4f}")
    open(HERE + "/opc1_after_radio.out", "w").write("\n".join(Q.L_) + "\n")
