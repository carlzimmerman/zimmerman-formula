"""GWP1 known answers (a) to (c), section 6.  python3 -W ignore -B gwp_check.py -> gwp_check.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from gwp_lib import *
from concurrent.futures import ProcessPoolExecutor
LG = []; bad = 0
def P(s): print(s, flush=True); LG.append(s)
def ok(c, s):
    global bad; bad += not c; P(("PASS " if c else "FAIL ") + s)
def cl(a): return cluster(*a[:5], **a[5])
def ga(a): return galaxy(*a[:4], **a[4])[:4]
def stored(kind, f, tau, j, e, tag=""): return json.load(open(T.BIG + "/runs/%s_%s_t%g_j%g_e%g%s.json" % (kind, f, tau, j, e, tag)))
if __name__ == "__main__":
    W = [("xcop", "canonical", 2., .35, .4), ("clash", "alt", 4., .35, .4), ("clash", "canonical", 0, .35, .25)]
    J = [w + (kw,) for w in W for kw in (dict(Ec=1e9), dict(Ec=1e9, sc=1e9, form=2))] + [w[:2] + (0,) + w[3:] + (dict(Ec=1e-9),) for w in W]
    GJ = [(f, M, 5, 4., dict(kw)) for f, M in (("canonical", 1e10), ("alt", 1e11)) for kw in (dict(Ec=1e9), dict(Ec=1e9, sc=1e9))]
    with ProcessPoolExecutor(8) as ex: X = ex.map(cl, J); Y = list(ex.map(ga, GJ)); X = list(X)
    for i, w in enumerate(W):
        s = np.array(stored(*w)["q"]); d = np.abs(np.array(X[2 * i]["q"]) / s - 1).max(); ok(d < 1e-3, "(a) %s: Ec 1e9 against TCL2's stored run, largest difference at eight radii %.1e" % (w, d))
        P("     the same with s_c 1e9 and the loss only where the push holds: %.3f at 100 kpc, stored %.3f" % (X[2 * i + 1]["q"][1], s[1]))
        n = np.array(stored(w[0], w[1], 0, w[3], w[4], "_nopush")["q"]); o = np.array(X[6 + i]["q"]); ok(abs(o[1] / n[1] - 1) < .02, "(b) %s: Ec 1e-9 against the stored run without a push: at 100 kpc %.4f and %.4f times the law" % (w[:2] + w[3:], o[1], n[1]))
    for a, (rr, R, d, g) in zip(GJ, Y):
        z = np.load(T.ROOT + "/_external_data/heq5/%s_%.0e_HUBBLE_%02d_tau4_y08.npz" % (a[0], a[1], a[2])); e = np.abs(g / z["S"].mean(0)[3] - 1).max(); ok(e < 1e-3, "(a) galaxy %s %.0e, %s: against HEQ5's stored run, largest difference %.1e" % (a[0], a[1], a[4], e))
    import tcl2_check as K                                                                     # (c): its start of a halo at rest
    for f in FT:
        r, m, B, R = K.rest(f); rad = np.array([100., 300., 1000.]); ts = np.linspace(0, 5 / T.TU, 26); n = len(r)
        def x(**k): return call(K.base(f, Mt=B["Mt"], Mbfix=B["Mt"], **k), r.copy(), np.zeros(n), np.zeros(n), m.copy(), np.zeros(n, np.int32), K.far(), K.E0.copy(), K.tiny(), B, ts, rad)[0]
        o = x(); pull = T.G * (o[0, :, 0] + o[0, :, 1]) / (T.A0[f] * rad ** 2); lb = np.log(np.array(B["m"]) / B["m"][-1]); lr = np.log(B["r"]); y = np.where(np.log(r) < lr[0], lb[0] + (lb[1] - lb[0]) / (lr[1] - lr[0]) * (np.log(r) - lr[0]), np.interp(np.log(r), lr, lb)); gm = (T.G * (np.cumsum(m) + B["Mt"] * np.exp(y)) / (T.A0[f] * r * r)).max()
        o2 = x(Ec=2 * gm); o3 = x(Ec=pull[0] / 2); mv = np.abs(o2[..., 0] / o2[0, :, 0] - 1).max(0); c = o3[:, 0, 0] / o3[0, 0, 0]
        ok(mv.max() < .02, "(c) %s: a halo at rest, E_c %.1f = twice its largest pull: moves by %.4f %.4f %.4f in 5 Gyr" % ((f, 2 * gm) + tuple(mv)))
        ok(np.abs(c - 1).max() > .02, "(c) %s: E_c %.2f = half the pull at 100 kpc: the cold mass inside 100 kpc runs from %.3f to %.3f of its start" % (f, pull[0] / 2, c.min(), c.max()))
    P("ALL PASS" if not bad else "%d FAIL" % bad); P(END); open(HERE + "/gwp_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)
