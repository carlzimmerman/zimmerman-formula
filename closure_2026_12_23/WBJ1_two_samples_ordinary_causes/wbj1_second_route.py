# separate arithmetic for WBJ1: least squares with a full covariance matrix, bootstrap over skies, share of hidden stars by interpolation
import json, sys
import numpy as np
P = sys.argv[1]
D = json.load(open(P + "/wbj1_data.json"))["fits"]; S = json.load(open(P + "/wbj1_skies.json"))
sysv = {"canonical": np.array([.0412, .0200]), "alt": np.array([.0300, .0279])}
def z(f, case, tag, raw="cor", idx=None):
    a = [np.array(S["%s|%s|%s" % (s, case, tag)][f]["all"])[:, 0] for s in "UR"]
    if idx is not None: a = [x[i] for x, i in zip(a, idx)]
    m = np.array([x.mean() for x in a]); v = np.array([x.var(ddof=1) for x in a]); g = np.array([D[s + "_" + raw][f]["g"] for s in "UR"])
    w = 1 / (v + sysv[f] ** 2); w /= w.sum(); C = np.diag(v) + np.outer(sysv[f], sysv[f])
    return w @ (g - m) / np.sqrt(w @ C @ w)
rng = np.random.default_rng(1)
for f in ("canonical", "alt"):
    b = "B_" + f
    print(f, "z_N %.4f  z_B %.4f" % (z(f, "f179", "N"), z(f, "f179", b)))
    bs = np.array([[z(f, "f179", t, idx=[rng.integers(0, 64, 64), rng.integers(0, 64, 64)]) for t in ("N", b)] for _ in range(2000)])
    print("   noise from 64 skies: z_N +- %.2f, z_B +- %.2f; share of redraws with z_B <= -3: %.2f, z_N >= 2: %.2f" % (*bs.std(0), (bs[:, 1] <= -3).mean(), (bs[:, 0] >= 2).mean()))
    sh = [0, .06, .179, .373]; n = [z(f, c, "N") for c in ("f0", "f06", "f179", "f373")]; q = [z(f, c, b) for c in ("f0", "f06", "f179", "f373")]
    pn, pq = np.polyfit(sh, n, 1), np.polyfit(sh, q, 1); at = lambda p, v: (v - p[1]) / p[0]
    print("   z_N by share", np.round(n, 2), " z_B", np.round(q, 2))
    print("   share where z_N = 2: %.2f, z_N = 0: %.2f;  z_B = -2: %.2f, z_B = -3: %.2f, z_B = 0: %.2f" % (at(pn, 2), at(pn, 0), at(pq, -2), at(pq, -3), at(pq, 0)))
    for s in "UR":
        print("   %s kappa_fit data %.3f; Newton skies" % (s, D[s + "_cor"][f]["kap"]), {c: "%.3f +- %.3f" % (lambda x: (x.mean(), x.std(ddof=1)))(np.array(S["%s|%s|N" % (s, c)][f]["all"])[:, 1]) for c in ("f0", "f179", "f373", "flat", "e13")})
    d = json.load(open(P + "/wbj1_data.json"))["halves"]; r = []
    for h in ("near", "far"):
        a = np.array(S["R|f179|N"][f][h])[:, 0]; r.append((d["R_cor_" + h][f][0] - a.mean(), a.std(ddof=1)))
    print("   R near and far against Newton's sky: %+.3f +- %.3f and %+.3f +- %.3f, apart by %.1f errors" % (*r[0], *r[1], (r[0][0] - r[1][0]) / np.hypot(r[0][1], r[1][1])))
