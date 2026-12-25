"""WBM17: the reading by the frozen rules. Steps: templates ROW FOOT BOOST | cal ROW FOOT TRUTH n SEED | read (once; opens the real motions) . Rows as numbered in the rules."""
import json, os, sys
from scipy.stats import chi2
from wbm17_fit import *
ROWS = {"main": {}, "near": dict(far=False), "far": dict(far=True), "p1500": dict(pmax=1500.), "err10": dict(errmax=.10), "g17": dict(g=17.), "kind1": dict(kind=1), "pubshape": dict(shape="pub"), "size16": dict(size=(1.6, 1.6, 1.6)), "eh14": dict(eh=1.4), "alike": dict(alike=True), "close": dict(smin=.3)}
OWN = os.environ.get("WBM17_SHAPES") == "own"; TAG = "own_" if OWN else ""; FH = .18 if OWN else .09      # second pass: addendum A
CAL = OUT / (TAG + "cal"); CAL.mkdir(exist_ok=True); FIT8 = json.loads((OLD / "wbm8_fit.json").read_text())["main"]


def setup(row):
    o = ROWS[row]; D = dict(np.load(OUT / "table.npz")); q = (D["s"] > o.get("smin", 2.)) & (D["s"] < 30) & (D["err"] < o.get("errmax", .15)) & (D["per"] < o.get("pmax", 1e9)) & (np.maximum(D["G1"], D["G2"]) < o.get("g", 99))
    if "far" in o: q &= D["far"] == o["far"]
    if "kind" in o: q &= (D["ka"] != 2) & (D["kb"] != 2)
    D = dress(cut(D, q)); D["row"] = np.flatnonzero(q); return D, o


def shape(D, o, seed):
    """alpha of every pair; seed None = the middle values"""
    if o.get("shape") == "pub": c = np.array([1.30, 1.32, 1.17]); c = c if seed is None else np.random.default_rng([5, seed]).normal(c, [.05, .07, .15]); return W.alpha_pub(D["s"], c)
    if OWN: j = json.loads((OUT / "own_shapes.json").read_text())["size16" if "size" in o else "main"]; c = np.array(j["c"]) if seed is None else W.draw_corners(np.array(j["c"]), np.array(j["V"]), 1, 7000 + seed)[0]; return W.alpha_of(D["s"], np.r_[c[0], c])
    c = np.array(FIT8["c"]) if seed is None else W.draw_corners(np.array(FIT8["c"]), np.array(FIT8["V"]), 1, 7000 + seed)[0]; return W.alpha_of(D["s"], c)


def weights(D, o, ft):
    w = np.ones(len(D["s"]))
    if o.get("alike"):
        y = D["gN"] / W.A0[ft]; c = np.zeros(len(y), int)
        for k in ("d", "G1", "per"): c = 3 * c + np.digitize(D[k], np.quantile(D[k][y < 1], [1 / 3, 2 / 3]))
        a, b = np.bincount(c[y < 1], minlength=27) / (y < 1).sum(), np.bincount(c[y > 4], minlength=27) / (y > 4).sum(); w[y > 4] = np.minimum((a / np.maximum(b, 1e-4))[c[y > 4]], 5); w[y > 4] /= w[y > 4].mean()
    return w


def extra(o): return dict(size=o.get("size", SIZE), eh=o.get("eh", 1.))


def tfile(row, ft, j): return OUT / (TAG + "t_%s_%s_%d.npy" % (row, ft, j))


def template(row, ft, jb, nrep=36):
    D, o = setup(row); k = cls(D, ft); w = weights(D, o, ft); al = shape(D, o, None); H = np.zeros((2, 7, 140)); R = list(ROWS).index(row)
    for h in (0, 1):
        for q, reps in ((k < 4, nrep), (k >= 4, max(nrep // 6, 3))):
            E = cut(D, q); E["L"] = tuple(x[q] for x in D["L"])
            for r in range(reps):
                v = made(E, al[q], 10 ** 6 * (1 + R) + 10 ** 5 * (ft == "alt") + 10 ** 4 * jb + 10 ** 3 * h + r, lawof(ft, BET[jb]), f=float(h), **extra(o)); x = np.log(np.hypot(v[:, 0], v[:, 1]) / E["vc"]); ok = np.isfinite(x); H[h] += np.histogram2d(k[q][ok], np.clip(x[ok], -4.49, 2.49), [np.arange(8), LX], weights=w[q][ok])[0]
    H = gaussian_filter1d(H, 1.2, axis=2, mode="nearest") + 1e-3; np.save(tfile(row, ft, jb), H / H.sum(2, keepdims=True) / DX)


class Fit2(Fit):
    def __init__(self, row, ft):
        self.ft = ft; self.lT = np.log(np.array([np.load(tfile(row, ft, j)) for j in range(4)])); self.mid = .5 * (LX[1:] + LX[:-1]); self.cf = np.tensordot(np.linalg.inv(np.vander(BET, 4, increasing=True)), self.lT, 1)

    def nll(self, p, x, k, w=1.):
        beta, kap, h = p; T = self.dens(np.clip(beta, -1.5, 2.5)); d = (1 - h) * T[0] + h * T[1]; u = np.clip((x - kap - self.mid[0]) / DX, 0, 138.999); i = u.astype(int); t = u - i; q = (1 - t) * d[k, i] + t * d[k, i + 1]; return -(w * np.log(np.maximum(q, 1e-9))).sum() + 5e3 * max(0, -h) ** 2 + 5e3 * max(0, h - .9) ** 2 + 1e3 * max(0, abs(beta - .5) - 1.9) ** 2

    def __call__(self, D, v, w):
        x = np.log(np.hypot(v[:, 0], v[:, 1]) / D["vc"]); ok = np.isfinite(x); x, k, w = np.clip(x[ok], -4.4, 2.4), cls(D, self.ft)[ok], w[ok]
        r = min((minimize(self.nll, (b, 0., .1), args=(x, k, w), method="Nelder-Mead", options=dict(initial_simplex=[(b, 0, .1), (b + .4, 0, .1), (b, .05, .1), (b, 0, .2)], xatol=1e-3, fatol=1e-2, maxiter=400)) for b in (0., 1.)), key=lambda r: r.fun); return [*r.x, r.fun]


def numbers(D, v, F, w, ft):
    """beta, scale, h, -ln L, registered gamma, five means of cos 2 psi, and gate 4's difference"""
    x = np.hypot(v[:, 0], v[:, 1]) / D["vc"]; y = D["gN"] / W.A0[ft]; q = W.q_of(D, v); b = np.digitize(D["s"], [3, 4.5, 7, 11]); ok = np.isfinite(q); s = (y > 4) & np.isfinite(x); m = np.median(D["err"][y > 4])
    return np.array(F(D, v, w) + [W.gamma(D["gN"], x, ft, MOD, range(900, 904))[0]] + [q[ok & (b == j)].mean() for j in range(5)] + [np.log(np.median(x[s & (D["err"] > m)]) / np.median(x[s & (D["err"] <= m)]))])


MOD = W.model_medians(); SYS = .1


def cal(row, ft, tr, n, seed):
    D, o = setup(row); F = Fit2(row, ft); w = weights(D, o, ft); R = list(ROWS).index(row); r = []
    for i in range(n): s = 10 ** 8 + 10 ** 6 * R + 10 ** 5 * (ft == "alt") + 10 ** 4 * int(tr) + 1000 * seed + i; r.append(numbers(D, made(D, shape(D, o, s), s, lawof(ft, tr), f=FH, **extra(o)), F, w, ft))
    np.save(CAL / ("%s_%s_%d_%d.npy" % (row, ft, tr, seed)), np.array(r))


def got(row, ft, tr): return np.concatenate([np.load(f) for f in sorted(CAL.glob("%s_%s_%d_*.npy" % (row, ft, tr)))])


half = lambda b: .5 * (np.quantile(b, .84) - np.quantile(b, .16))


def forecast():
    for row in ROWS:
        if OWN and row == "pubshape": continue
        for ft in ("can", "alt"):
            N, L = got(row, ft, 0), got(row, ft, 1); eN, eL = np.hypot(half(N[:, 0]), SYS), np.hypot(half(L[:, 0]), SYS); print("%-9s %s pairs %d | Newton skies beta %.2f, error %.2f, h %.3f; law's skies %.2f, %.2f | if Newton holds %.1f errors from the law, if the law holds %.1f from Newton | gamma %.3f / %.3f" % (row, ft, len(setup(row)[0]["s"]), N[:, 0].mean(), eN, N[:, 2].mean(), L[:, 0].mean(), eL, (L[:, 0].mean() - N[:, 0].mean()) / eL, (L[:, 0].mean() - N[:, 0].mean()) / eN, N[:, 4].mean(), L[:, 4].mean()))


def judge(row, M):
    """one row on both footings: distances from Newton and from the law, the second way, the gates"""
    D, o = setup(row); v = M[D["row"]]; out = {}
    for ft in ("can", "alt"):
        w = weights(D, o, ft); r = numbers(D, v, Fit2(row, ft), w, ft); N, L = got(row, ft, 0), got(row, ft, 1); eN, eL = np.hypot(half(N[:, 0]), SYS), np.hypot(half(L[:, 0]), SYS); zN, zL = (r[0] - N[:, 0].mean()) / eN, (r[0] - L[:, 0].mean()) / eL; S = N if abs(zN) < abs(zL) else L
        gam = lambda A: (A[:, 4] - N[:, 4].mean()) / (L[:, 4].mean() - N[:, 4].mean()); sh = gam(r[None])[0]; dif = sh - r[0]; dS = gam(S) - S[:, 0]; zg = (dif - dS.mean()) / np.hypot(half(dS), SYS)
        lik = np.mean(S[:, 3] > r[3]); q = S[:, 5:10]; c2 = (((r[5:10] - q.mean(0)) / q.std(0, ddof=1)) ** 2).sum(); g4 = (r[10] - S[:, 10].mean()) / S[:, 10].std(ddof=1)
        out[ft] = dict(beta=r[0], scale=r[1], h=r[2], zN=zN, zL=zL, eN=eN, eL=eL, share=sh, sharerr=half(gam(S)), zg=zg, gamma=r[4], likelier=lik, chi2=c2, pdir=float(chi2.sf(c2, 5)), q=r[5:10].round(3).tolist(), qs=q.mean(0).round(3).tolist(), g4=g4, g4raw=r[10], g4sky=S[:, 10].mean(), base=(N[:, 0].mean(), L[:, 0].mean()), n=len(D["s"]))
    return out


def word(o, gates=True):
    z = list(o.values()); near = lambda a, b, t: all(abs(q[a]) < 2 and abs(q[b]) >= t for q in z)
    w = "CANNOT TELL"
    if near("zN", "zL", 3): w = "FAVOURS NEWTON"
    elif near("zL", "zN", 3): w = "FAVOURS THE BOOST"
    elif near("zN", "zL", 2): w = "LEANS NEWTON"
    elif near("zL", "zN", 2): w = "LEANS TO THE BOOST"
    elif all(abs(q["zN"]) >= 3 and abs(q["zL"]) >= 3 for q in z): w = "NEITHER"
    if gates:
        if any(abs(q["zg"]) > 2 for q in z): w += " -> CANNOT TELL (the second way does not agree)"
        if any(abs(q["g4"]) > 2.5 for q in z): w += " -> CANNOT TELL (gate 4)"
    return w


def read():
    need = [(r, f, t) for r in ROWS if not (OWN and r == "pubshape") for f in ("can", "alt") for t in (0, 1)]; assert all(len(got(*k)) >= (100 if k[0] == "main" else 40) for k in need), "calibration not complete"
    Z = np.load(OUT / "locked_motion.npz"); T = np.load(OUT / "table.npz"); assert np.array_equal(Z["id1"], T["id1"]) and np.array_equal(Z["id2"], T["id2"]); M = Z["dv"]; R = {}
    for row in ROWS:
        if OWN and row == "pubshape": continue
        o = R[row] = judge(row, M); print("\n%-9s %d pairs   %s" % (row, o["can"]["n"], word(o, row == "main")))
        for ft, q in o.items():
            print("   %s beta %.2f  (Newton skies %.2f +- %.2f, law's %.2f +- %.2f)  %.1f errors from Newton, %.1f from the law | scale %.3f, h %.3f | gamma %.4f = share %.2f +- %.2f, against beta %.1f errors" % (ft, q["beta"], q["base"][0], q["eN"], q["base"][1], q["eL"], q["zN"], q["zL"], q["scale"], q["h"], q["gamma"], q["share"], q["sharerr"], q["zg"]))
            if row in ("main", "near", "far"): print("      G2: %.2f of the skies fit worse %s | G3: directions %s, skies %s, chi2 %.1f for 5, chance %.3f %s | G4: %.3f, skies %.3f, %.1f errors %s" % (q["likelier"], "PASS" if q["likelier"] >= .01 else "FAIL", q["q"], q["qs"], q["chi2"], q["pdir"], "PASS" if q["pdir"] > .01 else "FAIL", q["g4raw"], q["g4sky"], q["g4"], "PASS" if abs(q["g4"]) < 2.5 else "FAIL"))
    (OUT / (TAG + "read.json")).write_text(json.dumps(R, indent=1, default=float))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "template": template(a[1], a[2], int(a[3]))
    if a[0] == "cal": cal(a[1], a[2], float(a[3]), int(a[4]), int(a[5]))
    if a[0] == "forecast": forecast()
    if a[0] == "read": read()
