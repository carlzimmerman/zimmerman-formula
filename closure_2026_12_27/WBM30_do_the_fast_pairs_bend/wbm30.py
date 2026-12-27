"""WBM30: do the hidden stars of WBM21 A1, above all those that must sit in the too fast pairs, bend the motion between Gaia's third and fourth release? See FROZEN_CRITERIA.md.
argv: lib LAW PART OF     A1's companions for every pair, with the change of motion they make   LAW: old (WBM20's population, A1's main row) truth (the same, drawn anew) zones heavy few many   -> _external_data/wbm30/
      plant LAW PHI PSI FIRST LAST [NOISE [stars]]   made-up changes with known answers, their hidden stars from a set of companions of their own (lib truth); noise gauss | student | two
      read               opens the locked changes
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, time; sys.dont_write_bytecode = True; ARG = sys.argv[1:]; sys.argv[1:] = ["none"]
from pathlib import Path
H30 = Path(__file__).resolve().parent; R_ = H30.parents[1]; O30 = R_ / "_external_data" / "wbm30"; D26 = R_ / "closure_2026_12_26"; sys.path.insert(0, str(D26 / "WBM25_do_the_two_readings_agree"))
from wbm25_world import *
from scipy.optimize import minimize
from scipy.spatial import cKDTree
A1J = A1 / "wbm21_a1_read_can.json"; SLOW, FAST = 1.2, 1.7; KM = 4.74047e-3; GE = np.array([13., 14., 15., 16.])


def wide(n, g, al=1.):
    """scale-free wide orbits, sizes even in ln a: speed across the sky over the circular speed at the separation seen"""
    e = np.minimum(g.random(n) ** (1 / (1 + al)), .995); M = g.uniform(0, 2 * np.pi, n); E = M + .85 * e * np.sign(np.sin(M))
    for _ in range(30): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); w = 1 / (1 - e * np.cos(E)); xd, yd = -np.sin(E) * w, np.sqrt(1 - e * e) * np.cos(E) * w; ci, om = g.uniform(-1, 1, n), g.uniform(0, 2 * np.pi, n); u, v = x * np.cos(om) - y * np.sin(om), x * np.sin(om) + y * np.cos(om); ud, vd = xd * np.cos(om) - yd * np.sin(om), xd * np.sin(om) + yd * np.cos(om); return np.hypot(ud, vd * ci) * np.sqrt(np.hypot(u, v * ci))


def table(): return dict(np.load(O30 / "sample.npz"))


def core():
    """RUWE of stars that hide nothing, by magnitude: middle and width of the undisturbed (low) side"""
    Z = np.load(R_ / "_external_data/wbm6/signs.npz"); r = np.r_[Z["U_ruwe"].ravel(), Z["R_ruwe"].ravel()]; G = np.r_[Z["U_phot_g_mean_mag"].ravel(), Z["R_phot_g_mean_mag"].ravel()]; e = np.quantile(G, np.linspace(0, 1, 13)); c, m, s = [], [], []
    for a, b in zip(e[:-1], e[1:]): q = r[(G >= a) & (G <= b)]; h, ed = np.histogram(q, np.arange(.8, 1.3, .01)); h = np.convolve(h, np.ones(5) / 5, "same"); mo = ed[h.argmax()] + .005; lo = q[q < mo]; c.append((a + b) / 2); m.append(mo); s.append(np.sqrt(((lo - mo) ** 2).mean()))
    return np.array(c), np.array(m), np.array(s)


def make(law, part, of):
    K = table(); i = np.arange(len(K["d"]))[part::of]; fast = K["x"][i] >= SLOW
    for tag, sel, rc in (("slow", ~fast, 48), ("fast", fast, 512)): one(law, K, i[sel], rc, "%s_%s_%d" % (law, tag, part), np.random.default_rng([30, part, rc] + ([1] if law == "truth" else [])))


def one(law, K, i, RC, name, g):
    K = {k: v[i] for k, v in K.items()}; n = len(i); HD = PP.HD; t = lambda x: np.repeat(np.asarray(x, float).reshape(n, 2), RC, 1).ravel(); two = lambda x: np.stack([x, x], 1)
    if law == "zones": A = sys.argv; sys.argv = ["x", "none"]; sys.path.insert(0, str(D26 / "WBM27_heavy_or_light_seen_apart")); import wbm27_sky; sys.argv = A
    V = PP.VAR[{"old": "main", "truth": "main", "zones": "zone"}.get(law, law)]; row = "hidden stars " + law if law in ("heavy", "few", "many") else "main"; p = json.load(open(A1J))[row]["p"]; L = HD.library(t(two(K["d"])), t(two(K["sep"])), t(K["MG"]), t(K["G"]), g); O = {k: L[k].reshape(n, 2 * RC) for k in ("lP", "q", "a", "rho", "dG", "G2", "w2", "m")}; O["s"] = K["sep"][:, None]
    w = HD.rate(O, V["p"]) / RC; w = w * (O["q"] > V.get("qlo", 0)) * (O["q"] < V.get("qhi", 2)); ps, ru = HD.passes(O, V["p"], 1.01); h = w * ps * np.where((O["a"] > 3) & (O["a"] < 100), V["keep"], 1); F = np.clip(h.sum(1) / np.maximum(1 - (w - h).sum(1), .2), 0, .9); F = np.clip(F * np.exp(p[2] * np.log(K["sep"] / 2)), 0, .95)
    r = K["ruwe"].max(1); c = np.digitize(r, REDGE) - 1; ld = np.log(K["d"] / 250); z = p[11:17]; lo = np.array(p)[7 + K["grp"]] + z[2] * ld + z[5] * (K["G"].max(1) / 2 - 7.5) + np.where(c == 1, z[0] + z[3] * ld, 0) + np.where(c == 2, z[1] + z[4] * ld, 0); S = share(np.exp(np.clip(lo, -4, 4)), F)
    # which orbits: those that leave the star's RUWE where Gaia has it
    cg, cm, cs = core(); j = np.repeat([[0] * RC + [1] * RC], n, 0); pick = lambda Q: np.take_along_axis(Q, j, 1); rs, gs = pick(K["ruwe"]), pick(K["G"]); W = {}
    for nm, kr in (("ru", 1.5), ("ru1", 1.), ("ru25", 2.5)): c2 = rs ** 2 - kr * O["w2"]; co = np.sqrt(np.maximum(c2, .01)); W[nm] = np.where(c2 > .25, np.exp(-.5 * ((co - np.interp(gs, cg, cm)) / np.interp(gs, cg, cs)) ** 2) * rs / co, 0)
    W["cut"] = (ru < 1.10) * 1.
    # chance of the pair's speed, given the push of the companion: slow pairs, below SLOW; fast pairs, a kernel at the speed seen
    kx, ky = (L["mu"][:, q].reshape(n, -1) * KM * K["d"][:, None] / K["vc"][:, None] for q in (0, 1)); ow = wide(200000, g); nw = 12 if n > 3000 else 48; P1 = np.zeros((n, 2 * RC)); P0 = np.zeros(n); e = np.maximum(K["ex"] * 1.08, 1e-3)[:, None]; wd = np.maximum(.08, K["ex"])[:, None]; ker = (lambda x: x < SLOW) if name.split("_")[1] == "slow" else (lambda x: np.exp(-.5 * np.minimum(((x - K["x"][:, None]) / wd) ** 2, 60)) / wd)
    for _ in range(nw): b = ow[g.integers(0, len(ow), kx.shape)]; a = g.uniform(0, 2 * np.pi, kx.shape); P1 += ker(np.hypot(b * np.cos(a) + kx + e * g.normal(size=kx.shape), b * np.sin(a) + ky + e * g.normal(size=kx.shape))) / nw
    b = ow[g.integers(0, len(ow), (n, 2000 if n < 3000 else 300))]; a = g.uniform(0, 2 * np.pi, b.shape); P0 = ker(np.hypot(b * np.cos(a) + e * g.normal(size=b.shape), b * np.sin(a) + e * g.normal(size=b.shape))).mean(1); P0b = ker(np.hypot(1.18 * b * np.cos(a) + e * g.normal(size=b.shape), 1.18 * b * np.sin(a) + e * g.normal(size=b.shape))).mean(1)
    dm = L["dmu"].reshape(n, 2 * RC, 2) * np.where(j == 0, 1, -1)[..., None]; f = lambda v: v.astype(np.float32); np.savez(O30 / ("lib_%s.npz" % name), i=i, S=S, h=f(h), P1=f(P1), P0=P0, P0b=P0b, dm=f(dm), a=f(O["a"]), q=f(O["q"]), star=j.astype(np.int8), **{"w_" + k: f(v) for k, v in W.items()}); print(name, "pairs", n, "A1's share %.3f" % S.mean(), flush=True)


def lib(law, tag):
    Z = [np.load(f) for f in sorted(O30.glob("lib_%s_%s_*.npz" % (law, tag)))]; L = {k: np.concatenate([z[k] for z in Z]) for k in Z[0].files}; o = np.argsort(L["i"]); return {k: v[o] for k, v in L.items()}


UR = np.arange(np.log(.1), np.log(400), .12); FI = 6; LR = np.arange(np.log(.01), np.log(900), .02); PAD = 8 * FI          # the table is six times finer in the size of the bend than the curves; ln r every 0.02
_x = (np.arange(160) + .5) / 160; TH, WT = np.pi * _x ** 3, 3 * _x ** 2 / 160          # sizes of a bend and of a change, in errors; angles, dense where the two point the same way


POOL = 32; NQ = 7; KR_, TR_ = (-.05, .65), (.3, 3.6)                                    # the densities are worked out at 7 x 7 values of the error scale and of the wings, and joined by one polynomial (exact enough: see grid.out)
_c = np.cos((np.arange(NQ) + .5) * np.pi / NQ); _n = lambda r: r[0] + (r[1] - r[0]) * (_c + 1) / 2; _VI = np.linalg.inv(np.polynomial.chebyshev.chebvander(_c, NQ - 1)); _D = np.polynomial.chebyshev.chebder(np.eye(NQ))


def cheb(x, r): u = np.clip(2 * (x - r[0]) / (r[1] - r[0]) - 1, -1, 1); V = np.polynomial.chebyshev.chebvander(u, NQ - 1); return V, V[..., :NQ - 1] @ _D * 2 / (r[1] - r[0])


class Tails:
    """density of a whitened change of length r, error scale 1: alone (law), and with a bend of length R in any direction (mix, table). Student wings, exp(t) + 2 degrees; or, for the row TWO, a share exp(t) / 100 of 2.5 times wider errors"""
    KEPT = {}                                                                # shared: the table depends on the wings alone

    def __init__(s, two): s.two = two

    def law(s, q, t):
        if s.two: e = min(np.exp(t) / 100, .5); return (1 - e) * np.exp(-.5 * np.minimum(q, 1400)) + e * np.exp(-.08 * np.minimum(q, 8000)) / 6.25
        nu = np.exp(t) + 2; return np.exp(-(nu / 2 + 1) * np.log1p(q / nu))

    def mix(s, t):
        k = (s.two, round(float(t), 9))
        if k not in s.KEPT:
            if len(s.KEPT) > 20: s.KEPT.clear()
            r, R = np.exp(LR)[:, None], np.exp(UR[0] + .12 / FI * np.arange(-PAD, FI * (len(UR) - 1) + PAD + 1))[None]; s.KEPT[k] = np.log(sum(w * s.law((r - R) ** 2 + 4 * r * R * np.sin(h / 2) ** 2, t) for h, w in zip(TH, WT)) + 1e-300)
        return s.KEPT[k]


class Side:
    """pairs of one kind (slow or fast): A1's odds of a hidden star given sign and speed, and how large a bend it makes in units of Gaia's stated error (a smooth curve per pair; every direction on the sky alike)"""
    one_by_one = False

    def __init__(s, law, tag, K, use=None, how="ru", zone=None, two=False, keep=False):
        L = lib(law, tag); k = np.ones(len(L["i"]), bool) if use is None else use[L["i"]]; L = {a: v[k] for a, v in L.items()}; s.i = i = L["i"]; n = len(i); s.tails = Tails(two); w = L["h"].astype(float) * L["w_" + how]; w0 = w.sum(1); w = w * L["P1"]; f = w.sum(1) / np.maximum(w0, 1e-300); s.O = np.clip(L["S"] / (1 - L["S"]) * f / np.maximum(L["P0"], 1e-9), 0, 1e6); s.OB = np.clip(L["S"] / (1 - L["S"]) * f / np.maximum(L["P0b"], 1e-9), 0, 1e6)
        w = w * (1 if zone is None else (L["a"] >= zone[0]) & (L["a"] < zone[1])); no = w.sum(1) <= 0; w[no] = 1; dm = L["dm"].copy(); dm[no] = 0; s.none = no; T = lambda C: np.linalg.inv(np.linalg.cholesky(C[i])); s.T = np.stack([T(K["C1"]), T(K["C2"])], 1) if s.one_by_one else T(K["C"])[:, None]
        g = np.random.default_rng([30, 7]); st = L["star"].astype(int); ns = s.T.shape[1]; s.W = np.zeros((n, ns, len(UR))); RC = w.shape[1] // 2; r = np.arange(n)[:, None, None]; j = np.broadcast_to(np.arange(2)[None, :, None], (n, 2, RC)); own = j if s.one_by_one else 0 * j; wh, dh = w.reshape(n, 2, RC), (dm * np.where(st == 0, 1, -1)[..., None]).reshape(n, 2, RC, 2)
        # few of a pair's own companions carry weight, so a star borrows those of the stars most like it (magnitude, RUWE, distance, separation of its pair), the bend taken to its own distance
        P = np.stack([K["G"][i] / .25, K["ruwe"][i] / .008, np.repeat(np.log(K["d"][i])[:, None], 2, 1) / .1, np.repeat(np.log(K["sep"][i])[:, None], 2, 1) / .4], 2).reshape(2 * n, 4); nn = cKDTree(P).query(P, POOL if tag == "slow" else 6)[1].reshape(n, 2, -1)
        if tag != "slow": nn[...] = np.arange(2 * n).reshape(n, 2, 1)                                  # the fast pairs have enough of their own, drawn for their own speed
        for c in range(nn.shape[2]):
            m, q = nn[..., c] // 2, nn[..., c] % 2; an = g.uniform(0, 2 * np.pi, (n, 2, RC)); co, si = np.cos(an), np.sin(an); v = dh[m, q] * (K["d"][i][m] / K["d"][i][:, None])[..., None, None]; v = np.stack([v[..., 0] * co - v[..., 1] * si, v[..., 0] * si + v[..., 1] * co], -1); z = np.einsum("njab,njrb->njra", s.T[np.arange(n)[:, None], own[:, :, 0]], v); R = np.sqrt((z ** 2).sum(3)); u = np.clip((np.log(np.maximum(R, 1e-9)) - UR[0]) / .12, 0, len(UR) - 1.001); b = u.astype(int); u -= b
            for e, y in ((b, 1 - u), (b + 1, u)): s.W += np.bincount(((r * ns + own) * len(UR) + e).ravel(), (wh[m, q] * y).ravel(), s.W.size).reshape(s.W.shape)
        E = np.exp(-.5 * ((np.arange(len(UR))[:, None] - np.arange(len(UR))) / 1.2) ** 2); s.W = (s.W @ (E / E.sum(1, keepdims=True))).astype(np.float32); s.W /= s.W.sum((1, 2), keepdims=True)
        G = K["G"][i]; s.nb = len(GE) + 1; s.b = np.digitize(G if s.one_by_one else G.max(1)[:, None], GE); s.far = (K["grp"][i] == 1)[:, None]; s.r = (K["ruwe"][i] if s.one_by_one else K["ruwe"][i].max(1)[:, None]) - 1.03; s.cand = (wh, dh, nn, K["d"][i]) if keep else None

    def set(s, D): s.size(np.sqrt((np.einsum("nsij,nsj->nsi", s.T, D.reshape(len(D), -1, 2)) ** 2).sum(2)))

    def size(s, r):
        """the changes' sizes in errors; from here on only they matter"""
        s.len = r; s.ll = np.log(np.maximum(r, 1e-6)); V = np.array([[s.two_(np.full(r.shape, k), t) for t in _n(TR_)] for k in _n(KR_)]); s.C = np.einsum("ai,bj,ijqns->qnsab", _VI, _VI, np.log(V + 1e-300), optimize=True)

    def both(s, k, t):
        """ln densities (alone, with a bend) of every star or pair, and their slopes by the error scale and by the wings"""
        (K_, Kd), (T_, Td) = cheb(k, KR_), (v[0] for v in cheb(np.array([t]), TR_)); Q = s.C @ T_; return (Q * K_).sum(3), (Q * Kd).sum(3), ((s.C @ Td) * K_).sum(3)

    def lk(s, p): return p[s.b] + p[s.nb] * s.far + 5 * p[s.nb + 1] * s.r

    def two_(s, k, t):
        """per star (or pair): density alone; density with a bend, summed over its size with the weights W"""
        a = s.tails.law(np.exp(2 * (s.ll - k)), t) * np.exp(-2 * k); T = s.tails.mix(t); u = np.clip((s.ll - k - LR[0]) / .02, 0, len(LR) - 1.001); i = u.astype(int); u = u - i; v = PAD - k / .12 * FI; j = np.floor(v).astype(int); v = v - j; m = FI * np.arange(len(UR)); c = (j[..., None] + m).clip(0, T.shape[1] - 2); i = i[..., None]; u, v = u[..., None], v[..., None]
        return a, (s.W * np.exp((1 - u) * ((1 - v) * T[i, c] + v * T[i, c + 1]) + u * ((1 - v) * T[i + 1, c] + v * T[i + 1, c + 1]))).sum(2) * np.exp(-2 * k)

    def join(s, k, t):
        """density of the pair's change with nothing hidden, and with a hidden star; with slopes"""
        (a, b), (ak, bk), (at, bt) = (tuple(v) for v in s.both(k, t))
        if a.shape[1] == 1: A, B = np.exp(a[:, 0]), np.exp(b[:, 0]); return A, B, A[:, None] * ak, B[:, None] * bk, A * at[:, 0], B * bt[:, 0]
        A = np.exp(a.sum(1)); e = np.exp(b - a) * A[:, None]; return A, e.sum(1), A[:, None] * ak, e * bk + e[:, ::-1] * ak, A * at.sum(1), (e * (bt + at[:, ::-1])).sum(1)

    def dens(s, p): return s.join(s.lk(p), p[s.nb + 2])[:2]

    def slow(s, p, phi):
        """minus ln likelihood of slow pairs with phi times A1's odds, and its slope"""
        w = phi * s.O; A, B, Ak, Bk, At, Bt = s.join(s.lk(p), p[s.nb + 2]); f = A + w * B; d = (Ak + w[:, None] * Bk) / f[:, None]; g = np.r_[np.bincount(s.b.ravel(), d.ravel(), s.nb), (d * s.far).sum(), 5 * (d * s.r).sum(), ((At + w * Bt) / f).sum()]; return -(np.log(f / (1 + w)).sum() + prior(p)), -(g - (p - N0) / NS ** 2)

    def draw(s, hid, g, p, noise="student"):
        """made-up changes: hid = which pairs hide a star"""
        n, ns = len(s.i), s.T.shape[1]; k = np.exp(s.lk(p))[..., None]; z = g.normal(size=(n, ns, 2)); nu = np.exp(p[s.nb + 2]) + 2
        if noise == "student": z = z / np.sqrt(g.chisquare(nu, (n, ns)) / nu)[..., None]
        if noise == "two": z = z * np.where(g.random((n, ns)) < .04, 2.5, .97)[..., None]
        D = np.einsum("nsij,nsj->nsi", np.linalg.inv(s.T), z * k); wh, dh, nn, d = s.cand; mass = wh.sum(2)[nn // 2, nn % 2].reshape(n, -1); pick = lambda w: np.minimum((np.cumsum(w, 1) < g.random(n)[:, None] * w.sum(1, keepdims=True)).sum(1), w.shape[1] - 1); c = pick(mass); st, h = c // nn.shape[2], nn.reshape(n, -1)[np.arange(n), c]; j = pick(wh[h // 2, h % 2]); v = dh[h // 2, h % 2, j] * (d[h // 2] / d)[:, None] * (1 if ns == 2 else np.where(st == 0, 1, -1)[:, None]); an = g.uniform(0, 2 * np.pi, n); v = np.stack([v[:, 0] * np.cos(an) - v[:, 1] * np.sin(an), v[:, 0] * np.sin(an) + v[:, 1] * np.cos(an)], 1) * hid[:, None]; D[np.arange(n), st if ns == 2 else 0] += v; return D if ns == 2 else D[:, 0]


class Stars(Side):
    """the two stars one by one: the companion bends one of them, the other has only its error"""
    one_by_one = True


N0 = np.r_[np.full(5, np.log(1.3)), 0., 0., np.log(8.)]; NS = np.r_[np.full(5, .5), .5, 1., 1.2]


def prior(p): return -.5 * (((p - N0) / NS) ** 2).sum()


def fit_slow(A, phi, p0=N0): r = minimize(A.slow, p0, args=(phi,), jac=True, method="L-BFGS-B", options=dict(ftol=1e-10)); return -r.fun, r.x


PH = np.r_[0, .1, .2, .35, .5, .7, .85, 1, 1.25, 1.6, 2, 2.6, 3.5]; PS = np.linspace(0, 1, 101)


def answer(L, grid):
    from scipy.interpolate import CubicSpline
    x = np.linspace(grid[0], grid[-1], 4001); y = CubicSpline(grid, L)(x); i = y.argmax(); a = x[y > y[i] - .5]; return float(x[i]), float(max(a[-1] - x[i], x[i] - a[0]) if 0 < i < 4000 else a[-1] - a[0]), float(y[i] - y[0]), float(y[i] - np.interp(1, x, y))


def share_fast(B, p, use=None):
    a, b = B.dens(p); u = np.ones(len(a), bool) if use is None else use; return np.array([np.log((1 - s) * a[u] + s * b[u] + 1e-300).sum() for s in PS])


def analyse(A, B, K, full=True):
    L, P, p = [], [], N0
    for f in PH: v, p = fit_slow(A, f, p); L.append(v); P.append(p)
    L = np.array(L); r = answer(L, PH); p = P[int(L.argmax())]; x = K["x"][B.i]; out = dict(phi=r, noise=p.round(3).tolist())
    for nm, u in (("fast", x >= FAST), ("middle", x < FAST)): e = B.O[u] / (1 + B.O[u]); out[nm] = answer(share_fast(B, p, u), PS); out[nm + "_A1"] = float(e.mean())
    return out, p


if __name__ == "__main__" and ARG:
    t0 = time.time()
    if ARG[0] == "lib": make(ARG[1], int(ARG[2]), int(ARG[3])); print("%.0f s" % (time.time() - t0))
    if ARG[0] == "plant":
        K = table(); law, phi, psi = ARG[1], float(ARG[2]), float(ARG[3]); nz = ARG[6] if len(ARG) > 6 else "student"; C = Stars if len(ARG) > 7 else Side; A, B, A2, B2 = (C(l, t, K, keep=l == "truth") for l in (law, "truth") for t in ("slow", "fast"))
        for i in range(int(ARG[4]), int(ARG[5])):
            g = np.random.default_rng([30, 9, i, int(10 * phi), int(10 * psi)]); O = phi * A2.O; A.set(A2.draw(g.random(len(O)) < O / (1 + O), g, N0, nz)); B.set(B2.draw(g.random(len(B2.i)) < psi, g, N0, nz)); o, p = analyse(A, B, K)
            print(("stars " if len(ARG) > 7 else "pairs ") + "planted phi %.1f fast %.1f %s sky %d: phi %.2f +- %.2f (over 0 %.1f, over 1 %.1f) | fast %.2f +- %.2f (over 0 %.1f, over all %.1f; A1 %.2f) | middle %.2f +- %.2f (over 0 %.1f; A1 %.2f) | noise %s | %.0f s" % (phi, psi, nz, i, *o["phi"], *o["fast"], o["fast_A1"], *o["middle"][:3], o["middle_A1"], np.exp(p[:5]).round(2).tolist() + [round(float(np.exp(p[7]) + 2), 1)], time.time() - t0), flush=True)
