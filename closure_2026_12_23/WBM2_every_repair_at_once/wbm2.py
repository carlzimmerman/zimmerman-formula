#!/usr/bin/env python3
"""WBM2, skies and reading (rules: FROZEN_CRITERIA.md, aec292be05).  OUT holds pairs.npz of wbm2_data.py.
  python3 -B wbm2.py templates OUT NPROC            directions of made-up pairs for alpha = 0 to 3                 -> OUT/templates.json
  python3 -B wbm2.py known OUT NPROC                K2 and K3, no real pair's motion is used                      -> wbm2_known.json
  python3 -B wbm2.py shapes OUT                     alpha(s) from the real directions                             -> wbm2_shapes.json
  python3 -B wbm2.py sky OUT NPROC [case ...]       64 skies per case, gravity and sample                         -> OUT/sky_*.json
The word is read by read_wbm2.py. Engine: WBJ1 (observe, as_seen, hidden, kicks, the cut on fast pairs).
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os, time
import multiprocessing as mp
import numpy as np
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "WBJ1_two_samples_ordinary_causes"))
import wbj1 as W, wbj1_cut  # noqa: E402
wbj1_cut.patch(W.M); H, M, nz, wbp, TL = W.H, W.M, W.nz, W.wbp, W.TL
FOOTS = W.FOOTS; WIDE_CUT, WIDE_VT = M.cut_mask, M.vt_cut_pass
_sys = M.systemic_draw


def _still(l, b, d, zv):
    e, n, rv = _sys(l, b, d, zv); return e, n, 0 * rv


M.systemic_draw = _still                                                 # the line-of-sight speed term is taken out of the data
SYS = {"U": {"canonical": .0412, "alt": .0300}, "R": {"canonical": .0200, "alt": .0279}}
AL = np.arange(0, 3.01, .25); TAL = np.arange(0, 3.01, .25); NORB = 1_000_000; NSKY = 64; NTEMP, NTEST, NEXP = 48, 48, 64
SB = {"c": np.array([.3, .6, 1.2, 2.0]), "w": np.array([2, 3, 4.5, 7, 11, 30.0])}
CORNER = np.log([.6, 2.5, 8, 20]); PLANT = np.array([1.5, 1.4, 1.1, 1.0])
PUB = (np.log([.6, 1.78, 5.62, 17.8]), np.array([1.30, 1.30, 1.32, 1.17]), np.array([.055, .055, .085, .145]))
SLOWF = {"U": .14, "R": .25}; YR30 = 30 * TL.YR
GRAV = {"N": (None, None)}
GRAV.update({"B_" + f: (W.FLOOR[f], H.FOOT[f]) for f in FOOTS})
CASES = {"main": {}, "cross": dict(shape="cross"), "published": dict(shape="published"), "nohidden": dict(f=0.0), "hidden373": dict(f=.373),
         "slow": dict(slow=True), "one135": dict(shape=1.35), "thermal": dict(shape=1.0),
         "steeper": dict(size="steeper"), "rawsizes": dict(size="raw")}
SIZES = {"steeper": ((5.0, .4),), "raw": ((4.0, .2), (10.0, 1.0))}       # beyond each size the law a^-1.6 is steeper by so much more
GL = {}


# ------------------------------------------------------------------ orbits
def make_pools():
    P = [nz.orbit_pool(NORB, W.Ecc(np.random.default_rng([M.POOL_SEED, i]), 1 / (1 + a))) for i, a in enumerate(AL)]
    big = {k: np.concatenate([p[k] for p in P]) for k in ("u", "vx", "vy", "phi", "zl")}
    big["parts"] = [(p["u"], p["W"]) for p in P]; return big


def draw(pool, s, alpha, rng, lo=1.0, hi=60.0):
    """an orbit for every pair: eccentricities as e^alpha with the pair's own alpha, semi-major axes as a^-1.6 on [lo, hi] kAU."""
    x = np.clip(alpha, AL[0], AL[-1]) / .25; g = np.floor(x).astype(int); g = np.minimum(g + (rng.random(len(s)) < x - g), len(AL) - 1)
    r = rng.random(len(s)); out = np.zeros(len(s), int)
    for j in np.unique(g):
        i = np.flatnonzero(g == j); u, V = pool["parts"][j]; i0, i1 = np.searchsorted(u, s[i] / hi, "left"), np.searchsorted(u, s[i] / lo, "right")
        k = np.searchsorted(V, V[i0] + r[i] * (V[i1] - V[i0]), "right") - 1; out[i] = np.clip(k, i0, i1 - 1) + j * NORB
    return out


def draw_sized(pool, s, alpha, rng, lo, size):
    """the same with a steeper law of orbit sizes beyond the given ones (drawn again until kept)."""
    out = draw(pool, s, alpha, rng, lo); todo = np.arange(len(s))
    for _ in range(200):
        a = s[todo] / pool["u"][out[todo]]; keep = np.ones(len(todo))
        for a0, x in SIZES[size]:
            keep *= np.minimum(1, (a / a0) ** -x)
        todo = todo[rng.random(len(todo)) > keep]
        if not len(todo):
            break
        out[todo] = draw(pool, s[todo], alpha[todo], rng, lo)
    return out


def alpha_of(s, val, at=CORNER):
    return np.clip(np.interp(np.log(s), at, val), 0, 3)


def slow_kicks(c, num, rng):
    """TRIP1's hidden stars, only those with periods over 30 years."""
    out = np.zeros((len(num), 2)); i = np.flatnonzero(num); n = len(i)
    if n:
        q = rng.uniform(.02, 1, n); eo = np.clip(rng.uniform(0, 1, n) ** (1 / (1 + TL.GAMMA_E)), 0, TL.EOUT_CAP)
        top = np.maximum(.342 * (1 - eo) ** 2, .01) * c["sep_kAU"][i] * H.KAU; r = rng.uniform(.3, 1, n); M23 = (c["M1_msun"] + c["M2_msun"])[i] * r / (1 + r) * (1 + q)
        low = (TL.G * M23 * TL.MSUN * YR30 ** 2 / (4 * np.pi ** 2)) ** (1 / 3); a = np.exp(rng.uniform(np.log(low), np.log(np.maximum(top, low * 1.0001))))
        v = TL.fpb_of_q(q) * TL.inner_avg_velocity(a, np.sqrt(rng.uniform(0, 1, n)), M23, rng); out[i] = rng.normal(0, 1, (n, 2)) * (v / np.sqrt(3) / 1e3)[:, None]
    return out


# ------------------------------------------------------------------ one made-up sample
def close_mask(o, star, dwin):
    p1, p2 = o["p1"], o["p2"]; e1, e2 = star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
        ok = (o["dist"] >= dwin[0]) & (o["dist"] < dwin[1]) & (p1 / e1 >= 40) & (p2 / e2 >= 40) & (abs(1000 / p1 - 1000 / p2) < np.minimum(4 * sd, 8))
        return ok & (o["sep_au"] > 300) & (o["sep_au"] < 2000) & (o["Mt"] > .464) & (o["Mt"] < 4.31) & wbj1_cut.allowed(o, star)


def sample(Z, s, name="main"):
    c = {k: Z["%s_%s|%s" % (s, name, k)] for k in W.COLS if k != "v_perp_kms"}; b = s[-1]
    star = M.load_star_errors(os.path.join(W.EXT[b], "stage_A.npz"), os.path.join(W.EXT[b], "stage_G_corr_primary.npz"), c["source_id1"], c["source_id2"], missing_corr_zero=s[0] == "c")
    for n in "12":
        star["bias" + n] = Z["%s_%s|bias%s" % (s, name, n)]
    star = {k: v for k, v in star.items() if isinstance(v, np.ndarray)}
    return dict(c=c, star=star, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"), dw=W.DWIN[b], close=s[0] == "c")


def made(s, k, alpha, grav="N", f=W.F0, slow=False, size=None):
    """sample s once more, sky number k: scaled speed, acceleration, separation, direction q of every pair."""
    G = GL[s]; c, star, L1, L2, P = G["c"], G["star"], G["L1"], G["L2"], GL["pool"]; ginf, a0 = GRAV[grav]; lo = .1 if G["close"] else 1.0
    n = len(c["sep_kAU"]); al = np.broadcast_to(alpha, n); pick = (lambda s_, a_, r_: draw_sized(P, s_, a_, r_, lo, size)) if size else (lambda s_, a_, r_: draw(P, s_, a_, r_, lo)); M.cut_mask = close_mask if G["close"] else WIDE_CUT
    M.vt_cut_pass = (lambda o, st, a, b, i, r: np.ones(len(i), bool)) if G["close"] else WIDE_VT
    rng = np.random.default_rng([M.SEED0, k, n]); kr = np.random.default_rng([M.SEED0, k, 88, n]); oi = pick(c["sep_kAU"], al, rng)
    z1, z2, zv = (rng.standard_normal((n, 3)) for _ in range(3)); kicks = slow_kicks if slow else W.kicks
    num = (kr.random(n) < (SLOWF[s[-1]] if slow else f)).astype(int); kick = kicks(c, num, kr); todo = np.arange(n); sub = lambda d, i: {q: v[i] for q, v in d.items()}
    for _ in range(M.SEL_ITERS):                                         # a pair is drawn again until it passes the real cuts
        cs, ss = sub(c, todo), sub(star, todo)
        o = W.as_seen(W.observe(cs, ss, L1[todo], L2[todo], P, oi[todo], z1[todo], z2[todo], zv[todo], kick[todo], ginf, a0), ss)
        ok = M.cut_mask(o, ss, G["dw"]); j = np.flatnonzero(ok); okv = np.zeros(len(todo), bool)
        if len(j):
            okv[j] = M.vt_cut_pass(o, ss, L1[todo], L2[todo], j, rng)
        todo = todo[~(ok & okv)]; m = len(todo)
        if not m:
            break
        oi[todo] = pick(c["sep_kAU"][todo], al[todo], rng)
        z1[todo], z2[todo], zv[todo] = (rng.standard_normal((m, 3)) for _ in range(3)); kick[todo] = kicks(sub(c, todo), num[todo], kr)
    o = W.observe(c, star, L1, L2, P, oi, z1, z2, zv, kick, ginf, a0); d = o["pm1"] - o["pm2"]; pa = np.radians(c["pa_deg"])
    q = 2 * (d[:, 0] * np.sin(pa) + d[:, 1] * np.cos(pa)) ** 2 / (d ** 2).sum(1) - 1
    return dict(vt=o["vt"], gN=o["gN"], sk=o["sk"], q=q, left=len(todo))


def gammas(gN, vt, seeds, foots=FOOTS):
    return {f: np.mean([H.gamma_fit(gN, vt, f, np.random.default_rng([7, i]))[:3:2] for i in range(seeds)], 0).tolist() for f in foots}


def means(sk, q, close):
    e = SB["c" if close else "w"]; b = np.digitize(sk, e) - 1; out = []
    for j in range(len(e) - 1):
        m = b == j; out.append([float(q[m].mean()), float(q[m].std() / np.sqrt(m.sum())), int(m.sum())])
    return out


# ------------------------------------------------------------------ alpha(s) from mean directions
def fit_shapes(Q, T, use, prior=1.5):
    """Q[s] = [(mean q, error, n) per bin]; T[s] = templates (alpha, bin). Returns corners, covariance, chi2, bins.
    A wide prior (1 +- 1.5 on every corner) keeps a corner without pairs finite."""
    def res(v):
        r = []
        for s in use:
            for j, (m, e, n) in enumerate(Q[s]):
                a = np.clip(np.interp(GL["ls"][s][j], CORNER, v), 0, 3); r.append((np.interp(a, TAL, np.array(T[s])[:, j]).mean() - m) / e)
        return np.r_[r, (v - 1) / prior]
    z = least_squares(res, np.full(4, 1.2), diff_step=.02); C = np.linalg.inv(z.jac.T @ z.jac); r = res(z.x)
    return z.x, C, float((r[:-4] ** 2).sum()), len(r) - 4


def set_ls(Z):
    GL["ls"] = {}
    for s in ("U", "R", "cU", "cR"):
        sk = Z[s + "_main|sep_kAU"]; e = SB["c" if s[0] == "c" else "w"]; b = np.digitize(sk, e) - 1; GL["ls"][s] = [np.log(sk[b == j]) for j in range(len(e) - 1)]


def tjob(x):
    s, a, k = x; o = made(s, 5000 + k, TAL[a]); return s, a, [m[0] for m in means(o["sk"], o["q"], s[0] == "c")]


def kjob(x):
    s, k, grav, v = x; o = made(s, 9000 + k, alpha_of(GL[s]["c"]["sep_kAU"], np.array(v)), grav)
    return dict(s=s, k=k, grav=grav, v=list(v), g=None if s[0] == "c" else gammas(o["gN"], o["vt"], 4), q=means(o["sk"], o["q"], s[0] == "c"))


def corners(case, s, k, J):
    """the corners of sky k: drawn from their errors, the same draw for near and far."""
    sh = CASES[case].get("shape", "all"); z = np.random.default_rng([31, k]).standard_normal(4)
    if isinstance(sh, float):
        return CORNER, np.full(4, sh)
    if sh == "published":
        return PUB[0], PUB[1] + PUB[2] * np.r_[z[1], z[1:]]
    if sh == "cross":
        F = J["R+cR" if s == "U" else "U+cU"]; z = np.random.default_rng([32 if s == "U" else 33, k]).standard_normal(4)
    else:
        F = J["all"]
    return CORNER, np.array(F["corners"]) + np.linalg.cholesky(np.array(F["cov"])) @ z


def sjob(x):
    case, s, k, grav = x; kw = {q: v for q, v in CASES[case].items() if q != "shape"}; at, v = corners(case, s, k, GL["J"])
    o = made(s, k, alpha_of(GL[s]["c"]["sep_kAU"], v, at), grav, **kw)
    return dict(k=k, g=gammas(o["gN"], o["vt"], 4, FOOTS if grav == "N" else (grav[2:],)), left=o["left"], q=[m[0] for m in means(o["sk"], o["q"], False)])


def setup(out, which):
    Z = np.load(os.path.join(out, "pairs.npz")); H.models(); set_ls(Z); t = time.time(); GL["pool"] = make_pools()
    for s in which:
        GL[s] = sample(Z, s)
    print("orbits and samples ready, %.0f s" % (time.time() - t), flush=True); return Z


# ------------------------------------------------------------------ steps
def templates(out, nproc):
    setup(out, ("U", "R", "cU", "cR")); jobs = [(s, i, k) for k in range(NTEMP) for i in range(len(TAL)) for s in ("R", "U", "cU", "cR")]
    with mp.get_context("fork").Pool(nproc) as P:
        r = P.map(tjob, jobs, chunksize=1)
    T = {s: [np.mean([q for x, i, q in r if x == s and i == j], 0).tolist() for j in range(len(TAL))] for s in ("U", "R", "cU", "cR")}
    json.dump(T, open(os.path.join(out, "templates.json"), "w"))
    for s in T:
        print(s, "mean q per bin at alpha 0, 1, 2, 3:", [np.round(T[s][i], 3).tolist() for i in (0, 4, 8, 12)])


def known(out, nproc):
    setup(out, ("U", "R", "cU", "cR")); T = json.load(open(os.path.join(out, "templates.json"))); p0 = tuple(PLANT); al = ("U", "R", "cU", "cR")
    jobs = [(s, k, g, p0) for k in range(NTEST) for s in al for g in (("N",) if s[0] == "c" else GRAV)]; shift = [tuple(PLANT + .4 * np.eye(4)[i]) for i in (1, 2, 3)]
    jobs += [(s, 100 + k, g, v) for v in [p0] + shift for k in range(NEXP) for s in "UR" for g in GRAV]
    with mp.get_context("fork").Pool(nproc) as P:
        r = P.map(kjob, jobs, chunksize=1)
    E = {}; pick = [(g, f) for g in GRAV for f in (FOOTS if g == "N" else (g[2:],))]
    for s in "UR":                                                       # the expected value as a straight-line function of the corners
        for g, f in pick:
            m = {v: np.array([x["g"][f][0] for x in r if x["s"] == s and x["grav"] == g and x["k"] >= 100 and x["v"] == list(v)]) for v in [p0] + shift}
            E[s, g, f] = (m[p0].mean(), np.r_[0, [(m[v].mean() - m[p0].mean()) / .4 for v in shift]], m[p0].std(ddof=1))
    J = {"K2": {}, "K3": {}, "expected": {"%s %s %s" % k: [round(float(x), 4) for x in np.r_[v[0], v[1], v[2]]] for k, v in E.items()}}; V, CV = [], {}
    for k in range(NTEST):
        Q = {x["s"]: x["q"] for x in r if x["k"] == k and x["grav"] == "N"}; v, C, c2, nb = fit_shapes(Q, T, al); V.append(np.r_[v, np.sqrt(np.diag(C)), c2]); CV[k] = (v, C)
    V = np.array(V); mean, sd = V[:, :4].mean(0), V[:, :4].std(0, ddof=1); se = sd / NTEST ** .5
    J["K2"] = dict(planted=PLANT.tolist(), mean=mean.round(3).tolist(), error=se.round(3).tolist(), scatter=sd.round(3).tolist(), quoted=np.median(V[:, 4:8], 0).round(3).tolist(),
                   chi2=round(float(V[:, 8].mean()), 1), bins=nb, ok=bool(np.all(abs(mean - PLANT) < 2 * se)))
    ok = True
    for g, f in pick:
        z = []
        for k in range(NTEST):
            v, C = CV[k]; w = {s: 1 / (E[s, g, f][2] ** 2 + SYS[s][f] ** 2) for s in "UR"}; t = sum(w.values()); G = sum(w[s] / t * E[s, g, f][1] for s in "UR")
            d = {x["s"]: x["g"][f][0] for x in r if x["k"] == k and x["grav"] == g and x["g"]}
            z.append(sum(w[s] / t * (d[s] - E[s, g, f][0] - E[s, g, f][1] @ (v - PLANT)) for s in "UR") / np.sqrt(sum((w[s] / t * E[s, g, f][2]) ** 2 for s in "UR") + G @ C @ G))
        J["K3"]["%s %s" % (g, f)] = [round(float(np.mean(z)), 2), round(float(np.std(z, ddof=1)), 2)]; ok &= abs(np.mean(z)) < .5
    J["K3"]["ok"] = bool(ok); json.dump(J, open(os.path.join(HERE, "wbm2_known.json"), "w"), indent=1); print(json.dumps(J, indent=1))


def shapes(out):
    Z = np.load(os.path.join(out, "pairs.npz")); set_ls(Z); T = json.load(open(os.path.join(out, "templates.json"))); al = ("U", "R", "cU", "cR")
    Q = {s: means(Z[s + "_main|sep_kAU"], Z[s + "_main|q"], s[0] == "c") for s in al}; J = {"q": Q}
    for nm, use in (("all", al), ("U+cU", ("U", "cU")), ("R+cR", ("R", "cR")), ("wide only", ("U", "R"))):
        v, C, c2, nb = fit_shapes(Q, T, use); J[nm] = dict(corners=v.tolist(), cov=C.tolist(), chi2=c2, bins=nb)
        print("%-10s corners %s +- %s  chi2 %.1f for %d bins" % (nm, v.round(2), np.sqrt(np.diag(C)).round(2), c2, nb))
    for s in Q:
        print(s, " ".join("%.3f+-%.3f->%.2f" % (m, e, np.interp(m, np.array(T[s])[:, j], TAL)) for j, (m, e, n) in enumerate(Q[s])))
    json.dump(J, open(os.path.join(HERE, "wbm2_shapes.json"), "w"), indent=1)


def skies(out, nproc, names):
    setup(out, ("U", "R")); GL["J"] = json.load(open(os.path.join(HERE, "wbm2_shapes.json")))
    with mp.get_context("fork").Pool(nproc) as P:
        for case in names or list(CASES):
            t = time.time(); jobs = [(case, s, k, g) for k in range(NSKY) for g in GRAV for s in "RU"]; r = P.map(sjob, jobs, chunksize=1); D = {}
            for (_, s, k, g), x in zip(jobs, r):
                D.setdefault("%s|%s" % (s, g), []).append(x)
            json.dump(D, open(os.path.join(out, "sky_%s.json" % case), "w"))
            for k, v in D.items():
                print("%-10s %-14s" % (case, k), "  ".join("%s %.4f (scatter %.4f, scale %.3f)" % (f, np.mean([x["g"][f][0] for x in v]), np.std([x["g"][f][0] for x in v], ddof=1), np.mean([x["g"][f][1] for x in v])) for f in v[0]["g"]), " left", max(x["left"] for x in v), flush=True)
            print("%.0f s" % (time.time() - t), flush=True)


if __name__ == "__main__":
    step, O = sys.argv[1], sys.argv[2]
    if step == "templates":
        templates(O, int(sys.argv[3]))
    elif step == "known":
        known(O, int(sys.argv[3]))
    elif step == "shapes":
        shapes(O)
    else:
        skies(O, int(sys.argv[3]), sys.argv[4:])
