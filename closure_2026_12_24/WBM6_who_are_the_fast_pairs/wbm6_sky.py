#!/usr/bin/env python3
"""WBM6, made-up skies (rules: FROZEN_CRITERIA.md). Engine: WBM2 (every cut of the catalogue), orbit sizes: WBM3. No real speed is read.
  python3 -B wbm6_sky.py A SHARED OUT NPROC            speeds of made-up pairs for part A                        -> OUT/skyA.npz
  python3 -B wbm6_sky.py B SHARED OUT NPROC [case ..]  gamma of the clean and of the dirty made-up pairs         -> OUT/skyB_<case>.json
SHARED = _external_data/wbm_shared, OUT = _external_data/wbm6 (signs.npz of wbm6_signs.py must be there).
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os, time
import multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_23", "WBM3_orbit_sizes_from_positions"))
import wbm3 as T3  # noqa: E402
X, V, LAW = T3.install(); W, H, TL, M = X.W, X.H, X.TL, X.M
CUTS = ("2", "1.5", "3", "ruwe"); FAST = 1.2; INFO = {}; NA = 48
_observe = W.observe


def observe(c, star, L1, L2, pool, oi, z1, z2, *a):
    """WBJ1's, with the noise of a pair (not its quoted errors) larger by c['noise'] when that column is there."""
    k = c["noise"][:, None] if "noise" in c else 1.0; return _observe(c, star, L1, L2, pool, oi, z1 * k, z2 * k, *a)


W.observe = observe


# ------------------------------------------------------------------ hidden stars with what Gaia would show of them
SIG = (np.array([6, 10, 12, 13, 14, 15, 16, 17, 18.]), np.array([.17, .13, .13, .13, .18, .28, .44, .75, 1.3]))   # scatter of one CCD crossing (mas); approximate published DR3 curve


def gaia(a, e, w, m0, om, node, ci, amp, lat, rng, nv=44):
    """five-parameter fits to the light centre's path: motion over 66 and over 34 months (AU/yr), misfit over 66 months (AU)."""
    n = len(a); t = np.sort(rng.uniform(0, 5.5, (n, nv)), 1); E = TL.kepler_E(np.mod(m0[:, None] + (w * TL.YR)[:, None] * t, 2 * np.pi).ravel(), np.repeat(e, nv)).reshape(n, nv)
    x, y = a[:, None] * (np.cos(E) - e[:, None]), (a * np.sqrt(1 - e * e))[:, None] * np.sin(E); co, so, cn, sn = (f(v)[:, None] for v in (om, node) for f in (np.cos, np.sin)); u, v = x * co - y * so, (x * so + y * co) * ci[:, None]
    P, Q = (u * cn - v * sn) * amp[:, None], (u * sn + v * cn) * amp[:, None]; psi = rng.uniform(0, 2 * np.pi, (n, nv)); s, c = np.sin(psi), np.cos(psi); f = 2 * np.pi * (t + rng.random(n)[:, None]); al = P * s + Q * c; out = []
    for T in (5.5, 34 / 12):
        g = (t < T).astype(float); A = np.stack([s, c, t * s, t * c, np.cos(f) * s + np.sin(lat)[:, None] * np.sin(f) * c], -1) * g[..., None]; N = np.einsum("nij,nik->njk", A, A) + 1e-9 * np.eye(5); b = np.einsum("nij,ni->nj", A, al); z = np.linalg.solve(N, b[..., None])[..., 0]
        out += [z[:, 2:4], np.sqrt((((al - np.einsum("nij,nj->ni", A, z)) * g) ** 2).sum(1) / np.maximum(g.sum(1) - 5, 1))]
    return out[0], out[2], out[1]


def hidden_stars(c, num, rng):
    """kick (km/s) of the light centre by a hidden star beside the fainter star; INFO keeps RUWE and the motion change it causes. Drawn again until RUWE < 1.4, as the catalogue asks."""
    out = np.zeros((len(num), 2)); INFO["a"][c["idx"]] = np.nan; i = np.flatnonzero(num); kind = INFO["kind"]
    for _ in range(60):
        n = len(i)
        if not n:
            break
        q = rng.uniform(.02, 1, n); eo = np.clip(rng.uniform(0, 1, n) ** (1 / (1 + TL.GAMMA_E)), 0, TL.EOUT_CAP); top = np.maximum(.342 * (1 - eo) ** 2, .01) * c["sep_kAU"][i] * H.KAU; r = rng.uniform(.3, 1, n); M23 = (c["M1_msun"] + c["M2_msun"])[i] * r / (1 + r) * (1 + q)
        low = (TL.G * M23 * TL.MSUN * X.YR30 ** 2 / (4 * np.pi ** 2)) ** (1 / 3) if kind == "slow" else np.full(n, TL.MIN_AINN); a = np.exp(rng.uniform(np.log(low), np.log(np.maximum(top, low * 1.0001)))); e = np.minimum(np.sqrt(rng.uniform(0, 1, n)), .97); w = np.sqrt(TL.G * M23 * TL.MSUN / a ** 3)
        m0, om, node = (rng.uniform(0, 2 * np.pi, n) for _ in range(3)); v4, v3, res = gaia(a / 1.495978707e11, e, w, m0, om, node, rng.uniform(-1, 1, n), TL.fpb_of_q(q), np.arcsin(rng.uniform(-1, 1, n)), rng)
        d = c["d_pc"][i] / 1000; ru = np.sqrt(1 + (res / d / np.interp(c["G"][i], *SIG) / INFO["sig"]) ** 2); ok = ru < 1.4; j = i[ok]; out[j] = v4[ok] * 4.74047
        INFO["a"][c["idx"][j]] = np.c_[ru[ok], ((v3 - v4) / d[:, None])[ok], (2 * np.pi / w / TL.YR)[ok], q[ok]]; i = i[~ok]
    return out


X.slow_kicks = hidden_stars


def ajob(x):
    s, case, k = x; G = X.GL[s]; c = G["c"]; n = len(c["idx"]); INFO.update(a=np.full((n, 5), np.nan), kind="slow" if "slow" in case else "mix", sig=1.0); c.pop("noise", None); r = np.random.default_rng([66, k, n])
    if case == "noise":
        c["noise"] = np.full(n, 1.54)
    if case == "tails":                                                  # Student tails, as fat as all changes of motion allow (nu solved in part A's set-up)
        nu = G["nu"]; med = nu * (2 ** (2 / nu) - 1) / (2 * np.log(2)); c["noise"] = 1.54 * np.sqrt(nu / r.chisquare(nu, n) / med)
    grav = case if case in X.GRAV else "N"; h = case in ("mix", "slow"); X.SLOWF = {"U": .179, "R": .179} if case == "mix" else {"U": .14, "R": .25}
    al = X.alpha_of(c["sep_kAU"], X.corners("wbm6", s, k, X.GL["J"])[1]); o = X.made(s, 40000 + k, al, grav, f=0.0, slow=h, size="measured"); c.pop("noise", None)
    return o["vt"].astype(np.float32), INFO["a"].astype(np.float32).copy() if h else None


def tail_nu(share):
    """nu for which a two-dimensional Student error, scaled to its median, passes the 3-error line this often."""
    from scipy.optimize import brentq
    f = lambda nu: (1 + 11.829 * nu * (2 ** (2 / nu) - 1) / (2 * np.log(2)) / nu) ** (-nu / 2) - share; return brentq(f, .5, 200)


def part_a(shared, out, nproc):
    Z = X.setup(shared, ("U", "R")); S = np.load(os.path.join(out, "signs.npz")); X.GL["J"] = json.load(open(os.path.join(T3.W2, "wbm2_shapes.json"))); X.CASES["wbm6"] = {}; R = {}
    for s in "UR":
        G = X.GL[s]; G["c"]["idx"] = np.arange(len(G["c"]["d_pc"])); G["c"]["G"] = np.nanmax(S[s + "_phot_g_mean_mag"], 1); G["nu"] = tail_nu(float(np.nanmean(S[s + "_chi"] > 11.829))); print(s, "tails: nu = %.2f" % G["nu"], flush=True)
    for case in ("N", "noise", "tails", "B_canonical", "B_alt", "mix", "slow"):
        for s in "UR":
            with mp.get_context("fork").Pool(nproc) as P:
                r = P.map(ajob, [(s, case, k) for k in range(NA)], chunksize=1)
            R["%s_%s_vt" % (s, case)] = np.stack([x[0] for x in r]); v = R["%s_%s_vt" % (s, case)]; print(s, case, "fast pairs %.1f +- %.1f" % ((v > FAST).sum(1).mean(), (v > FAST).sum(1).std()), flush=True)
            if r[0][1] is not None:
                R["%s_%s_info" % (s, case)] = np.stack([x[1] for x in r])
    np.savez(os.path.join(out, "skyA.npz"), **R)


# ------------------------------------------------------------------ part B
BC = {"f0": dict(f=0.0), "mix none": dict(f=.179), **{"mix all " + c: dict(f=.179, all=c) for c in CUTS}, "373 none": dict(f=.373), "373 all 2": dict(f=.373, all="2"), "slow none": dict(slow=True), "slow all 2": dict(slow=True, all="2"),
      "published none": dict(f=.179, shape="published"), "published all 2": dict(f=.179, shape="published", all="2"), "steeper none": dict(f=.179, size="steeper"), "steeper all 2": dict(f=.179, size="steeper", all="2")}
TEST = {"test none": dict(f=.179, k0=70000), "test all 2": dict(f=.179, all="2", k0=70000)}         # K3: fresh skies, read against the ones above


def bjob(x):
    case, s, k, grav = x; q = {**BC, **TEST}[case]; G = X.GL[s]; n = len(G["c"]["d_pc"]); X.CASES["wbm6"] = {"shape": q["shape"]} if "shape" in q else {}; at, v = X.corners("wbm6", s, k + q.get("k0", 0), X.GL["J"]); slow = q.get("slow", False); f = X.SLOWF0[s] if slow else q["f"]
    if "all" in q:
        d = G["dirty"][q["all"]]; f = np.where(d, min(1.0, f * n / d.sum()), 0.0)
    X.SLOWF = {s: f}; o = X.made(s, k + q.get("k0", 0), X.alpha_of(G["c"]["sep_kAU"], v, at), grav, f=0.0 if slow else f, slow=slow, size=q.get("size", "measured")); foots = X.FOOTS if grav == "N" else (grav[2:],); g = {}
    for c in ([q["all"]] if "all" in q else CUTS if case in ("f0", "mix none") else ["2"]):
        for nm, m in (("clean", ~G["dirty"][c]), ("dirty", G["dirty"][c])):
            g[c + " " + nm] = dict(X.gammas(o["gN"][m], o["vt"][m], 4, foots), fast=int((o["vt"][m] > FAST).sum()))
    if case in ("f0", "mix none"):
        g["everything"] = X.gammas(o["gN"], o["vt"], 4, foots)
    return dict(k=k, g=g, left=o["left"])


def setup_b(shared, out):
    import importlib.util
    Z = X.setup(shared, ("U", "R")); S = np.load(os.path.join(out, "signs.npz")); X.GL["J"] = json.load(open(os.path.join(T3.W2, "wbm2_shapes.json"))); X.SLOWF0 = {"U": .14, "R": .25}
    p = importlib.util.spec_from_file_location("wbm2_plain", os.path.join(T3.W2, "wbm2.py")); m = importlib.util.module_from_spec(p); p.loader.exec_module(m); X.slow_kicks = m.slow_kicks     # WBM2's own slow stars for part B
    M.systemic_draw = X._still
    for s in "UR":
        X.GL[s]["dirty"] = {c: S["%s_dirty_%s" % (s, c)] for c in CUTS}
    return Z


def part_b(shared, out, nproc, names):
    setup_b(shared, out)
    for case in names or list(BC):
        t = time.time(); jobs = [(case, s, k, g) for k in range(24 if case in TEST else X.NSKY) for g in X.GRAV for s in "RU"]
        with mp.get_context("fork").Pool(nproc) as P:
            r = P.map(bjob, jobs, chunksize=1)
        D = {}
        for (_, s, k, g), x in zip(jobs, r):
            D.setdefault("%s|%s" % (s, g), []).append(x)
        json.dump(D, open(os.path.join(out, "skyB_%s.json" % case.replace(" ", "_")), "w"))
        for k, v in D.items():
            print("%-16s %-14s" % (case, k), "  ".join("%s %s %.3f" % (h, f[:3], np.mean([x["g"][h][f][0] for x in v])) for h in v[0]["g"] for f in v[0]["g"][h] if f != "fast"), " left", max(x["left"] for x in v), flush=True)
        print("%.0f s" % (time.time() - t), flush=True)


if __name__ == "__main__":
    a = sys.argv
    part_a(a[2], a[3], int(a[4])) if a[1] == "A" else part_b(a[2], a[3], int(a[4]), a[5:])
