#!/usr/bin/env python3
"""WBJ1 (rules: FROZEN_CRITERIA.md, 9bd5cd9fed). Both Gaia DR4 wide-pair samples read with Gaia's parallax correction, beside mock
skies that hold hidden third stars.  OUT is a folder outside the repository for catalogues and parts.
  python3 -B wbj1.py data OUT                       corrected catalogues, the frozen pipeline's values (K1, K3)
  python3 -B wbj1.py sky OUT U|R NPROC [case ...]   64 mock skies per case
Imported unchanged: DR4CS1's cs1_mocks / cs1_harness (orbits, noise, cuts, fit), TRIP1's trip1_lib (hidden stars).
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import csv, json, os, re, subprocess, time
import multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
for p in ("closure_2026_12_03/DR4CS1_shell_250_500pc", "deepseek_push/AGENTS_2026_12_21_DR4_SWING7/TRIP1_triple_contamination_model"):
    sys.path.insert(0, os.path.join(ROOT, p))
import cs1_mocks as M, cs1_harness as H, trip1_lib as TL  # noqa: E402
wbp, nz = H.wbp, M.nz
W = os.path.join(ROOT, "real_research/data/widebinaries"); SH = os.path.join(W, "dr4cs1_shell")
EXT = {"U": os.path.join(W, "dr4_extract"), "R": os.path.join(SH, "side/real_research/data/widebinaries/dr4_extract")}
BIAS = os.path.join(ROOT, "closure_2026_12_22/PZA1_star_by_star_parallax/pza1_bias.csv")
FOOTS = ("canonical", "alt")
FLOOR = {"canonical": wbp.GAMMA_TARGET, "alt": wbp.GAMMA_TARGET_ALT}
TOP = {"canonical": wbp.GAMMA_TARGET_TOP, "alt": wbp.GAMMA_TARGET_ALT_TOP}
DWIN = {"U": (0.0, 250.0), "R": (250.0, 500.0)}
NSKY, F0 = 64, 0.179
FIT = re.compile(r"^\s+catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)\s+\(chi2/bin=([0-9.]+), bins=(\d+), kappa=([0-9.]+)\)")
COLS = ["sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "source_id1", "source_id2", "R_chance"]


def load(sample):
    """catalogue rows as published, with the pair speed, and each star's parallax, magnitude, colour, position."""
    if sample == "U":
        rows = list(csv.DictReader(open(H.CAT250)))
    else:
        rows = list(csv.DictReader(open(os.path.join(W, "dr4cs1_post/aug/wide_binaries_cs1_shell_aug.csv"))))
        vel = csv.DictReader(open(os.path.join(SH, "sealed/wide_binaries_cs1_shell_sealed_velocity.csv")))
        v = {(r["source_id1"], r["source_id2"]): r["v_perp_kms"] for r in vel}
        for r in rows:
            r["v_perp_kms"] = v[(r["source_id1"], r["source_id2"])]
    c = {k: np.array([int(r[k]) if k.startswith("source_id") else float(r[k]) for r in rows]) for k in COLS}
    S = np.load(os.path.join(EXT[sample], "stage_A.npz")); sid = S["source_id"]; o = np.argsort(sid); st = {}
    A = {f: S[f] for f in ("parallax", "phot_g_mean_mag", "bp_rp", "ra", "dec")}
    for n in "12":
        k = o[np.searchsorted(sid[o], c["source_id" + n])]
        assert np.all(sid[k] == c["source_id" + n])
        for f in A:
            st[f + n] = A[f][k].astype(float)
    return c, st


def features(st, n):
    ra, de, e = np.radians(st["ra" + n]), np.radians(st["dec" + n]), np.radians(23.4392911)
    return np.stack([st["phot_g_mean_mag" + n], st["bp_rp" + n], np.sin(de) * np.cos(e) - np.cos(de) * np.sin(e) * np.sin(ra)], 1)


def predicted(stU, bU, st, leave_own):
    """mean correction of the 8 nearest of U's stars in (G, colour, sin ecliptic latitude); leave_own drops the star itself."""
    from scipy.spatial import cKDTree
    X = np.concatenate([features(stU, "1"), features(stU, "2")]); b = np.concatenate([bU["1"], bU["2"]]); T = cKDTree(X); out = {}
    for n in "12":
        d, j = T.query(features(st, n), k=9)
        out[n] = b[j[:, 1:]].mean(1) if leave_own else b[j[:, :8]].mean(1)
    return out


def corrected(c, st, b):
    """PZA1's formulas: each star's parallax minus its correction, then distance, separation, masses and speed again."""
    p1, p2 = st["parallax1"], st["parallax2"]; d0 = 500 / p1 + 500 / p2; th = c["sep_kAU"] * p1
    dpm = c["v_perp_kms"] * 1000 / (4.74047 * d0)
    q1, q2 = p1 - b["1"], p2 - b["2"]; D = 500 / q1 + 500 / q2; o = dict(c)
    o["sep_kAU"], o["d_pc"], o["v_perp_kms"] = th / q1, D, 4.74047 * dpm * D / 1000
    for n in "12":
        o["M%s_msun" % n] = wbp.mass_of_MG(st["phot_g_mean_mag" + n] - 5 * np.log10(D / 10))
    return o


def cli(c, path):
    """the frozen pipeline itself on a catalogue."""
    with open(path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(COLS)
        for i in range(len(c["sep_kAU"])):
            w.writerow([int(c[k][i]) if k.startswith("source_id") else repr(float(c[k][i])) for k in COLS])
    r = subprocess.run([sys.executable, "-B", H.PIPE, "--catalog", path], cwd=os.path.dirname(path), capture_output=True, text=True,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
    z = {}
    for m in map(FIT.match, r.stdout.splitlines()):
        if m:
            z.setdefault(m.group(1).split()[0], dict(g=float(m.group(2)), s=float(m.group(3)), kap=float(m.group(6))))
    assert set(z) == set(FOOTS), r.stderr[-300:]
    return z


def arr(c):
    Mt = c["M1_msun"] + c["M2_msun"]; sm = c["sep_kAU"] * H.KAU
    return H.G * Mt * H.MSUN / sm ** 2, c["v_perp_kms"] * 1e3 / np.sqrt(H.G * Mt * H.MSUN / sm)


def data(out):
    from concurrent.futures import ThreadPoolExecutor
    cU, sU = load("U"); cR, sR = load("R")
    B = {int(r["source_id"]): float(r["tentative_parallax_bias"]) for r in csv.DictReader(open(BIAS))}
    bU = {n: np.array([B[i] for i in cU["source_id" + n]]) for n in "12"}
    bUp, bR = predicted(sU, bU, sU, True), predicted(sU, bU, sR, False)
    for c, s in ((cU, sU), (cR, sR)):                                    # the formulas give the published columns back
        t = corrected(c, s, {n: np.zeros(len(c["d_pc"])) for n in "12"})
        assert all(np.max(abs(t[k] / c[k] - 1)) < 1e-6 for k in ("sep_kAU", "d_pc", "M1_msun", "M2_msun", "v_perp_kms"))
    ids = [set(c["source_id1"].tolist()) | set(c["source_id2"].tolist()) for c in (cU, cR)]
    assert not ids[0] & ids[1]                                           # no star in both samples
    cats = {"U_raw": cU, "U_cor": corrected(cU, sU, bU), "U_pred": corrected(cU, sU, bUp), "R_raw": cR, "R_cor": corrected(cR, sR, bR)}
    with ThreadPoolExecutor(3) as ex:
        fits = dict(zip(cats, ex.map(lambda k: cli(cats[k], os.path.join(out, k + ".csv")), cats)))
    near = cR["d_pc"] < 375; halves = {}
    for k in ("R_raw", "R_cor"):
        gN, vt = arr(cats[k])
        for nm, m in (("near", near), ("far", ~near)):
            halves[k + "_" + nm] = {f: H.gamma_fit(gN, vt, f, np.random.default_rng(20261203), m)[:3] for f in FOOTS}
    Z = {k + "|" + q: v for k, c in cats.items() for q, v in c.items()}
    Z.update({"b" + s + n: b[n] for s, b in (("U", bU), ("R", bR)) for n in "12"})
    np.savez(os.path.join(out, "cats.npz"), **Z)
    J = dict(fits=fits, halves=halves, n=dict(U=len(cU["d_pc"]), R=len(cR["d_pc"]), R_near=int(near.sum())),
             bias={s: [float(np.median(np.r_[b["1"], b["2"]])), float(np.std(np.r_[b["1"], b["2"]]))] for s, b in (("U", bU), ("U_pred", bUp), ("R", bR))},
             median_d={k: float(np.median(c["d_pc"])) for k, c in cats.items()})
    json.dump(J, open(os.path.join(HERE, "wbj1_data.json"), "w"), indent=1)
    for k, z in fits.items():
        print(f"{k:7s} median distance {J['median_d'][k]:6.1f} pc  " + "  ".join(f"{f} {z[f]['g']:.4f} +- {z[f]['s']:.4f} (kappa_fit {z[f]['kap']:.4f})" for f in FOOTS))
    for k, z in halves.items():
        print(f"{k:11s} " + "  ".join(f"{f} {z[f][0]:.4f} +- {z[f][1]:.4f} (kappa_fit {z[f][2]:.4f})" for f in FOOTS))
    print("corrections, median and spread (mas):", {k: [round(x, 4) for x in v] for k, v in J["bias"].items()}, " pairs:", J["n"])


# ------------------------------------------------------------------ mock skies
class Ecc:
    """orbit_pool draws e = sqrt(u) first; this stands in for its random numbers so that e = u^p instead."""
    def __init__(self, rng, p):
        self.r, self.p, self.first = rng, p, True

    def uniform(self, *a):
        x = self.r.uniform(*a)
        if self.first:
            self.first = False
            return x ** (2 * self.p)
        return x


CASES = {"k2": dict(raw=True), "f179": dict(f=F0), "f0": {}, "f06": dict(f=.06), "f373": dict(f=.373), "both": dict(both=True),
         "nocor": dict(f=F0, raw=True), "k6": dict(f=1.0), "top": dict(f=F0, top=True), "flat": dict(f=F0, ecc=1.0), "e13": dict(f=F0, ecc=1 / 2.3)}
ONLY_N, ONLY_B = {"k2", "k6"}, {"top"}
P_ONE = (2 - np.sqrt(4 - 4 * 1.4 * F0)) / (2 * 1.4)                    # each star's share when 2p - 1.4 p^2 = 0.179
GL = {}


def hidden(case, rng, n):
    """number of hidden companions of each pair."""
    x = rng.random(n)
    if case.get("both"):
        p2 = 1.4 * P_ONE ** 2
        return (x < P_ONE).astype(int) + ((x < p2) | ((x >= P_ONE) & (x < 2 * P_ONE - p2))).astype(int)
    return (x < case.get("f", 0.0)).astype(int)


def kicks(c, num, rng):
    """extra speed on the sky (km/s, two components) of the light centre of stars with hidden companions (TRIP1's population)."""
    out = np.zeros((len(num), 2))
    for lev in (1, 2):
        i = np.flatnonzero(num >= lev)
        if len(i):
            px, py, _ = TL.triple_perturbation(rng, c["sep_kAU"][i] * H.KAU, (c["M1_msun"] + c["M2_msun"])[i])
            out[i] += np.stack([px, py], 1) / 1e3
    return out


def vtilde(o, dist, Mt, sk):
    d = o["pm1"] - o["pm2"]
    return 4.74047 * np.hypot(d[:, 0], d[:, 1]) * dist / 1000 * 1e3 / np.sqrt(H.G * Mt * H.MSUN / (sk * H.KAU))


def observe(c, star, L1, L2, pool, oi, z1, z2, zv, kick, ginf, a0):
    b = None
    if ginf is not None:
        g = H.G * (c["M1_msun"] + c["M2_msun"]) * H.MSUN / M.r3d_of(c, pool, oi) ** 2
        b = wbp.gamma_of_y(g / a0, ginf, wbp.y_extN(a0))
    o = M.mock_core(c, star, L1, L2, oi, pool, z1, z2, zv, boost=b)
    o["pm2"] = o["pm2"] + kick / (4.74047 * c["d_pc"] / 1000)[:, None]
    o["vt"] = vtilde(o, o["dist"], o["Mt"], o["sk"])
    return o


def as_seen(o, star):
    """the same mock pair before the correction, as the real cuts saw it."""
    p1, p2 = o["p1"] + star["bias1"], o["p2"] + star["bias2"]; D = 500 / p1 + 500 / p2; sep = 1000 / p1 * o["th"]
    Mt = sum(wbp.mass_of_MG(star["phot_g_mean_mag" + n] - 5 * np.log10(D / 10)) for n in "12")
    return dict(o, p1=p1, p2=p2, dist=D, sep_au=sep, Mt=Mt, vt=vtilde(o, D, Mt, sep / 1e3))


def sky(k):
    c, star, L1, L2, pool, case, ginf, a0, dw = (GL[x] for x in ("c", "star", "L1", "L2", "pool", "case", "ginf", "a0", "dw"))
    n = len(c["sep_kAU"]); rng = np.random.default_rng(M.SEED0 + k)      # cs1_mocks.realisation's own stream
    oi = nz.draw_orbits(pool, c["sep_kAU"], rng); z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
    rng.standard_normal((2, n)); zv = rng.standard_normal((n, 3))
    sr, kr = np.random.default_rng([M.SEED0 + k, 77, 0]), np.random.default_rng([M.SEED0 + k, 88])
    num = hidden(case, kr, n); kick = kicks(c, num, kr); todo = np.arange(n)
    sub = lambda d, i: {q: (v[i] if isinstance(v, np.ndarray) and v.ndim and len(v) == n else v) for q, v in d.items()}
    for _ in range(M.SEL_ITERS):                                         # redraw a pair until it passes the real cuts
        cs, ss = sub(c, todo), sub(star, todo)
        o = as_seen(observe(cs, ss, L1[todo], L2[todo], pool, oi[todo], z1[todo], z2[todo], zv[todo], kick[todo], ginf, a0), ss)
        ok = M.cut_mask(o, ss, dw); j = np.flatnonzero(ok); okv = np.zeros(len(todo), bool)
        if len(j):
            okv[j] = M.vt_cut_pass(o, ss, L1[todo], L2[todo], j, sr)
        todo = todo[~(ok & okv)]; m = len(todo)
        if not m:
            break
        oi[todo] = nz.draw_orbits(pool, c["sep_kAU"][todo], sr)
        z1[todo], z2[todo], zv[todo] = sr.standard_normal((m, 3)), sr.standard_normal((m, 3)), sr.standard_normal((m, 3))
        kick[todo] = kicks(sub(c, todo), num[todo], kr)
    o = observe(c, star, L1, L2, pool, oi, z1, z2, zv, kick, ginf, a0); fr = np.random.default_rng(M.FIT_SEED0 + k)
    R = {"left": int(len(todo)), "hidden": float(np.mean(num > 0))}
    for f in GL["foots"]:
        R[f] = {s: H.gamma_fit(o["gN"], o["vt"], f, fr, m)[:3] for s, m in GL["subsets"].items()}
    return R


def skies(out, sample, nproc, names):
    Z = np.load(os.path.join(out, "cats.npz")); Z = {k: Z[k] for k in Z.files if k.split("|")[0] in (sample + "_raw", sample + "_cor", "b" + sample + "1", "b" + sample + "2")}
    H.models(); pool, have = None, None
    for name in names or list(CASES):
        case = CASES[name]; e = case.get("ecc", 0.5); raw = case.get("raw", False)
        if e != have:
            r = np.random.default_rng(M.POOL_SEED); pool, have = nz.orbit_pool(nz.NPOOL, r if e == 0.5 else Ecc(r, e)), e
        cat = sample + ("_raw" if raw else "_cor"); c = {k: Z[cat + "|" + k] for k in COLS if k != "v_perp_kms"}       # no pair speed enters
        star = M.load_star_errors(os.path.join(EXT[sample], "stage_A.npz"), os.path.join(EXT[sample], "stage_G_corr_primary.npz"), c["source_id1"], c["source_id2"])
        for n in "12":
            star["bias" + n] = np.zeros(len(c["d_pc"])) if raw else Z["b" + sample + n]
        near = Z[sample + "_raw|d_pc"] < 375; subs = {"all": np.ones(len(near), bool)}
        if sample == "R" and name == "f179":
            subs.update(near=near, far=~near)
        jobs = [] if name in ONLY_B else [("N", None, None, FOOTS)]
        if name not in ONLY_N:
            jobs += [("B_" + f, (TOP if case.get("top") else FLOOR)[f], H.FOOT[f], (f,)) for f in FOOTS]
        for tag, ginf, a0, foots in jobs:
            t0 = time.time()
            GL.update(c=c, star=star, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"), pool=pool, case=case, ginf=ginf, a0=a0, dw=DWIN[sample], foots=foots, subsets=subs)
            with mp.get_context("fork").Pool(nproc) as P:
                res = P.map(sky, range(NSKY), chunksize=2)
            json.dump(res, open(os.path.join(out, "sky_%s_%s_%s.json" % (sample, name, tag)), "w"))
            line = "  ".join(f"{f} {np.mean([r[f]['all'][0] for r in res]):.4f} (sd {np.std([r[f]['all'][0] for r in res], ddof=1):.4f}, kappa_fit {np.mean([r[f]['all'][2] for r in res]):.3f})" for f in foots)
            print(f"{sample} {name:6s} {tag:12s} {line}  hidden {np.mean([r['hidden'] for r in res]):.3f}  left {max(r['left'] for r in res)}  {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    OUT = os.path.abspath(sys.argv[2]); os.makedirs(OUT, exist_ok=True)
    if sys.argv[1] == "data":
        data(OUT)
    else:
        skies(OUT, sys.argv[3], int(sys.argv[4]), sys.argv[5:])
