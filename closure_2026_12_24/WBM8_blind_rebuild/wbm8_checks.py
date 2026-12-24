#!/usr/bin/env python3
"""WBM8 step 2: checks C1 to C5 on made-up pairs. Real directions and real speeds of the repaired pairs are not read here.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, time
sys.dont_write_bytecode = True
import numpy as np
from concurrent.futures import ProcessPoolExecutor
import wbm8 as W

NL, SEED = 24, 888000                                                  # first run: 12 lists, seed 777000
PLANT = np.array([1.5, 1.4, 1.1, 1.0])


def c1(mod):
    z = np.load(W.REPO / "_external_data" / "wbm_shared" / "cats.npz")
    for x, ref in (("U", (1.1375, 1.1575)), ("R", (1.0525, 1.0450))):
        s, v, M = z[f"{x}_raw|sep_kAU"] * W.P.KAU, z[f"{x}_raw|v_perp_kms"] * 1e3, z[f"{x}_raw|M1_msun"] + z[f"{x}_raw|M2_msun"]
        gN = W.P.G * M * W.P.MSUN / s ** 2; vt = v / np.sqrt(W.P.G * M * W.P.MSUN / s)
        for f, r in zip(("can", "alt"), ref):
            g = W.gamma(gN, vt, f, mod, range(32)); print(f"C1 {x} {f}: {g[0]:.4f} (registered {r}), kappa {g[1]:.3f}", "ok" if abs(g[0] - r) < 0.02 else "FAILS", flush=True)


def c0(mod):
    """outside checks: thermal orbits have even directions at every radius (q = 0); thermal Newton skies without hidden stars give the values in WBJ1's rules"""
    size = W.Size()
    for x, ref in (("U", (0.9931, 0.9971)), ("R", (0.9793, 0.9788))):
        D = W.load(x); D0 = dict(D); D0["L"] = tuple(0 * q for q in D["L"]); D0["Vp"] = 0 * D["Vp"]; one_ = np.ones(len(D["s"]))
        q = np.concatenate([W.q_of(D, W.sky(D0, one_, size, np.random.default_rng(j), None, f=0)) for j in range(24)]); q = q[np.isfinite(q)]
        print(f"C0 {x} thermal, bare: q {q.mean():+.4f} +- {q.std() / len(q) ** .5:.4f}", "ok" if abs(q.mean()) < 2.5 * q.std() / len(q) ** .5 else "FAILS", flush=True)
        for f, r in zip(("can", "alt"), ref):
            g = np.array([W.value(D, W.sky(D, one_, size, np.random.default_rng(100 + j), None, f=0), f, mod, range(900, 904)) for j in range(64)])
            print(f"C0 {x} {f} thermal Newton skies: {g.mean():.4f} +- {g.std(ddof=1) / 8:.4f} (rules of WBJ1: {r})", "ok" if abs(g.mean() - r) < 0.01 else "FAILS", flush=True)


def tables(seed, nrep=48, **kw):
    size = W.Size()
    D = {x: W.load(x) for x in ("U", "cU", "R", "cR")}
    T = {}
    for j, x in enumerate(D):
        k2 = {k: (v[x[-1]] if isinstance(v, dict) else v) for k, v in kw.items()}
        T[x] = W.q_table(D[x], size, seed + j, nrep, **k2)
    return D, T


def one(args):
    k, kind, foot = args
    D, T, mod = STATE; size = W.Size()
    rng = np.random.default_rng(SEED + 100 * k + {"N": 0, "B": 1}[kind] + 10 * (foot == "alt"))
    gr = None if kind == "N" else (W.TARGET[foot], W.A0[foot])
    v = {x: W.sky(D[x], W.alpha_of(D[x]["s"], PLANT), size, rng, gr) for x in D}
    sets = [(D["U"], D["cU"]), (D["R"], D["cR"])]; tb = [(T["U"], T["cU"]), (T["R"], T["cR"])]
    dat = [W.q_bins(s_, (v[a], v["c" + a])) for s_, a in zip(sets, "UR")]
    c, C, chi, _ = W.fit_shape(dat, sets, tb)
    cc = W.draw_corners(c, C, 12, k)
    Ds = {"U": D["U"], "R": D["R"]}
    G = W.skies(Ds, {"U": cc, "R": cc}, size, mod, 12, 150 + k)
    r = {}
    for f in (("can", "alt") if kind == "N" else (foot,)):
        Gr = {x: W.value(D[x], v[x], f, mod, range(900, 904)) for x in Ds}
        q = W.read(Gr, G, f); q["stat_zN"] = q["share"] / q["stat"]; q["stat_zB"] = (q["share"] - 1) / q["stat"]; r[f] = q
    return k, kind, foot, c, np.sqrt(np.diag(C)), chi, r


def init():
    global STATE
    z = np.load(W.OUT / "tables_main.npz")
    STATE = ({x: W.load(x) for x in ("U", "cU", "R", "cR")}, {k: z[k] for k in z.files}, W.model_medians())


def main():
    t0 = time.time(); mod = W.model_medians(); c0(mod); c1(mod)
    if not (W.OUT / "tables_main.npz").exists():
        D, T = tables(11); np.savez(W.OUT / "tables_main.npz", **T)
        print("pairs never drawn:", {x: D[x]["left"] for x in D}, "tables after %.0f s" % (time.time() - t0), flush=True)
    # C4 sizes
    rng = np.random.default_rng(4); cnt = W.Counts(1.4)
    n = (9500, 16500)
    for x in ((1.6, 1.6, 1.6), (1.4, 1.8, 2.4)):
        o = []
        for _ in range(50):
            raws, chs = [], []
            t = rng.standard_normal()
            for N in n:
                m = cnt(x); m = N * m / m.sum(); ch = 2.0 * np.arange(12) ** 2 / 2
                raws.append(rng.poisson(m * (1 + 0.03 * rng.standard_normal(12)) + ch * (1 + 0.5 * t))); chs.append(ch)
            o.append(cnt.fit(raws, chs)[0])
        o = np.array(o); d = (o.mean(0) - x) / (o.std(0, ddof=1) / np.sqrt(50))
        print("C4 sizes planted", x, "back", o.mean(0).round(3), "one trial's scatter", o.std(0, ddof=1).round(3), "distance", d.round(1), "ok" if np.all(abs(d) < 2) else "FAILS", flush=True)
    jobs = [(k, "N", "can") for k in range(NL)] + [(k, "B", f) for f in ("can", "alt") for k in range(NL)]
    with ProcessPoolExecutor(1, initializer=init) as ex:
        res = list(ex.map(one, jobs))
    c = np.array([r[3] for r in res[:NL]]); e = np.array([r[4] for r in res[:NL]])
    d = (c.mean(0) - PLANT) / (c.std(0, ddof=1) / np.sqrt(NL))
    print("C2 corners planted", PLANT, "back", c.mean(0).round(3), "+-", c.std(0, ddof=1).round(3), "fit says", e.mean(0).round(3), "distance", d.round(1), "ok" if np.all(abs(d) < 2) else "FAILS")
    for kind, foot, sel in (("N", "can", res[:NL]), ("N", "alt", res[:NL]), ("B", "can", res[NL:2 * NL]), ("B", "alt", res[2 * NL:])):
        sh = np.array([r[6][foot]["share"] for r in sel]); z = np.array([r[6][foot]["stat_z" + kind] for r in sel]); t = 0.0 if kind == "N" else 1.0
        ok = abs(sh.mean() - t) < 0.25 and abs(z.mean()) < 0.5
        print(f"C3 planted {kind} {foot}: share {sh.mean():.3f} +- {sh.std(ddof=1) / np.sqrt(NL):.3f} (one list {sh.std(ddof=1):.3f}), mean distance {z.mean():+.2f}, scatter of it {z.std(ddof=1):.2f}", "ok" if ok else "FAILS")
        print("   gravities apart: %.2f errors, all in" % np.mean([r[6][foot]["sep"] for r in sel]))
    print("seconds %.0f" % (time.time() - t0))


if __name__ == "__main__":
    main()
