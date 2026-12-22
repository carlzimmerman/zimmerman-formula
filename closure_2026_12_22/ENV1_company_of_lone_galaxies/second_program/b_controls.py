#!/usr/bin/env python3
"""ENV1 blind, step 3: controls 1, 2, 3 and 5 on one mock survey. python3 b_controls.py SEED [FLOOR] -> cache/ctl_SEED_FLOOR.npz; python3 b_controls.py join -> b_controls.out;
python3 b_controls.py desi3 -> control 3 with random places on the real sky (no lens is looked at) -> b_control3_desi.out"""
from b_rows import *
import time, glob
def one(seed, floor):
    t0 = time.time(); c = ready(finish_cat({k: v for k, v in np.load(os.path.join(CACHE, f"mock_{seed}.npz")).items()})); ch = {}; R = {}; nb = halve(c); T = []
    def go(tag, key="W", **k):
        s, b = measure(c, floor, cache=ch, **k); q = scores(s, b, key); R[tag] = [q["A_in"]["A"], q["A_in"]["err"], q["A_out"]["A"], q["A_out"]["err"]]; T.append(line(tag, q)); print(T[-1], f"[{time.time() - t0:.0f} s]", flush=True); return s, b, q
    s, b, q = go("1 lone, halo weights"); print(detail(s, b, q), flush=True)
    go("1 plain counts", "N"); go("1 clause not copied in the box", clause=False); go("1 box with its own H0 67.8", own_h=True); go("1 box left at z 0.186", epoch="box"); go("1 no thinning, weights on the sky", thin=False); go("1 window 2000", dv=2000.)
    go("1 allowed neighbours only", allowed=True)
    go("1 all galaxies, no rule", rule=False)
    go("2 half the excess removed", nbr=nb); go("5 MUTATE Mpc/h read as Mpc", wrong_h=True)
    L = s["L"]; I = sprinkle(c, len(L)); L = L[:len(I)]; go("3 random places", places=I)
    np.savez(os.path.join(CACHE, f"ctl_{seed}_{floor}.npz"), **R)
def two(seed, floor):
    """control 2 alone, written back into the mock's file"""
    c = ready(finish_cat({k: v for k, v in np.load(os.path.join(CACHE, f"mock_{seed}.npz")).items()})); f = os.path.join(CACHE, f"ctl_{seed}_{floor}.npz"); R = dict(np.load(f)); q = scores(*measure(c, floor, nbr=halve(c))); R["2 half the excess removed"] = [q["A_in"]["A"], q["A_in"]["err"], q["A_out"]["A"], q["A_out"]["err"]]; np.savez(f, **R); print(seed, floor, line("2", q))
def clause():
    """chance that an unmeasured neighbour (true redshift within 1000 km/s) was given a redshift within 1000 km/s of the lens, by distance; mocks 0 to 3"""
    E = np.array([0, .1, .2, .3, .5, .7, 1.]); o = np.zeros((2, 2, 7)); o[:, 0] = E; a = np.zeros((2, 2, 6))
    for s in range(4):
        d = np.load(os.path.join(CACHE, f"mock_{s}.npz")); c = ready(finish_cat({k: d[k] for k in d})); un = np.where(~c["me"])[0]; tr = dict(c, z=c["zt"])
        for i, F in enumerate((10., 10.4)):
            L = lone(c, F, rule=False); L = np.random.default_rng(1).permutation(L)[:20000]; z = c["z"][L]
            for q, g in slabs(tr, z, un): k, j = flat(cKDTree(c["u"][g]).query_ball_point(c["u"][L[q]], chord(1 / SKY.da(z[q])))); j = g[j]; k = q[k]; t = np.abs(C * (c["zt"][j] - z[k]) / (1 + z[k])) < 1000.; k, j = k[t], j[t]; R = 2 * np.arcsin(np.linalg.norm(c["u"][j] - c["u"][L[k]], axis=1) / 2) * SKY.da(z[k]); y = np.abs(C * (c["z"][j] - z[k]) / (1 + z[k])) < 1000.; a[i, 0] += np.histogram(R, E)[0]; a[i, 1] += np.histogram(R[y], E)[0]
    o[:, 1, :6] = a[:, 1] / a[:, 0]; np.save(os.path.join(HERE, "b_clause.npy"), o); print(o.round(3))
def join():
    O = []; code = 0
    for F in (10.0, 10.4):
        D = [dict(np.load(f)) for f in sorted(glob.glob(os.path.join(CACHE, f"ctl_*_{F}.npz")))]
        if not D: continue
        O.append(f"floor {F}: {len(D)} mock surveys; mean, error of the mean, scatter between mocks, mean error claimed by the bootstrap")
        for t in D[0]:
            x = np.array([d[t] for d in D]); x = x[np.isfinite(x).all(1)]; n = len(x); f = lambda k: f"{x[:, k].mean():6.3f} +- {x[:, k].std(ddof=1) / np.sqrt(n):.3f} ({x[:, k].std(ddof=1):.3f}; {x[:, k + 1].mean():.3f})"
            O.append(f"  {t:<38s} A_in {f(0)}   A_out {f(2)}")
        m = lambda t: np.mean([d[t] for d in D], 0)[[0, 2]]
        a, h, u, r = m("1 lone, halo weights"), m("2 half the excess removed"), m("5 MUTATE Mpc/h read as Mpc"), np.array([d["3 random places"] for d in D])
        for nm, ok in (("1", np.all(np.abs(a - 1) <= .05)), ("2", np.all(np.abs(h - .5) <= .05)), ("3", all(abs(r[:, k].mean()) <= 2 * r[:, k].std(ddof=1) / np.sqrt(len(D)) for k in (0, 2))), ("3, against the error of one survey", all(abs(r[:, k].mean()) <= 2 * r[:, k + 1].mean() for k in (0, 2)))): O.append(f"  control {nm}: {'PASS' if ok else 'FAIL'}")
        bad = np.any(np.abs(u - 1) > .05); O.append(f"  control 5: MUTATE {'fails control 1 as it must' if bad else 'NOT CAUGHT'}")
    print("\n".join(O)); open(os.path.join(HERE, "b_controls.out"), "w").write("\n".join(O) + "\n")
def mutate():
    """exit 1 when the wrong unit fails control 1, as section 7 asks"""
    D = [dict(np.load(f)) for f in glob.glob(os.path.join(CACHE, "ctl_*_10.0.npz"))]; u = np.mean([d["5 MUTATE Mpc/h read as Mpc"] for d in D], 0)[[0, 2]]; bad = np.any(np.abs(u - 1) > .05); print(f"MUTATE control 1: A_in {u[0]:.3f}, A_out {u[1]:.3f}: {'FAIL' if bad else 'PASS'}"); sys.exit(int(bad))
def desi3():
    """control 3 on the real sky: places thrown evenly, with redshifts of the sample, against the random places the program uses. No lens is looked at."""
    c = ready(load_sky()); O = []
    for F in (10., 10.4):
        lm = match(BOX["ms"], number(c, F)); tab = table(lm, BOX["mh"]); n = 40000; u = sprinkle(c, n); n = len(u); rng = np.random.default_rng(2); zs = float(c["zlim"](F)); zf = c["z"][c["me"] & (c["z"] > .05) & (c["z"] < zs) & (c["lm"] > F + .3)]
        zp = zf[rng.integers(0, len(zf), n)]; pool = np.where(c["me"] & (c["lm"] >= F) & (c["z"] > .035) & (c["z"] < .325))[0]; w = np.zeros(len(c["z"])); w[pool] = tab(c["lm"][pool]); a, b = count(c, u, zp, pool, w, 1000.); p1 = patch_of(c, u)
        zz = np.tile(zp, 4); g = c["ran"][rng.integers(0, len(c["ran"]), 4 * n)]
        for _ in range(60): q = np.abs(c["z"][g] - zz) < .02; g[q] = c["ran"][rng.integers(0, len(c["ran"]), q.sum())]
        A, B = count(c, c["u"][g], zz, pool, w, 1000.); p2 = patch_of(c, c["u"][g]); f = coverage(c, c["u"][rng.choice(c["edge"], n)], zp) / coverage(c, u, zp)
        for nm, x, y in (("plain", a, A), ("weighted", b, B)):
            for rn, r in (("in", INR), ("out", OUTR)):
                X, Y = (x * f)[:, r].sum(1), y[:, r].sum(1); n1, n2 = np.bincount(p1, minlength=80), np.bincount(p2, minlength=80); s1, s2 = np.bincount(p1, X, 80), np.bincount(p2, Y, 80); e = []
                for _ in range(NBOOT): q = np.bincount(rng.integers(0, 80, 80), minlength=80); e.append((s1 @ q) / (n1 @ q) / ((s2 @ q) / (n2 @ q)) - 1)
                O.append(f"floor {F} {nm:<8s} {rn:<3s}: even places over the program's random places, less 1: {X.mean() / Y.mean() - 1:+.4f} +- {np.std(e):.4f}")
    print("\n".join(O)); open(os.path.join(HERE, "b_control3_desi.out"), "w").write("\n".join(O) + "\n")
if __name__ == "__main__":
    if sys.argv[1] in ("join", "desi3", "mutate", "clause"): globals()[sys.argv[1]]()
    elif sys.argv[1] == "two": two(int(sys.argv[2]), float(sys.argv[3]))
    else: one(int(sys.argv[1]), float(sys.argv[2]) if len(sys.argv) > 2 else 10.)
