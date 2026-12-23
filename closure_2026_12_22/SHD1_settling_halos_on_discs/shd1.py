#!/usr/bin/env python3
"""SHD1: halos that settle onto the law, on the discs of THQ1. Rules: FROZEN_CRITERIA.md. Built on THQ1's first program (thq1.py), which is only imported.
  python3 -B shd1.py build ROW KIND FOOTING X TAU     one model's forecasts, kept in cache/
  python3 -B shd1.py jobs ROW                         prints the builds that row needs, one a line
  python3 -B shd1.py checks                           controls, made-up speeds and THQ1's two ends only
  python3 -B shd1.py count ROW                        the measured speeds (refuses for the main row unless the program is committed)
  python3 -B shd1.py ages                             control 3 (MUTATE): exits 1
Information only. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math, subprocess
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "THQ1_three_questions_at_once"))
import thq1 as H, numpy as np
K, P, A, L10 = H.K, H.P, H.A, np.log10
H.CACHE = os.path.join(HERE, "cache")
INF = float("inf")
TAUS, FEW = (0.0, 0.7, 1.2, 2.0, 3.5, 7.0, 15.0, 50.0, INF), (0.0, 0.7, 1.5, 3.5, 8.0, INF)
XS, ES = (0.0, 0.02, 0.04), np.array([.04, .08, .12, .16, .20])
SHARES = (0.1, 0.2, 0.3, 0.45, 0.6, 0.8)
FTS = ("canonical", "alt")
# row: words, arguments of THQ1's disc maker, options, kind of settling, x
ROWS = dict(main=("as frozen", {}, {}, "age", XS), r1=("lean of the width rule not applied", dict(lean=0.0), {}, "age", None), r2=("WALLABY's lean", dict(lean="W"), {}, "age", None),
            r3=("no extra width error", {}, {}, "age", (0.0,)), r4=("extra width error 0.06", {}, {}, "age", (0.06,)), r5=("above 10^10", dict(mmin=10.0), {}, "age", None), r6=("signal to noise at least 30", dict(snr=30), {}, "age", None),
            r7=("ALFALFA alone", dict(src="alfalfa"), {}, "age", None), r8=("u = exp(-t/tau)", {}, {}, "exp", None), r9=("t twice as long", {}, {}, "twice", None), r10=("the settled part follows the matter of a time tau ago", {}, {}, "lag", None),
            one=("one share u for all discs, no ages; the column tau is u", {}, {}, "one", None))
BEST_X = os.path.join(H.CACHE, "best_x.json")


def share(kind, tau, t):
    """share of the charge that has not settled, for matter of mean age t (Gyr)"""
    if kind == "one":
        return np.full(np.shape(t), tau)
    if tau == 0:
        return np.zeros(np.shape(t))
    if math.isinf(tau):
        return np.ones(np.shape(t))
    if kind == "exp":
        return np.exp(-t / tau)
    y = 2 * (2 * t if kind == "twice" else t) / tau
    return (1 - np.exp(-y)) / y


def ages():
    """mean star age of the galaxies of THQ1's Simba sky, in the same order"""
    p = os.path.join(H.CACHE, "ages.npy")
    if not os.path.exists(p):
        import h5py
        g = h5py.File(os.path.join(K.X.REPO, "_external_data", "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r")
        h, g = g["halo_data/dicts"], g["galaxy_data"]
        q = lambda k: g["dicts/masses." + k][:].astype(float)
        m25 = h["virial_quantities.m2500c"][:].astype(float)[g["parent_halo_index"][:]]
        k = g["central"][:].astype(bool) & (q("stellar") > 10 ** 8.8) & (q("HI") > 0) & (q("dm_30kpc") > 0) & (m25 > 0)
        assert g["dicts/ages.mass_weighted"].attrs["unit"] == "Gyr"
        assert np.allclose(L10(q("stellar")[k]), np.load(K.CACHE)["sm"])
        np.save(p, g["dicts/ages.mass_weighted"][:].astype(float)[k])
    return np.load(p)


class Settling(H.Model):
    """THQ1's model with the pull shared between the law and Simba's halo"""
    COMMON = {}

    def __init__(s, t, st, kind, tau, a0, o, key, shuffled=False):
        s.kind, s.tau, s.sky = kind, tau, K.SKY["simba"]
        s.age = np.clip(ages(), 0.3, 13.5)
        if shuffled:
            o_ = np.argsort(s.sky.x[:, 0])
            rng, a = np.random.default_rng(3), s.age[o_]
            for i in range(0, len(a), 200):
                a[i:i + 200] = rng.permutation(a[i:i + 200])
            s.age = s.age.copy()
            s.age[o_] = a
        s.ref = H.Model(t, st, "law", P.A0["canonical"], o, build=False).f0      # one forecast is taken off for every model alike, so measured numbers are the same for all
        super().__init__(t, st, "simba", a0, o, key, nd=32, es=ES)

    f0 = property(lambda s: s.ref, lambda s, v: None)

    def speed(s, ms, mg, c, d, res):
        if res is None:
            return s.ref
        t = s.t
        r = t["r"] * 10 ** (c["D"] + c["ring"] + c["rlean"] * t["x"] - d)
        Ms, Mg = 10 ** s.stars(ms, c), 10 ** (mg + c["g"] + 2 * c["D"])
        s1 = 1.12 * 10 ** (c["slean"] * t["x"]) * P.G * Ms * (1 + max(c["h"], 0)) / r
        g1 = 1.28 * 10 ** (c["glean"] * t["x"]) * P.G * Mg / r
        b, age = s1 + g1, res[..., 2]
        u = share(s.kind, s.tau, age)
        if s.kind == "lag" and s.tau > 0 and not math.isinf(s.tau):
            f = np.maximum(1 - s.tau / (2 * age), 0.25)
            law = P.law(b * f, r, s.a0) ** 2 + b * (1 - f)
        else:
            law = P.law(b, r, s.a0) ** 2
        if np.all(u == 0):
            return .5 * L10(law)
        T = {k: np.ravel(v) for k, v in dict(r=np.broadcast_to(r, Ms.shape), Ms=Ms, Mg=Mg, st=s1, gs=g1).items()}
        sky = 10 ** (2 * s.sky.logv(T, c["dm"], c["dc"], res[..., :2].reshape(-1, 2)).reshape(Ms.shape))
        return .5 * L10((1 - u) * law + u * sky)

    def draw(s, c, e, N, rng, res=None):
        t = s.t
        d = -2 * t["sd"] ** 2 * (t["a"] + t["b"]) + t["sd"] * N[0]
        ms = t["ms"] + e * e * t["a"] + e * np.sqrt(np.clip(1 + e * e * t["aa"], .2, 1.5)) * N[1] - 2 * d
        mg = t["mg"] + H.OWNGAS ** 2 * t["b"] + H.OWNGAS * np.sqrt(np.clip(1 + H.OWNGAS ** 2 * t["bb"], .2, 1.5)) * N[2] - 2 * d
        if res is None:
            a, b = s.stars(ms, c), mg + c["g"] + 2 * c["D"] - A.HE
            n = s.sky.tree.query(np.stack([a.ravel(), b.ravel()], 1), 25)[1]
            n = n[np.arange(a.size), rng.integers(0, 25, a.size)]
            res = np.concatenate([s.sky.res[n], s.age[n][:, None]], 1).reshape(a.shape + (3,))
        v = s.speed(ms, mg, c, d, res)
        v = v + t["p1"] * (t["sw"] * N[3] + np.radians(s.o["tilt"]) / np.tan(np.radians(t["inc"])) / H.LN * N[4])
        return v - (c["w0"] + c["w1"] * t["xw"] + c["w2"] * t["x"]), res


def setup(row):
    H.skies()
    lab, kt, ko, kind, xs = ROWS[row]
    kt, o = dict(kt), dict(H.STD, **ko)
    if kt.get("lean") == "W":
        w = H.wallaby()
        kt["lean"], o["elean"] = w["lean"], w["err"]
    t = H.discs(**kt)
    if xs is None:
        xs = tuple(json.load(open(BEST_X)))
    return lab, t, H.Steps(t), o, kind, xs


def grid(row):
    return TAUS if row == "main" else (0.0,) + SHARES + (1.0,) if row == "one" else FEW


def model(row, kind, ft, x, tau, t, st, o, shuffled=False):
    """ends that are the same model under another name are built once"""
    if kind == "one":
        tau = {0.0: 0.0, 1.0: INF}.get(tau, tau)
    end = tau == 0 or math.isinf(tau)
    k, f = ("age" if end else kind), ("both" if math.isinf(tau) else ft)
    src = "main" if row in ("r3", "r4", "r8", "r9", "r10", "one", "shuffled") and (end or k == "age") and not shuffled else row
    q = dict(t, sw=np.hypot(t["sw"], x))
    return Settling(q, st, k, tau, P.A0[ft], o, f"{src}_{k}_{f}_{x}_{tau}" + ("_shuffled" if shuffled else ""), shuffled)


def jobs(row):
    kind = ROWS[row][3]
    xs = ROWS[row][4] or tuple(json.load(open(BEST_X)))
    return [(row, kind, ft, x, tau) for x in xs for tau in grid(row) for ft in FTS if not (math.isinf(tau) or (row == "one" and tau == 1)) or ft == "canonical"]


def load(row):
    lab, t, st, o, kind, xs = setup(row)
    M = {(ft, x, tau): model(row, kind, ft, x, tau, t, st, o) for ft in FTS for x in xs for tau in grid(row)}
    return lab, t, st, M, xs


def least(M, xs, taus, ft, T, V, use=(0, 1, 2)):
    """misfit at every tau, each with its best extra width error"""
    o = {}
    for tau in taus:
        o[tau] = min(((M[ft, x, tau].fit(T, V, use), x) for x in xs), key=lambda q: q[0]["C"])
    return o


def made_up(M, xs, taus, ft, n=40, seed=900, x=0.02):
    """misfits of the whole grid for samples of three truths"""
    x = x if x in xs else xs[0]
    mid = 2.0 if 2.0 in taus else 1.5 if 1.5 in taus else 0.3
    R = {}
    for a, (nm, tau) in enumerate((("law", taus[0]), ("settling", mid), ("simba", taus[-1]))):
        b, R[nm] = M[ft, x, tau], []
        for i in range(n):
            v, eps = b.fake(np.random.default_rng([seed, a, i]))
            T, V = b.st.data(v - b.f0)
            R[nm].append({q: w[0]["C"] for q, w in least(M, xs, taus, ft, T + eps, V).items()})
    return R


def window(taus):
    return [q for q in taus if 0.7 <= q <= 3.5] if 0.7 in taus else [q for q in taus if 0 < q <= 0.45]


def word(C, R, taus):
    W, inner = window(taus), taus[1:-1]
    low = lambda c, g: min(c[q] for q in g)
    Cw, Ca, Cl, Cs = low(C, W), low(C, inner), C[taus[0]], C[taus[-1]]
    pc = lambda nm, f, q: float(np.percentile([f(r) for r in R[nm]], q))
    own = float(H.chi2.ppf(.999, np.mean([low(r, W) for r in R["settling"]])))
    own99 = float(H.chi2.ppf(.99, np.mean([low(r, W) for r in R["settling"]])))
    gl, gs, gw = (lambda r: low(r, inner) - r[taus[0]]), (lambda r: low(r, inner) - r[taus[-1]]), (lambda r: low(r, W) - r[taus[-1]])
    lim = dict(under_law=pc("law", gl, 2.5), under_simba=pc("simba", gs, 2.5), over_simba=pc("settling", gw, 97.5), own99=own99, own999=own, settling_true=[pc("settling", gw, q) for q in (2.5, 50, 97.5)], simba_true=[pc("simba", gw, q) for q in (2.5, 50, 97.5)])
    if Ca - Cl < min(-10, lim["under_law"]) and Ca - Cs < min(-10, lim["under_simba"]):
        w = "SETTLING HALOS BEAT BOTH"
    elif Cw - Cs <= 10 and Cl - Cw > 10 and Cw < own:
        w = "SETTLING HALOS KEEP UP"
    elif Cw - Cs > max(10, lim["over_simba"]):
        w = "THE DISCS WANT HALOS THAT HAVE NOT SETTLED"
    else:
        w = "CANNOT TELL"
    return dict(word=w, C_w=Cw, C_all=Ca, C_law=Cl, C_sim=Cs, best=min(taus, key=lambda q: C[q]), best_window=min(W, key=lambda q: C[q]), **lim)


def committed():
    r = subprocess.run(["git", "status", "--porcelain", "--", "shd1.py", "FROZEN_CRITERIA.md"], cwd=HERE, capture_output=True, text=True).stdout
    n = subprocess.run(["git", "ls-files", "--", "shd1.py"], cwd=HERE, capture_output=True, text=True).stdout
    return not r.strip() and bool(n.strip())


OUT = []


def say(*a):
    print(*a, flush=True)
    OUT.append(" ".join(str(x) for x in a))


def save(name, R):
    json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v))
    open(os.path.join(HERE, name + ".out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2, 5.41 and L* FITTED; not theory closed.\n")


nm = lambda q: "without end" if math.isinf(q) else f"{q:g}"
row_ = lambda C, X=None: "  ".join(f"{nm(q)}: {c:.1f}" + (f" ({X[q]})" if X else "") for q, c in C.items())


def report(row):
    lab, t, st, M, xs = load(row)
    taus, R = grid(row), {}
    say(f"{row}: {lab}; {len(t['ms'])} discs, {len(st.idx)} steps; extra width error tried {', '.join(map(str, xs))} dex")
    b = M["canonical", xs[0], 0.0]
    T, V = b.st.data(t["v"] - b.f0)
    for ft in FTS:
        L = least(M, xs, taus, ft, T, V)
        C = {q: w[0]["C"] for q, w in L.items()}
        F = made_up(M, xs, taus, ft)
        o = R[ft] = word(C, F, taus)
        o.update(C={nm(q): c for q, c in C.items()}, x={nm(q): w[1] for q, w in L.items()})
        say(f" [{ft}] misfit by tau (best extra width error): {row_(C, {q: w[1] for q, w in L.items()})}")
        say(f"   law {o['C_law']:.1f}, Simba {o['C_sim']:.1f}, best in the window {o['C_w']:.1f} at tau {nm(o['best_window'])} (own limits 99 / 99.9 per cent {o['own99']:.1f} / {o['own999']:.1f}), best of all {nm(o['best'])}")
        say(f"   window less Simba {o['C_w'] - o['C_sim']:+.1f} (settling true {' '.join('%+.0f' % v for v in o['settling_true'])}; Simba true {' '.join('%+.0f' % v for v in o['simba_true'])}); best inner less law {o['C_all'] - o['C_law']:+.1f} (law true, 2.5 per cent {o['under_law']:+.1f}), less Simba {o['C_all'] - o['C_sim']:+.1f} (Simba true {o['under_simba']:+.1f})")
        say(f"   [{ft}] {o['word']}")
        if row in ("main", "one"):
            for q in dict.fromkeys((taus[0], o["best_window"], o["best"], taus[-1])):
                w, x = L[q]
                m = M[ft, x, q]
                parts = [w["C"] - m.fit(T, V, u)["C"] for u in ((1, 2), (0, 2), (0, 1))]
                o["at_" + nm(q)] = dict(e=w["e"], z=dict(zip(m.keys, w["z"])), parts=parts, r=w["r"])
                say(f"     tau {nm(q)}: level / spread / gas share add {parts[0]:.1f} / {parts[1]:.1f} / {parts[2]:.1f}; star-mass error {w['e']:.2f}; unknowns in errors " + " ".join(f"{k} {z:+.1f}" for k, z in zip(m.keys, w["z"])))
                say("       seen less forecast: level " + " ".join("%+.3f" % v for v in w["r"][:, 0]) + " | spread " + " ".join("%+.3f" % v for v in w["r"][:, 1]) + " | gas share " + " ".join("%+.3f" % v for v in w["r"][:, 2]))
    if row == "main":
        xb = sorted({R[ft]["x"][nm(q)] for ft in FTS for q in window(taus) + [0.0, INF]})
        json.dump([max(xb, key=lambda x: sum(R[ft]["x"][nm(q)] == x for ft in FTS for q in window(taus) + [0.0, INF]))], open(BEST_X, "w"))
    save("shd1_" + row, R)


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "build":
        row, kind, ft, x, tau = sys.argv[2:7]
        lab, t, st, o, _, _ = setup(row)
        model(row, kind, ft, float(x), float(tau), t, st, o)
    elif c == "jobs":
        print("\n".join(" ".join(map(str, j)) for j in jobs(sys.argv[2])))
    elif c == "checks":
        lab, t, st, M, xs = load("main")
        R, ok = {}, True
        b = M["canonical", 0.0, 0.0]
        T, V = b.st.data(t["v"] - b.f0)
        for ft, a, q in (("canonical", 135.9, 0.0), ("alt", 152.0, 0.0), ("canonical", 45.9, INF)):
            y = M[ft, 0.0, q].fit(T, V)["C"]
            ok &= abs(y - a) <= 3
            say(f"control 1 [{ft}] tau {nm(q)}, no extra width error: {y:.1f}, THQ1 {a}: {'ok' if abs(y - a) <= 3 else 'FAILS'}")
        for ft in FTS:
            F = made_up(M, xs, TAUS, ft, seed=950)
            G = made_up(M, xs, TAUS, ft, seed=900)
            best = [min(r, key=r.get) for r in F["settling"]]
            n = sum(0.7 <= q <= 7 for q in best)
            lim = float(H.chi2.ppf(.99, np.mean([min(r[q] for q in window(TAUS)) for r in G["settling"]])))
            k = sum(min(r[q] for q in window(TAUS)) < lim for r in F["settling"])
            ok &= n >= 34 and k >= 38
            say(f"control 2 [{ft}] tau 2 true: least misfit at 0.7 to 7 in {n} of 40 ({'ok' if n >= 34 else 'FAILS'}); inside its own 99 per cent limit {lim:.1f} in {k} of 40 ({'ok' if k >= 38 else 'FAILS'}); best tau: " + ", ".join(f"{nm(q)} x{best.count(q)}" for q in TAUS if q in best))
            for a in ("law", "simba"):
                h = [min(r, key=r.get) for r in F[a]]
                say(f"   {a} true: best tau " + ", ".join(f"{nm(q)} x{h.count(q)}" for q in TAUS if q in h) + "; window less Simba, middle 95 per cent " + " to ".join("%+.0f" % v for v in np.percentile([min(r[q] for q in window(TAUS)) - r[INF] for r in F[a]], [2.5, 97.5])))
            say("   tau 2 true: window less Simba, middle 95 per cent " + " to ".join("%+.0f" % v for v in np.percentile([min(r[q] for q in window(TAUS)) - r[INF] for r in F["settling"]], [2.5, 97.5])))
        say("controls 1 and 2: " + ("PASS" if ok else "NOT ALL PASS"))
        save("shd1_checks", dict(ok=bool(ok)))
    elif c == "count":
        if sys.argv[2] == "main" and not committed():
            sys.exit("commit the program first")
        report(sys.argv[2])
    elif c == "ages":
        lab, t, st, o, _, xs = setup("main")
        S = {}
        for k, kind, sh, tau in (("ages as they are", "age", False, 2.0), ("ages shuffled", "age", True, 2.0)):
            m = model("main", kind, "canonical", 0.02, tau, t, st, o, sh)
            S[k] = m.S0[2, :, 2]
            say(f"{k}, tau 2, canonical: forecast slope with gas share by step " + " ".join("%+.3f" % v for v in S[k]))
        d = S["ages shuffled"] - S["ages as they are"]
        n = int((abs(d) > .01).sum())
        say(f"moves by more than 0.01 dex in {n} of {len(d)} steps ({' '.join('%+.3f' % v for v in d)}): " + ("the ages matter" if n >= 4 else "AGES PLAY NO PART"))
        save("shd1_ages_mutate", dict(moved=d, n=n))
        sys.exit(1)
