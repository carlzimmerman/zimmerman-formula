#!/usr/bin/env python3
"""SHD1, blind second program: halos on their way from an ordinary one to the law's, on the discs of THQ1. Rules: ../FROZEN_CRITERIA.md, choices: CHOICES.md
  python3 -B shd1b.py sky | control | count | row r1 [r2 ...] | share | mutate | direct | exact
Built on THQ1's second program (thq1b.py, imported, not changed). Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math, time
sys.dont_write_bytecode = True
import numpy as np
from multiprocessing import get_context
HERE = os.path.dirname(os.path.abspath(__file__)); LANES = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(LANES, "THQ1_three_questions_at_once", "second_program"))
import thq1b as Q
CACHE = os.path.join(HERE, "cache"); Q.CACHE = CACHE          # own copies; nothing is written into THQ1's folder
G, P10, L10, INF = Q.G, Q.P10, Q.L10, float("inf"); FT = ("canonical", "alt"); NP = 3
TAUS, XS = (0, 0.7, 1.2, 2, 3.5, 7, 15, 50, INF), (0.0, 0.02, 0.04); RT = (0, 0.7, 1.5, 3.5, 8, INF); PARTS = dict(level=(0,), spread=(1,), gas=(2,))
LINES = []


def say(*a): s = " ".join(str(x) for x in a); LINES.append(s); print(s, flush=True)


def save(name, R=None):
    open(os.path.join(HERE, name + ".out"), "w").write("\n".join(LINES) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
    if R is not None: json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=lambda v: v.tolist() if hasattr(v, "tolist") else float(v))


tn = lambda t: "Simba" if t == INF else "law" if t == 0 else f"{t:g}"


# ------------------------------------------------------------------ Simba with the star age of each galaxy
def sky():
    import h5py
    f = h5py.File(os.path.join(Q.EXT, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r"); g, h = f["galaxy_data"], f["halo_data"]
    ms, hi, d30 = (g["dicts/masses." + k][:].astype(float) for k in ("stellar", "HI", "dm_30kpc")); own = g["parent_halo_index"][:]; cen = g["central"][:].astype(bool); age = g["dicts/ages.mass_weighted"][:].astype(float)
    hd = lambda k: h["dicts/" + k][:].astype(float)[own]; share = hd("masses.dm") / hd("masses.total"); z = 0.19202866820626086; rc = 3 * (0.068 ** 2) * (0.3 * (1 + z) ** 3 + 0.7) / (8 * math.pi * G)
    m25, m5 = hd("virial_quantities.m2500c"), hd("virial_quantities.m500c"); ok = cen & (ms > 10 ** 8.8) & (hi > 0) & (d30 > 0) & (m25 > 0) & (m5 > 0)
    r25 = (3 * m25 / (4 * math.pi * 2500 * rc)) ** (1 / 3); r5 = (3 * m5 / (4 * math.pi * 500 * rc)) ** (1 / 3); near = (r25 < 39) & (r25 > 30 / 1.3); M, R = np.where(near, m5, m25), np.where(near, r5, r25)
    slope = np.clip((L10(M * share) - L10(d30)) / (L10(R) - L10(30.0)), 0.4, 2.0); assert np.all(age[ok] > 0) and np.all(np.isfinite(age[ok]))
    np.savez(os.path.join(CACHE, "simba.npz"), ms=L10(ms[ok]), hi=L10(hi[ok]), y=np.stack([L10(d30[ok]), slope[ok]], 1), age=age[ok])
    S = Sky(); say(f"Simba: {ok.sum()} centrals with an age; ages by mass, 16 / 50 / 84 per cent {np.percentile(age[ok], [16, 50, 84]).round(1)} Gyr")
    old = os.path.join(LANES, "THQ1_three_questions_at_once", "second_program", "cache", "simba.npz")
    if os.path.exists(old): o = np.load(old); say("same galaxies and same halo numbers as THQ1's second program:", np.array_equal(o["ms"], L10(ms[ok])) and np.allclose(o["y"], S.Y))
    lm, lh = L10(ms[ok]), L10(hi[ok]); mb = L10(10 ** lm + 1.33 * 10 ** lh); x = lh + Q.HE - lm - Q.usual(np.clip(mb, 8.5, 11.5))
    for a in np.arange(9.5, 11.5, .25):
        k = (mb >= a) & (mb < a + .25); lo, hi_ = x[k] < np.median(x[k]), x[k] >= np.median(x[k]); r = S.res[k, 0]; g_ = age[ok][k]; say(f"  ordinary mass {a:.2f}: {k.sum()} galaxies; median age gas-poor half {np.median(g_[lo]):.1f}, gas-rich half {np.median(g_[hi_]):.1f}; rank link of age and dark mass at equal star and gas mass {np.corrcoef(np.argsort(np.argsort(r)), np.argsort(np.argsort(g_)))[0, 1]:+.2f}")
    save("sky")


class Sky(Q.Simba):
    def __init__(s, shuffle=None):
        super().__init__(); d = np.load(os.path.join(CACHE, "simba.npz")); s.age, s.Y = d["age"].copy(), d["y"]
        if shuffle is not None:
            r = np.random.default_rng(shuffle); o = np.argsort(d["ms"]); a = s.age.copy()
            for i in range(0, len(o), 100): s.age[o[i:i + 100]] = a[r.permutation(o[i:i + 100])]
        s.amid = s.age[s.nn].mean(-1)

    def both(s, lm, lh, lr, U, dm):
        """dark pull (times radius) and star age of the drawn galaxy"""
        y = s.middle(lm, lh); i = np.clip(np.rint((lm - 7.8) / s.H).astype(int), 0, s.nn.shape[0] - 1); j = np.clip(np.rint((lh - 7.2) / s.H).astype(int), 0, s.nn.shape[1] - 1)
        if U is None: t = s.amid[i, j]
        else: n = s.nn[i, j, (U * 25).astype(int)]; y = y + s.res[n]; t = s.age[n]
        return G * P10(y[..., 0] + dm + y[..., 1] * (lr - L10(30.0)) - lr), t


def med(a):
    a = a.ravel(); k = a.size // 2; return float(np.partition(a, k)[k]) if a.size % 2 else float(np.partition(a, (k - 1, k))[k - 1:k + 1].mean())


def three(T, y):
    """THQ1's three numbers (median, spread, robust slope with gas share), same arithmetic, faster for many draws"""
    y = np.atleast_2d(y); O = []
    for n in T["steps"]:
        Y = y[:, n]; A = np.stack([np.ones(len(n)), T["x"][n], T["mb"][n] - T["mb"][n].mean()], 1); m = med(Y); sp = 1.4826 * med(np.abs(Y - m)); W, WY = np.full(len(n), float(len(Y))), Y.sum(0)
        for i in range(6):
            q = np.linalg.solve((A.T * W) @ A, A.T @ WY)
            if i == 5: break
            r = np.abs(Y - A @ q); w = np.minimum(1, 1.5 * 1.4826 * med(r) / np.maximum(r, 1e-9)); W, WY = w.sum(0), (w * Y).sum(0)
        O.append((m, sp, q[1]))
    return np.array(O).T.ravel()


def left(t, tau, how):
    """share of the charge that has not settled"""
    if how == "share": return np.full_like(t, tau)
    if tau == 0: return np.zeros_like(t)
    if tau == INF: return np.ones_like(t)
    if how == "exp": return np.exp(-t / tau)
    a = 2 * t / tau; return -np.expm1(-a) / a


class World:
    """one set of discs with one rule for u; answers any setting of the unknowns for all tau at once"""
    def __init__(s, c):
        s.c = c = dict(dict(discs={}, taus=TAUS, xs=XS, how="steady", mul=1.0, add=0.0, early=False, sig={}, K=40, Kj=40, shuffle=None, seed=77), **c); s.T = T = Q.discs(**c["discs"]); T["v"] = T["v"] + ((-0.0153 - Q.WJ["lean"]) * T["x"] if c.get("wallaby") else 0); s.sky = Sky(c["shuffle"]); s.SIG = {k: v for k, v in dict(Q.SIG, **c["sig"]).items() if k not in ("dc", "a0")}; s.mid = Q.zero(**Q.MID)
        s.spec = [(f, t) for f in FT for t in c["taus"] if t != INF] + [("", INF)] * (INF in c["taus"]); m, _ = Q.behind(T, 0.12); s.refs = s.speeds(s.mid, m[0], m[1], None); s.dr = {}

    def at(s, f, t): return s.spec.index(("" if t == INF else f, t))

    def speeds(s, th, lm, lg, U, spec=None):
        T, c = s.T, s.c; lr = 0.506 * (lg - Q.HE) + T["ring"] + th["D"] + th["ring"] + th["rlean"] * T["x"]; lm = lm + th["s"] + th["sm"] * (lm - 10.5) + th["col"] * (T["gr"] - 0.6) + 2 * th["D"]; lg = lg + th["g"] + 2 * th["D"]
        b = G * (1.12 * (1 + max(th["h2"], 0)) * P10(lm + th["slean"] * T["x"] - lr) + 1.28 * P10(lg + th["glean"] * T["x"] - lr)); dark, t = s.sky.both(lm, lg - Q.HE, lr, U, th["dm"]); t = t * c["mul"] + c["add"]; r = P10(lr); O, us = [], {}
        extra = lambda b, a0: 0.5 * (np.sqrt(b * b + 4 * b * a0 * r) - b)          # the law's own halo: law less plain pull, times radius
        ex = {f: extra(b, Q.A0[f]) for f in FT}
        for f, tau in (s.spec if spec is None else spec):
            u = us[tau] if tau in us else us.setdefault(tau, left(t, tau, c["how"])); p = ex.get(f, 0.0)
            if c["early"] and f and tau > 0: p = extra(b * np.maximum(1 - tau / (2 * t), 0.25), Q.A0[f])
            O.append(0.5 * L10(b + (1 - u) * p + u * dark))
        s.lastage = t; return O

    def own(s, dr, x):
        T = s.T
        if dr.own is None: i = np.radians(T["inc"]); t = np.clip(i + math.radians(3.0) * dr.z[3], 0.1, math.pi / 2); dr.own = L10(np.sin(t) / np.sin(i))
        return T["p1"] * (np.hypot(T["sw"], x) * dr.z[2] + dr.own)

    def mock(s, dr, th, e, xs, spec=None):
        lm, lg = dr.masses(e); T = s.T; O = s.speeds(th, lm, lg, dr.U, spec); f = th["w0"] + th["w1"] * T["xw"] + th["wl"] * T["x"]; w = [s.own(dr, x) - f for x in xs]; return [[v + a for a in w] for v in O]

    def draws(s, K, seed):
        if (K, seed) not in s.dr: s.dr[K, seed] = Q.Draws(s.T, K, seed)
        return s.dr[K, seed]

    def setting(s, job):
        e, k, sign, K, seed = job; th = dict(s.mid)
        if k: th[k] = th[k] + sign * s.SIG[k]
        return np.array([[three(s.T, y - r)[:] for y in ys] for ys, r in zip(s.mock(s.draws(K, seed), th, e, s.c["xs"]), s.refs)])

    def sample(s, f, tau, x, seed):
        """a made-up sample with this tau true, every unknown drawn as in THQ1"""
        rng = np.random.default_rng(seed); e = float(rng.uniform(.04, .20)); th = dict(s.mid); n = len(s.T["steps"])
        for k in s.SIG:
            th[k] = s.mid[k] + s.SIG[k] * rng.normal()
            while k == "h2" and th[k] < 0: th[k] = s.mid[k] + s.SIG[k] * rng.normal()
        v = s.mock(Q.Draws(s.T, 1, int(rng.integers(1 << 31))), th, e, (x,), [("" if tau == INF else f, tau)])[0][0][0]; return v, rng.normal(size=3 * n) * np.repeat((.008, .008, .010), n), rng


# ------------------------------------------------------------------ work shared among at most three processes
W = {}


def begin(c, path):
    W["w"] = World(c); W["p"] = path


def job_setting(j): return W["w"].setting(j)


def fits():
    if "F" not in W: W["F"] = assemble(W["w"], W["p"])
    return W["F"]


def job_sample(j):
    f, tau, x, seed = j; w, F = W["w"], fits(); v, add, rng = w.sample(f, tau, x, seed); T = w.T; mid = w.at(f if f else "canonical", 2 if 2 in w.c["taus"] else w.c["taus"][len(w.c["taus"]) // 2]); V = Q.errors(T, v - w.refs[mid], rng, 200); out = {}
    for ft in ((f,) if f else FT): out[ft] = [[F[w.at(ft, t)][q].solve(three(T, v - w.refs[w.at(ft, t)]) + add, V)["C"] for q in range(len(w.c["xs"]))] for t in w.c["taus"]]
    return out


def assemble(w, path):
    """THQ1's Fit objects (its own solver) from the worked-out numbers"""
    d = np.load(path); S0, up, dn, c0 = d["S0"], d["up"], d["dn"], d["c0"]; keys = [k for k in Q.KEYS if k in w.SIG]; J, H = (up - dn) / 2, (up + dn) / 2 - c0[:, None]; lag = np.array([[np.prod([(e - b) / (a - b) for b in Q.EJ if b != a]) for a in Q.EJ] for e in Q.EF]); F = []
    for m in range(S0.shape[1]):
        F.append([])
        for q in range(S0.shape[2]):
            f = Q.Fit.__new__(Q.Fit); f.one = w.c.get("one", False); f.floor = (.008, .008, .010); f.mid, f.sig, f.keys, f.T = w.mid, w.SIG, keys, w.T
            f.S = np.stack([np.interp(Q.EF, Q.ES, S0[:, m, q, i]) for i in range(S0.shape[3])], 1); f.J = np.einsum("ea,akn->enk", lag, J[:, :, m, q]); f.H = np.einsum("ea,akn->enk", lag, H[:, :, m, q]); F[-1].append(f)
    return F


def work(tag, c, again=False):
    """the grid of numbers for one world, cached; returns world, fits and a pool"""
    p = os.path.join(CACHE, f"grid_{tag}.npz"); w = World(c); pool = get_context("spawn").Pool(NP, begin, (c, p)); keys = [k for k in Q.KEYS if k in w.SIG]
    if again or not os.path.exists(p):
        K, Kj, s = w.c["K"], w.c["Kj"], w.c["seed"]; sj = s if Kj == K else s + 1; jobs = [(e, None, 0, K, s) for e in Q.ES] + [(e, k, g, Kj, sj) for e in Q.EJ for k in keys for g in (1, -1)] + [(e, None, 0, Kj, sj) for e in Q.EJ]
        t0 = time.time(); R = np.array(pool.map(job_setting, jobs, chunksize=1)); a = len(Q.ES); b = a + 6 * len(keys); D = R[a:b].reshape((3, len(keys), 2) + R.shape[1:]); np.savez(p, S0=R[:a], up=D[:, :, 0], dn=D[:, :, 1], c0=R[b:]); print(f"grid {tag}: {time.time() - t0:.0f} s", flush=True)
    return w, assemble(w, p), pool


def made_up(w, pool, x, M=40, seed=5, tag=""):
    """C[truth][footing] = array (sample, tau, x)"""
    p = os.path.join(CACHE, f"made_{tag}.npy")
    if os.path.exists(p): return np.load(p, allow_pickle=True).item()
    t0 = time.time(); jobs, lab = [], []
    for q, tr in enumerate((("settling", 2), ("Simba", INF), ("law", 0))):
        for a, ft in enumerate(FT):
            if tr[1] == INF and x[FT[0]] == x[FT[1]] and a: continue
            for i in range(M): jobs.append(("" if tr[1] == INF else ft, tr[1], x[ft], [seed, q, a, i])); lab.append((tr[0], ft, tr[1] == INF and x[FT[0]] == x[FT[1]]))
    R = pool.map(job_sample, jobs, chunksize=2); O = {}
    for (tr, ft, two), r in zip(lab, R):
        for f in (FT if two else (ft,)): O.setdefault(tr, {}).setdefault(f, []).append(r[f])
    O = {a: {b: np.array(c) for b, c in d.items()} for a, d in O.items()}; np.save(p, O, allow_pickle=True); print(f"made-up {tag}: {time.time() - t0:.0f} s", flush=True); return O


# ------------------------------------------------------------------ words
def reduce(C, taus):
    """from C(tau): C_law, C_sim, C_w, C_all"""
    C = np.asarray(C); t = np.array(taus); win = (t >= 0.7) & (t <= 3.5); return C[..., t == 0][..., 0], C[..., t == INF][..., 0], C[..., win].min(-1), C.min(-1)


def word(C, taus, U, ft, xi=None):
    """C: tau by x of the real discs; U: the made-up samples; xi: the x of this footing, None for the best of all"""
    pick = (lambda A: np.asarray(A).min(-1)) if xi is None else (lambda A: np.asarray(A)[..., xi]); c = pick(C); cl, cs, cw, ca = map(float, reduce(c, taus)); bt = taus[int(np.argmin(c))]
    sl, ss, sw, sa = reduce(pick(U["settling"][ft]), taus); Ls, Ss, _, Sa = reduce(pick(U["Simba"][ft]), taus); Ll, _, _, La = reduce(pick(U["law"][ft]), taus)
    lim = Q.limits(sw); a, b = np.percentile(Ll - La, 97.5), np.percentile(Ss - Sa, 97.5); n = np.percentile(sw - ss, 97.5)
    if bt not in (0, INF) and cl - ca > max(10, a) and cs - ca > max(10, b): W_ = "SETTLING HALOS BEAT BOTH"
    elif cw - cs <= 10 and cl - cw > 10 and cw < lim["p999"]: W_ = "SETTLING HALOS KEEP UP"
    elif cw - cs > 10 and cw - cs > n: W_ = "THE DISCS WANT HALOS THAT HAVE NOT SETTLED"
    else: W_ = "CANNOT TELL"
    return dict(word=W_, C_law=cl, C_sim=cs, C_w=cw, C_all=ca, best_tau=bt, best_x=None if xi is None else xi, best_window_tau=[t for t in taus if .7 <= t <= 3.5][int(np.argmin([q for q, t in zip(c, taus) if .7 <= t <= 3.5]))], C=c.tolist(), lim=lim, lim_law=Q.limits(Ll), lim_sim=Q.limits(Ss), gain_law_true=float(a), gain_sim_true=float(b), w_less_sim_settling_true=np.percentile(sw - ss, [2.5, 50, 97.5]).tolist(), w_less_sim_sim_true=np.percentile(reduce(pick(U["Simba"][ft]), taus)[2] - Ss, [2.5, 50, 97.5]).tolist(), law_less_w_settling_true=np.percentile(sl - sw, [2.5, 50, 97.5]).tolist())


def tell(o, ft, taus):
    say(f"  [{ft}] {o['word']} | C_law {o['C_law']:.1f} (own 99% {o['lim_law']['p99']:.1f}, 99.9% {o['lim_law']['p999']:.1f}) C_sim {o['C_sim']:.1f} (own {o['lim_sim']['p99']:.1f}, {o['lim_sim']['p999']:.1f}) C_w {o['C_w']:.1f} at tau {o['best_window_tau']} (own {o['lim']['p99']:.1f}, {o['lim']['p999']:.1f}) C_all {o['C_all']:.1f} at {tn(o['best_tau'])}")
    say("     C over tau: " + "; ".join(f"{tn(t)} {c:.1f}" for t, c in zip(taus, o["C"])))
    say(f"     C_w - C_sim {o['C_w'] - o['C_sim']:+.1f} (tau 2 true {f1(o['w_less_sim_settling_true'])}; Simba true {f1(o['w_less_sim_sim_true'])}); C_law - C_w {o['C_law'] - o['C_w']:+.1f} (tau 2 true {f1(o['law_less_w_settling_true'])}); below the law {o['C_law'] - o['C_all']:.1f} (law true up to {o['gain_law_true']:.1f}), below Simba {o['C_sim'] - o['C_all']:.1f} (Simba true up to {o['gain_sim_true']:.1f})")


f1 = lambda a: " / ".join(f"{x:+.0f}" for x in a)
f3 = lambda a: " ".join(f"{x:+.3f}" for x in a)


def real(w, F, seed=21):
    """solutions of the real discs: R[model][x]"""
    T = w.T; n = len(T["steps"]); R = []
    for m, r in enumerate(w.refs):
        d = three(T, T["v"] - r); V = Q.errors(T, T["v"] - r, np.random.default_rng(seed)); q = []
        for f in F[m]: b = f.solve(d, V); b["V"] = V; b["parts"] = {k: f.solve(d, V, np.concatenate([np.full(n, i not in p) for i in range(3)]))["C"] for k, p in PARTS.items()}; q.append(b)
        R.append(q)
    return R


def control():
    w, F, pool = work("main", {}); say(f"made-up speeds only; {len(w.T['v'])} discs; short cut from {w.c['K']} made-up skies; x of the samples 0.02"); U = made_up(w, pool, dict(canonical=.02, alt=.02), tag="main"); O = {}
    old = json.load(open(os.path.join(Q.HERE, "run.json")))["models"]; T = w.T
    for f, t, k in (("canonical", 0, "law canonical"), ("alt", 0, "law alt"), ("", INF, "simba")):
        m = w.at(f, t); r = w.refs[m]; c = F[m][0].solve(three(T, T["v"] - r), Q.errors(T, T["v"] - r, np.random.default_rng(21)))["C"]; say(f"control 1, {k}: C at x = 0 {c:.1f}, THQ1's second program {old[k]['C']:.1f}: " + ("passed" if abs(c - old[k]["C"]) < 3 else "NOT PASSED")); O["c1 " + k] = c
    for ft in FT:
        A = U["settling"][ft].min(-1); b = np.argmin(A, 1); n = int(sum(.7 <= TAUS[i] <= 7 for i in b)); cw = reduce(A, TAUS)[2]; l = Q.limits(cw); k = int((cw < l["p99"]).sum()); say(f"control 2 [{ft}] tau 2 true: least misfit at 0.7 to 7 in {n} of 40 (34 asked): {'passed' if n >= 34 else 'NOT PASSED'}; found tau: " + ", ".join(f"{tn(t)} {int((b == i).sum())}" for i, t in enumerate(TAUS)) + f"; C_w inside its 99% limit {l['p99']:.1f} in {k} of 40 (38 asked): {'passed' if k >= 38 else 'NOT PASSED'}; mean {l['mean']:.1f}, largest {l['top']:.1f}"); O["c2 " + ft] = dict(n=n, inside=k)
        for tr in ("Simba", "law"):
            A = U[tr][ft].min(-1); b = np.argmin(A, 1); say(f"    [{ft}] {tr} true: found tau " + ", ".join(f"{tn(t)} {int((b == i).sum())}" for i, t in enumerate(TAUS)))
        say(f"    [{ft}] share of samples whose words would be: " + "; ".join(f"{tr} true: " + ", ".join(f"{a} {c}" for a, c in zip(*np.unique([word(q, TAUS, U, ft)["word"] for q in U[tr][ft]], return_counts=True))) for tr in U))
    # short cut against direct skies
    rng = np.random.default_rng(3); keys = F[0][0].keys; n = len(T["steps"]); D = []
    for i in range(5):
        e = float(rng.choice(Q.EF)); q = list(Q.EF).index(e); p = rng.normal(size=len(keys)); th = dict(w.mid, **{k: w.mid[k] + w.SIG[k] * a for k, a in zip(keys, p)}); y = w.mock(w.draws(40, 77), th, e, (.02,)); D.append([three(T, y[m][0] - w.refs[m]) - (F[m][1].S[q] + F[m][1].J[q] @ p + F[m][1].H[q] @ (p * p)) for m in range(len(w.spec))])
    D = np.sqrt((np.array(D) ** 2).mean(0)); D = D.reshape(len(w.spec), 3, n)
    for m in (0, 3, len(TAUS) - 2, len(w.spec) - 1): say(f"  short cut less direct skies, {w.spec[m][0]} tau {tn(w.spec[m][1])}: level {D[m, 0].mean():.4f} spread {D[m, 1].mean():.4f} slope {D[m, 2].mean():.4f}")
    pool.terminate(); save("control", O)


def count():
    w, F, pool = work("main", {}); U = made_up(w, pool, dict(canonical=.02, alt=.02), tag="main"); pool.terminate(); R = real(w, F); O = {}; T = w.T; n = len(T["steps"]); say(f"REAL DISCS: {len(T['v'])}; steps at log ordinary mass " + " ".join(f"{np.median(T['mb'][i]):.2f}" for i in T["steps"]) + "; discs " + " ".join(str(len(i)) for i in T["steps"]))
    for ft in FT:
        M = [w.at(ft, t) for t in TAUS]; C = np.array([[b["C"] for b in R[m]] for m in M]); o = word(C, TAUS, U, ft); tell(o, ft, TAUS); i = int(np.argmin(C.min(1))); o["best_x"] = XS[int(np.argmin(C[i]))]; o["C_tau_x"] = C.tolist(); o["x_of_tau"] = [XS[a] for a in np.argmin(C, 1)]; o["models"] = {}
        for j, x in enumerate(XS): say(f"     x = {x}: " + " ".join(f"{c:7.1f}" for c in C[:, j]) + f"   word at this x alone: {word(C, TAUS, U, ft, j)['word']}")
        for t, m, c in zip(TAUS, M, C):
            j = int(np.argmin(c)); b = R[m][j]; g = {k: b["C"] - min(q["parts"][k] for q in R[m]) for k in PARTS}; o["models"][tn(t)] = dict(C=b["C"], x=XS[j], e=b["e"], pen=b["pen"], adds=g, value=b["value"], pull=b["pull"]); say(f"     tau {tn(t):5s} x {XS[j]} star-mass error {b['e']:.2f} penalties {b['pen']:5.1f} | adds: level {g['level']:+.1f} spread {g['spread']:+.1f} gas share {g['gas']:+.1f} | pulls: " + " ".join(f"{k} {a:+.1f}" for k, a in b["pull"].items() if abs(a) > .45))
            if t in (0, INF, o["best_tau"], o["best_window_tau"]):
                for a, k in enumerate(("level", "spread", "slope")): q = slice(a * n, (a + 1) * n); say(f"        {k:7s} seen {f3(b['d'][q])} | forecast {f3(b['fit'][q])} | error {f3(np.sqrt(np.diag(b['V']))[q])}")
        O[ft] = o
    save("count", O)


ROWS = dict(r1=("lean of the width rule not applied", dict(discs=dict(lean=False))), r2=("WALLABY's lean (-0.0153 +- 0.0166)", dict(wallaby=True, sig=dict(wl=.0166))), r3=("x = 0", dict(xs=(0.0,))), r4=("x = 0.06", dict(xs=(0.06,))), r5=("above 10^10", dict(discs=dict(mmin=10.0))), r6=("signal to noise 30", dict(discs=dict(snr=30))), r7=("ALFALFA alone", dict(discs=dict(which="alfalfa"))), r8=("u = exp(-t / tau)", dict(how="exp")), r9=("t twice as long", dict(mul=2.0)), r10=("the settled part follows the law of the matter of a time tau ago", dict(early=True)),
            a1=("NOT IN THE RULES: ages carried from the simulation's day (z = 0.19) to today, t + 2.4 Gyr", dict(add=2.4)), a2=("NOT IN THE RULES: spread charged only where a model spreads too much", dict(one=True)), a3=("NOT IN THE RULES: ages shuffled among galaxies of like star mass", dict(shuffle=9)), a4=("NOT IN THE RULES: lean not applied and x = 0.06", dict(discs=dict(lean=False), xs=(.06,))), a5=("NOT IN THE RULES: no halo mass freedom", dict(sig=dict(dm=1e-4))),
            a6=("NOT IN THE RULES, added after the count: x free up to 0.08, each model its own best; samples at x 0.04", dict(xs=(.02, .04, .05, .06, .07, .08), best=True)), a7=("NOT IN THE RULES, added after the count: as a6, lean of the width rule not applied", dict(discs=dict(lean=False), xs=(.02, .04, .05, .06, .07, .08), best=True)))


def rows(names):
    main = json.load(open(os.path.join(HERE, "count.json")))
    for r in names:
        LINES.clear(); lab, c = ROWS[r]; c = dict(dict(taus=RT, Kj=15), **c); bx = {ft: main[ft]["best_x"] for ft in FT}; c.setdefault("xs", tuple(sorted(set(bx.values())))); xi = {ft: c["xs"].index(bx[ft]) if len(c["xs"]) > 1 else 0 for ft in FT}; X = {ft: c["xs"][xi[ft]] for ft in FT}
        if c.get("best"): xi, X = {ft: None for ft in FT}, {ft: .04 for ft in FT}
        t0 = time.time(); w, F, pool = work(r, c); U = made_up(w, pool, X, seed=100 + 7 * list(ROWS).index(r), tag=r); pool.terminate(); R = real(w, F); say(f"{r} {lab}; {len(w.T['v'])} discs; x {X}"); O = {}
        for ft in FT:
            C = np.array([[b["C"] for b in R[w.at(ft, t)]] for t in RT]); o = word(C, RT, U, ft, xi[ft]); tell(o, ft, RT); O[ft] = o; o["x_of_tau"] = [c["xs"][a] for a in np.argmin(C, 1)]; o["C_tau_x"] = C.tolist()
            if c.get("best"): say("     its own best x: " + "; ".join(f"{tn(t)} {x}" for t, x in zip(RT, o["x_of_tau"]))); [say(f"     x = {x}: " + " ".join(f"{a:7.1f}" for a in C[:, j])) for j, x in enumerate(c["xs"])]
            o["changes"] = o["word"] != main[ft]["word"]; say(f"     same word as the main count: {not o['changes']}")
        print(f"{time.time() - t0:.0f} s", flush=True); save("row_" + r, O)


def share():
    us = (0.0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1.0); w, F, pool = work("share", dict(how="share", taus=us, Kj=15)); pool.terminate(); R = real(w, F); say("ONE SHARE u FOR ALL DISCS, no ages; no word"); O = {}
    for ft in FT:
        C = np.array([[b["C"] for b in R[w.at(ft, t)]] for t in us]); say(f"  [{ft}] " + "; ".join(f"u {u:.1f}: {c.min():.1f}" for u, c in zip(us, C)) + f" | least {C.min():.1f} at u {us[int(np.argmin(C.min(1)))]:.1f}, x {XS[int(np.argmin(C[np.argmin(C.min(1))]))]}"); O[ft] = dict(u=us, C=C.tolist())
    save("share", O)


def mutate():
    A, B = World(dict(taus=(2,))), World(dict(taus=(2,), shuffle=4)); n = len(A.T["steps"]); lm, lg = A.draws(40, 77).masses(.12); dr = A.draws(40, 77); O = {}; good = True
    S = [three(A.T, y[0] - r)[2 * n:] for y, r in zip(A.mock(dr, A.mid, .12, (.02,)), A.refs)]; ua = left(A.lastage, 2, "steady"); M = [three(A.T, y[0] - r)[2 * n:] for y, r in zip(B.mock(dr, A.mid, .12, (.02,)), A.refs)]; ub = left(B.lastage, 2, "steady"); um = float(ua.mean())
    H = World(dict(taus=(um,), how="share")); E = [three(A.T, y[0] - r)[2 * n:] for y, r in zip(H.mock(dr, A.mid, .12, (.02,)), A.refs)]; say(f"AGES SHUFFLED among about 100 simulated galaxies of like star mass; tau 2; one share for all = {um:.3f}")
    say("  slope of u with gas share by step: true ages " + f3([np.polyfit(A.T["x"][i], ua[:, i].mean(0), 1)[0] for i in A.T["steps"]]) + " | shuffled " + f3([np.polyfit(A.T["x"][i], ub[:, i].mean(0), 1)[0] for i in A.T["steps"]]))
    for q, ft in enumerate(FT):
        k = int((((M[q] - S[q]) * np.sign(E[q] - S[q])) > .01).sum()); good &= k >= 4; say(f"  [{ft}] forecast slope with gas share: true ages {f3(S[q])} | shuffled {f3(M[q])} | one share {f3(E[q])} | moved by more than 0.01 toward one share in {k} of {n} steps: " + ("ages matter" if k >= 4 else "AGES PLAY NO PART by the page's rule")); O[ft] = dict(true=S[q], shuffled=M[q], share=E[q], steps=k)
    # what the model foretells for old and young discs at equal star and gas mass
    i = [A.at(ft, 2) for ft in FT]; y = A.speeds(A.mid, lm, lg, dr.U)
    for q, ft in enumerate(FT):
        z = y[i[q]] - A.refs[i[q]]; t = A.lastage; d = [np.median(z[:, s][t[:, s] > np.median(t[:, s], 0)]) - np.median(z[:, s][t[:, s] <= np.median(t[:, s], 0)]) for s in A.T["steps"]]; say(f"  [{ft}] foretold at tau 2: speed of the older half less the younger half at equal star and gas mass, by step {f3(d)} dex"); O[ft]["old_less_young"] = d
    say("MUTATED: exit 1"); save("mutate", O); sys.exit(1)


def job_exact(j):
    """least misfit without the short cut: every step from made-up skies"""
    from scipy.optimize import least_squares
    ft, tau, x, e, t0, K = j; w = W["w"]; T = w.T; keys = list(t0); n = len(T["steps"]); m = w.at(ft or "canonical", tau); r = w.refs[m]; d = three(T, T["v"] - r); V = Q.errors(T, T["v"] - r, np.random.default_rng(21)); L = np.linalg.cholesky(np.linalg.inv(V + np.diag(np.repeat(np.array((.008, .008, .010)) ** 2, n)))); dr = w.draws(K, 77)
    res = lambda t: np.r_[L.T @ (d - three(T, w.mock(dr, dict(w.mid, **{k: w.mid[k] + w.SIG[k] * a for k, a in zip(keys, t)}), e, (x,), [w.spec[m]])[0][0] - r)), t]
    lo = np.full(len(keys), -12.0); lo[keys.index("h2")] = -w.mid["h2"] / w.SIG["h2"]; o = least_squares(res, np.clip([t0[k] for k in keys], lo + 1e-3, 12), bounds=(lo, 12.0), diff_step=.05, ftol=1e-3, xtol=1e-3, max_nfev=8); return dict(ft=ft, tau=tau, x=x, e=e, C=float(2 * o.cost), start=float((res(np.clip([t0[k] for k in keys], lo + 1e-3, 12)) ** 2).sum()), pull=dict(zip(keys, o.x)))


ET = (0, 2, 3.5, 7, INF)


def exact():
    main = json.load(open(os.path.join(HERE, "count.json"))); jobs = []; pool = get_context("spawn").Pool(NP, begin, ({}, os.path.join(CACHE, "grid_main.npz")))
    for ft in FT:
        for t in TAUS:
            if t not in ET or (t == INF and ft == "alt"): continue
            b = main[ft]["models"][tn(t)]; jobs += [("" if t == INF else ft, t, x, min(.2, max(.04, b["e"] + de)), b["pull"], 20) for x, de in ((.04, 0), (.04, -.03)) + (((.06, -.05),) if t in (3.5, INF) else ())]
    R = pool.map(job_exact, jobs, chunksize=1); pool.terminate(); say("AFTER THE COUNT: least misfit without the short cut, 20 made-up skies a step; no word by itself")
    for ft in FT:
      for xx in (.04, .06):
        o = {t: min((r for r in R if r["tau"] == t and r["x"] == xx and r["ft"] in ("", ft)), key=lambda r: r["C"]) for t in (ET if xx == .04 else (3.5, INF))}; say(f"  [{ft}] " + f"x {xx}: " + "; ".join(f"{tn(t)} {b['C']:.1f} (star-mass error {b['e']:.2f}" + (f"; short cut {main[ft]['models'][tn(t)]['C']:.1f}" if xx == .04 else "") + ")" for t, b in o.items()))
    save("exact", R)


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "row": rows(sys.argv[2:])
    else: dict(sky=sky, control=control, count=count, share=share, mutate=mutate, exact=exact)[c]()
