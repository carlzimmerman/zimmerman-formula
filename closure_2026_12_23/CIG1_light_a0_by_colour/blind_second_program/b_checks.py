"""CIG1 blind second program, part 4: section 8's checks (a), (b), (c), (e) on the OLD star masses. python3 -W ignore -B b_checks.py -> b_checks.out
No a0 from the real light on the old masses is worked out or printed here, and no word of Q1 or Q2. The real tangential shear is read in check (c) only, which fits star masses at a fixed a0."""
from b_light import *
import json, time
T0 = time.time(); OUT = []; res = {}


def P(s=""): print(s, flush=True); OUT.append(s)
def ck(k, ok, s): res[k] = res.get(k, True) and bool(ok); P(("PASS " if ok else "FAIL ") + s)


SK = [Sky("kids"), Sky("new")]; F = np.load(os.path.join(ST, "sums_new.npz")); d = [max(np.sqrt(((a - b)[:, j] ** 2).sum() / (b[:, j] ** 2).sum()) for j in range(3)) for a, b in ((SK[1].raw[0], F["O2"][:, :3, :NR]), (SK[1].raw[1], F["R2"][:, :, :3, :NR].sum(0)))]
P(f"Lenses: KiDS {SK[0].n:,} (blue {(~SK[0].red).sum():,}, red {SK[0].red.sum():,}); DECADE {SK[1].n:,} (blue {(~SK[1].red).sum():,}, red {SK[1].red.sum():,}).")
P(f"DECADE's four source bins joined here with own code (survey's own distances per cap, extra sources taken out) against WFI21's stored joined sums: root mean square difference over root mean square {d[0]:.1e} round lenses, {d[1]:.1e} round random points"); del F
COL = {"blue": False, "red": True}; LA = Recipe.LA
def parts(col, sk=SK, cut=None): return [(s, q, s.lm[q]) for s in sk for q in [np.flatnonzero((s.red == COL[col]) & (True if cut is None else cut(s)))]]
def fit(p, r, light, **kw): return Fit(p, r.node, LA, light, **kw)
def exact(col, la, scale=0., gas=True):
    """the model of every lens summed directly, no table"""
    for s in SK:
        if s.S is None: s.S, s.Sr = np.zeros((s.n, NR)), np.zeros((s.n, NR))
        for q in np.array_split(np.flatnonzero(s.red == COL[col]), 12): M = 10 ** (s.lm[q] + scale); y = ring_excess(M + ((cold_gas if col == "blue" else hot_gas)(M) if gas else 0), 0., 10 ** la * A0U, 1000.); s.S[q] = s.W[q] * y


P(); P("(a) planted light: a0 1.131e-10 on the old masses, summed lens by lens without the table, times each lens's own weight in each ring")
for col in COL:
    exact(col, np.log10(1.131e-10)); f = [fit(parts(col, sk), recipe(col), "standin").val - np.log10(1.131e-10) for sk in (SK, SK[:1], SK[1:])]; ck("a", max(map(abs, f)) < .01, f"{col}: comes back off by {f[0]:+.5f} dex joined, {f[1]:+.5f} KiDS, {f[2]:+.5f} DECADE (line 0.01)")
P(); P("(b) cross shear in place of the light: its amplitude against the light expected at a0 1.131e-10 on the old masses with gas")
for col in COL:
    for sk, lab in ((SK, "both skies"), (SK[:1], "KiDS"), (SK[1:], "DECADE")):
        p = parts(col, sk); r = recipe(col); a = amplitude(p, lambda lm: r.at(lm, np.log10(1.131e-10)), "cross"); e = err(a); t = f"{col}, {lab}: {a[0]:+.3f} +- {e:.3f} ({a[0] / e:+.1f} errors)"
        if len(sk) == 2: ck("b", abs(a[0]) < 3 * e, t)
        else: P("     " + t)

P(); P("(c) star masses the law must be fed: old masses times one number N, no gas, a0 fixed; the light is real. My model has no simulated surroundings, WFI7 and WFI21 had them, so mine may come out a little higher")
LN = np.arange(-1.6, 1.601, .1); REF = {"canonical": {"blue": 1.0, "red": 2.4}, "alt": {"blue": .8, "red": 2.0}}; NUM = {"canonical": {"blue": (1.00, 1.00), "red": (2.36, 2.22)}, "alt": {"blue": (.83, .83), "red": (1.96, 1.84)}}
CLS = {("canonical", "kids", "red"): ((1.7, 1.1, 2.4), (2.4, 2.0, 2.9), (3.8, 3.4, 4.1)), ("canonical", "kids", "blue"): ((.4, .3, .7), (1.7, 1.2, 2.3), (1.5, .9, 2.1)), ("canonical", "new", "red"): ((1.8, 1.2, 2.4), (1.7, 1.4, 2.0), (3.1, 2.6, 3.5)), ("canonical", "new", "blue"): ((1.3, .8, 1.9), (1.1, .7, 1.6), (1.2, .6, 2.0)),
       ("alt", "kids", "red"): ((1.4, .9, 2.0), (2.1, 1.7, 2.5), (3.3, 3.0, 3.6)), ("alt", "kids", "blue"): ((.3, .3, .6), (1.4, 1.0, 1.9), (1.3, .8, 1.8)), ("alt", "new", "red"): ((1.5, 1.0, 2.0), (1.4, 1.2, 1.7), (2.6, 2.3, 3.1)), ("alt", "new", "blue"): ((1.1, .7, 1.6), (.9, .6, 1.4), (1.0, .5, 1.7))}
for ft in ("canonical", "alt"):
    for col in COL:
        r = recipe(col, gas="none"); sl = CubicSpline(r.LM, CubicSpline(r.LA, r.T, axis=0)(np.log10(MARKS[ft])), axis=0); tab = lambda lm, i: np.exp(sl(lm + LN[i])); f = Fit(parts(col), tab, LN, "real"); n = np.log10(REF[ft][col]); dd = (f.val - n) / f.e
        ck("c", abs(dd) < 2, f"[{ft}] {col}, both skies, all masses in one fit: N {10 ** f.val:.2f} [{10 ** (f.val - f.e):.2f}, {10 ** (f.val + f.e):.2f}]; the frozen page says {REF[ft][col]} (WFI7 {NUM[ft][col][0]}, WFI21 {NUM[ft][col][1]}): {dd:+.1f} of my errors")
        X = []
        for s in SK:
            o = []
            for i in range(3): g = Fit(parts(col, [s], lambda t: t.kl == i), tab, LN, "real"); a, lo, hi = CLS[ft, s.nm, col][i]; dv = (g.val - np.log10(a)) / max((np.log10(hi) - np.log10(lo)) / 2, g.e); X.append(dv); o.append(f"{10 ** g.val:.1f} [{10 ** (g.val - g.e):.1f}, {10 ** (g.val + g.e):.1f}] against {a} [{lo}, {hi}]")
            P(f"     {s.nm}, by class of mass: " + "; ".join(o))
        P(f"     [{ft}] {col}: largest difference by class {max(map(abs, X)):.2f} errors (my own extra look; the page asks for the joined number)")
        for s in SK:        # the same by WFI7's way of weighing rings: data and law both projected on the simulated halos' shape, stored with its results
            q = json.load(open(os.path.join(EXT, "..", "closure_2026_12_22", *(("WFI7_equal_mass_by_light", "wfi7_kids_real.json") if s.nm == "kids" else ("WFI21_decade_light_own_distances", "wfi21_real.json")))))["rings"]; o = []
            for i in range(3): Y, e, T = (np.array(q[f"{i}{col}"][t])[:NR] for t in ("Y", "e", "T")); k = np.flatnonzero((s.kl == i) & (s.red == COL[col])); W = s.W[k]; x = np.array([(T / e ** 2) @ ((W * tab(s.lm[k], j)).sum(0) / W.sum(0)) for j in range(len(LN))]); o.append(f"{10 ** np.interp((T / e ** 2) @ Y, x, LN):.2f} against {CLS[ft, s.nm, col][i][0]}")
            P(f"     {s.nm}, rings weighed as WFI7 did: " + "; ".join(o))

P(); P("(e) MUTATE, on planted light only (old masses with gas, a0 1.131e-10)")
g = np.random.default_rng(7)
for noise in (False, True):
    for col in COL: exact(col, np.log10(1.131e-10))
    for s in SK: s.S, s.Sr = s.S + (s.X if noise else 0), s.Xr if noise else 0 * s.Xr
    for how in ("within each colour and sky", "among all lenses of a sky, colours mixed"):
        o = {c: [] for c in COL}
        for _ in range(6):
            mix = {}
            for s in SK:
                m = s.lm.copy()
                for q in ((s.red, ~s.red) if how[0] == "w" else (np.ones(s.n, bool),)): i = np.flatnonzero(q); m[i] = s.lm[g.permutation(i)]
                mix[s.nm] = m
            for col in COL: p = [(s, k, mix[s.nm][k]) for s, k, _ in parts(col)]; f = fit(p, recipe(col), "standin"); o[col].append((f.val, f.chi2))
        for col in COL:
            b = fit(parts(col), recipe(col), "standin"); a = np.array(o[col]); da, dc = a[:, 0].mean() - b.val, a[:, 1].mean() - b.chi2; ok = abs(da) > .01 or dc > 1; t = f"masses handed out at random {how}, {'cross shear as noise' if noise else 'no noise'}, {col}: log a0 moves {da:+.4f} (scatter {a[:, 0].std():.4f}), shape chi-square {b.chi2:.2f} -> {a[:, 1].mean():.2f} for {b.dof}"
            if noise: P("     " + t)
            else: ck("e shuffle, " + how.split(",")[0], ok, t)
P("     (line used, the page gives none: a0 moves by more than 0.01 dex, the size check (a) allows, or chi-square rises by more than 1)")
from b_run import q1word
for sh in (.3, -.3):
    for noise in (False, True):
        for col in COL:
            exact(col, np.log10(1.1312e-10) + sh)
            for s in SK: q = s.red == COL[col]; s.S[q] += s.X[q] if noise else 0; s.Sr = s.Xr if noise else 0 * s.Xr
            f = fit(parts(col), recipe(col), "standin"); s_ = np.hypot(f.e, .026); w = q1word(f.val, s_)["alt"]; t = f"a0 planted {sh:+.1f} dex off the alt mark, {'cross shear as noise' if noise else 'no noise'}, {col}: read {f.val - np.log10(1.1312e-10):+.3f} +- {s_:.3f}: {w}"
            if col == "blue": ck("e off", w == "OFF", t)
            else: P("     " + t + " (Q1 is asked of blue only)")
P(); P("SUMMARY: " + "; ".join(f"({k}) {'PASS' if v else 'FAIL'}" for k, v in res.items())); P(f"{time.time() - T0:.0f} s"); open(os.path.join(HERE, "b_checks.out"), "w").write("\n".join(OUT) + "\n")
