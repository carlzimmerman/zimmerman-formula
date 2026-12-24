"""CIG2 blind second program, part 2: checks and reading.
  python3 -W ignore -B c_run.py checks            section 8 (a) to (d), on planted light and cross shear only -> c_checks.out, .json
  python3 -W ignore -B c_run.py final --planted   the whole reading on MADE-UP motions and MADE-UP light -> c_run_PLANTED.out, .json
  python3 -W ignore -B c_run.py final             the reading, real light -> c_run_final.out, .json. Refuses if (a) or (b) did not pass; --a-settled lets it run after a failed (a) that was settled in a committed note
Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
from c_weigh import *
import json, time
from scipy.stats import chi2 as CH2
CAL, SCALE, GBMIN, SMAX = .013, .03, .04, .08
ALL = np.ones(NR, bool); BASE = dict(between="both", hdu=4, share=.25, inner="new", sel=None, half=False, gas="new", rg=ALL, rcut=1000., skies=("kids", "new"), cut=None)
NODES = np.arange(-11.3, -9.09, .08)
END = "CIG2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."


class Lenses:
    """parts by colour and cut, made once"""
    def __init__(s, sk, light): s.sk, s.light, s.kept = sk, light, {}
    def __call__(s, col, c):
        if (col, c["cut"]) not in s.kept: s.kept[col, c["cut"]] = [Part(y, COL[col], s.light, c["cut"]) for y in s.sk]
        return [p for p in s.kept[col, c["cut"]] if p.nm in c["skies"]]
def hide(sk):
    """checks and planted runs: the real tangential sums are thrown away before anything is worked out"""
    for s in sk: s.E = s.Er = s.raw = None
def pick(S, col, c): return np.flatnonzero((S.red == COL[col]) & (True if c["sel"] is None else c["sel"](S)))
def kw(c): return dict(gas=c["gas"], half=c["half"])
def between(S, k, y, C0, P):
    """section 5, part 5: mean log M_w of the lenses less the main one, for old alone, new alone, Wisconsin's alone (the last on lenses that have it); then the larger of 0.04 and half the full spread"""
    main = [p.lw(C0) for p in P]; d = {b: float(np.mean(np.concatenate([p.lw(go(S, k, y, b)[0][0]) - m for p, m in zip(P, main)]))) for b in ("old", "new")}
    q = np.isfinite(S.wis[k]); w = go(S, k[q], y[q], "wis")[0][0]; e = np.concatenate([(w[0] + w[1] * (p.wis - 11) - m)[np.isfinite(p.wis)] for p, m in zip(P, main)]); d["wis"] = float(e.mean()); return d, max(GBMIN, (max(d.values()) - min(d.values())) / 2), int(q.sum()), len(e)


def read(S, LN, a0, c, gb=None):
    """one footing, one row: per colour log A with its error parts, and D. gb: the main reading's go-between error of log A per colour (amendment A1.3)"""
    o = {}; F = law(a0, c["rcut"])
    for col, red in COL.items():
        P = LN(col, c); k = pick(S, col, c); y = weigh(S, k, a0, c["hdu"], c["share"], inner=c["inner"]); C, nd, sc = go(S, k, y, c["between"], draws(len(k), int(red))); T = [p.redrawn(C[0], F, **kw(c)) for p in P]; A = amp(P, T, c["rg"]); at = lambda m: float(lg(amp(P, [p.one(C[0], F, m, **kw(c)) for p in P], c["rg"], True))[0])
        Ad = amp(P, [p.drawn(C, F, t[0], **kw(c)) for p, t in zip(P, T)], c["rg"], True); la, ld = lg(A), lg(Ad); chi, dof = shape(P, T, A[0], c["rg"]); r = o[col] = dict(A=float(A[0]), la=float(la[0]), light=float(L.err(la)), weigh=float(np.std(ld[1:])), cal=CAL, scale=abs(at(-SCALE) - at(SCALE)) / 2, chi2=chi, dof=dof, p=float(CH2.sf(chi, dof)), n_gal=len(k), n_none=int((~np.isfinite(y)).sum()), n_drop=nd, scatter=sc, coef=C[0].tolist(), n_lens=sum(len(p.k) for p in P)); r["_la"], r["_ld"], r["_C"], r["_y"], r["_k"], r["_T"] = la, ld, C, y, k, [t[0] for t in T]
        if gb is None: d, m, ng, nl = between(S, k, y, C[0], P); r.update(gb_means=d, gb_mass=m, gb_gal=ng, gb_lens=nl, gb=abs(at(-m) - at(m)) / 2)
        else: r["gb"] = gb[col]
        r["s"] = float(np.sqrt(sum(r[q] ** 2 for q in ("light", "weigh", "cal", "scale", "gb"))))
    b, r = o["blue"], o["red"]; D = r["_la"] - b["_la"]; o["D"] = dict(D=float(D[0]), light=float(L.err(D)), weigh=float(np.std(r["_ld"][1:] - b["_ld"][1:])), gb=float(np.hypot(b["gb"], r["gb"]))); o["D"]["s"] = float(np.sqrt(sum(o["D"][q] ** 2 for q in ("light", "weigh", "gb")))); o["Q1"], o["Q2"] = words(o); return o
def words(o):
    x = [(o[c]["la"], o[c]["s"]) for c in COL]; D, s = o["D"]["D"], o["D"]["s"]
    if any(o[c]["p"] < .01 for c in COL): return "DOES NOT FIT", "DOES NOT FIT"
    return ("CANNOT TELL" if any(not e <= SMAX for _, e in x) else "FAILS LOW" if any(l < -3 * e for l, e in x) else "FAILS HIGH" if any(l > 3 * e for l, e in x) else "MEETS" if all(abs(l) <= 2 * e for l, e in x) else "BETWEEN",
            "ONE STORY" if abs(D) <= 2 * s and s <= SMAX else "RED BENDS MORE" if D > 3 * s else "RED BENDS LESS" if D < -3 * s else "CANNOT TELL")


def root(f):
    """log a0 where log A (rows: NODES, columns: redraws) goes through zero; columns without one are put at the end they point to. Returns values and the share of those"""
    x = np.arange(NODES[0], NODES[-1], .004); g = CubicSpline(NODES, np.where(np.isfinite(f), f, -3.), axis=0)(x); s = g > 0; i = np.where(s.all(0), len(x) - 2, np.where(s.any(0), len(x) - 1 - np.argmax(s[::-1], 0), 0)); i = np.minimum(i, len(x) - 2); q = np.arange(g.shape[1]); a, b = g[i, q], g[i + 1, q]
    with np.errstate(all="ignore"): u = np.clip(np.where(a != b, a / (a - b), 0.), 0, 1)
    return x[i] + .004 * u, float(np.mean(s.all(0) | ~s.any(0)))
def joint(S, LN, c=BASE, noisy=None, only=None):
    """weighing and light with one and the same a0. noisy [draw, galaxy]: log masses of the motions with noise, in place of errors"""
    o = {}
    for col, red in COL.items():
        if only and col not in only: continue
        P = LN(col, c); k = pick(S, col, c); idx = draws(len(k), int(red)); f = dict(light=[], weigh=[], up=[], down=[], gup=[], gdown=[])
        for x in NODES:
            a0 = 10 ** x; F = law(a0, c["rcut"]); y = weigh(S, k, a0, c["hdu"], c["share"]); at = lambda C, m: lg(amp(P, [p.one(C, F, m) for p in P], c["rg"], True))
            if noisy is not None: C = np.concatenate([go(S, k, y)[0], go(S, k, weigh(S, k, a0, lmt=noisy[:, k]))[0]]); T = [np.atleast_2d(p.one(C[0], F)) for p in P]; f["light"].append(lg(amp(P, T, c["rg"], True)))
            else:
                C = go(S, k, y, idx=idx)[0]; T = [p.redrawn(C[0], F) for p in P]; f["light"].append(lg(amp(P, T, c["rg"]))); m = between(S, k, y, C[0], P)[1]
                for n, v in (("up", SCALE), ("down", -SCALE), ("gup", m), ("gdown", -m)): f[n].append(at(C[0], v))
            f["weigh"].append(lg(amp(P, [p.drawn(C, F, t[0]) for p, t in zip(P, T)], c["rg"], True)))
        r = {n: root(np.array(v)) for n, v in f.items() if v}; la = r["light"][0]; w = r["weigh"][0][1:]
        if noisy is not None: o[col] = dict(la=float(la[0]), mean=float(w.mean()), sd=float(w.std()), edge=r["weigh"][1]); continue
        f0 = np.array(f["light"])[:, :1]; h = lambda a, b: float(abs(r[a][0][0] - r[b][0][0]) / 2); e = dict(light=float(L.err(la)), weigh=float(w.std()), cal=float(abs(root(f0 + CAL)[0][0] - root(f0 - CAL)[0][0]) / 2), scale=h("up", "down"), gb=h("gup", "gdown")); o[col] = dict(la=float(la[0]), a0=float(10 ** (la[0] + 10)), s=float(np.sqrt(sum(v * v for v in e.values()))), edge=max(r["light"][1], r["weigh"][1]), **e)
    return o


# ---------------------------------------------------------------- made-up stars and light
TRUE = {"blue": np.array([11.15, .60, .30]), "red": np.array([11.30, .70, .25])}         # log star mass = a + b (old - 11) + c (new - 11); made up, near nothing read
def true_mass(old, new, red): c = np.where(red, *[np.broadcast_to(TRUE[q][:, None], (3, len(old))) for q in ("red", "blue")]); return c[0] + c[1] * (old - 11) + c[2] * (new - 11)
def plant_motions(S, a0, hdu=4, share=.25, more=0.): m = 10 ** (true_mass(S.old, S.new, S.red) + more); return np.log10(motions(m / 2 + share * ~S.red * L.cold_gas(10 ** S.new), S.r[hdu], a0))
def plant_light(sk, a0, noise, by_lens=False, mass=None):
    """light of the lenses' true masses and gas under the law; by_lens: each lens worked out by itself, no table"""
    for s in sk:
        y = np.zeros((s.n, NR)); i = np.flatnonzero(s.ok); lm = true_mass(s.lm[i], s.new[i], s.red[i]) if mass is None else mass(s, i); t = np.zeros(len(i))
        for red in (False, True): q = s.red[i] == red; t[q] = total(lm[q], s.new[i][q], red)
        y[i] = np.concatenate([L.ring_excess(10 ** t[j:j + 1000], 0 * t[j:j + 1000], np.full(len(t[j:j + 1000]), a0 * A0U), 1000.) for j in range(0, len(i), 1000)]) if by_lens else law(a0)(t); s.plant(y, noise)


class Log:
    def __init__(s, mark=""): s.mark, s.out, s.t = mark, [], time.time()
    def __call__(s, x=""): x = s.mark + x if x else x; print(x, flush=True); s.out.append(x)
    def write(s, name, J): s(f"time {time.time() - s.t:.0f} s"); s(END); open(os.path.join(HERE, name + ".out"), "w").write("\n".join(s.out) + "\n"); json.dump(J, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=float)
def clean(o): return {k: clean(v) if isinstance(v, dict) else v for k, v in o.items() if not str(k).startswith("_")}
def head(P, S, sk):
    P(f"MaNGA: {S.n_match} galaxies matched (first row per mangaid, Qual >= 1, own redshift), {S.n_both} with a new mass; old mass 10.4 to 11.8: {S.n} ({(~S.red).sum()} blue, {S.red.sum()} red), {S.n_bad} more without a mass or radius in HDU 2, 4 or 5; galaxies used twice {S.twice}; the table's radii and masses times {S.da:.4f} (median) to stand on H0 70, matter 0.3")
    q = (S.old >= 10.6) & (S.old <= 11.7); P(f"old mass 10.6 to 11.7: {(q & ~S.red).sum()} blue, {(q & S.red).sum()} red (the page: 86, 393). Lenses with a new mass: " + ", ".join(f"{sum((s.ok & (s.red == r)).sum() for s in sk):,} {c}" for c, r in COL.items()) + " (the page: 20,229 blue, 50,070 red)")


# ---------------------------------------------------------------- section 8
def checks():
    P = Log(); J = {}; cat, new, S, sk = load(); hide(sk); head(P, S, sk); P("The real tangential shear is thrown away on loading. Light below is planted or cross shear"); ok = lambda x: "PASS" if x else "FAIL"; tables = S.lmt
    P(); P("(a) planted stars: made-up line in old and new mass, motions under the law; light of the lenses' true masses and gas, each lens by itself without the table, no noise on the light. 0.15 dex of noise drawn 200 times, put in two ways:"); P("    WAY 1, set before the first run: on the mass the motions show. This one gives PASS or FAIL"); P("    WAY 2, added after way 1 had failed: on the star masses themselves, the motions following exactly. Printed beside"); res, res2 = [], []; ND = 200
    for f, a0 in FOOT.items():
        S.lmt = {4: plant_motions(S, a0)}; plant_light(sk, a0, False, by_lens=True); LN = Lenses(sk, "standin"); F = law(a0); g = NOISE * np.random.default_rng(41).standard_normal((ND, S.n)); true = np.log10(a0)
        for way, noisy in ((1, S.lmt[4] + g), (2, plant_motions(S, a0, more=g))):
            JN = joint(S, LN, noisy=noisy)
            for col, red in COL.items():
                p = LN(col, BASE); k = pick(S, col, BASE); C0 = go(S, k, weigh(S, k, a0))[0]; C = np.concatenate([C0, go(S, k, weigh(S, k, a0, lmt=noisy[:, k]))[0]]); m = np.array([np.mean(np.concatenate([q.old for q in p])) - 11, np.mean(np.concatenate([q.new for q in p])) - 11]); d = C[:, 0] + C[:, 1:] @ m - (TRUE[col][0] + TRUE[col][1:] @ m); T = [q.one(C0[0], F) for q in p]; la = lg(amp(p, [q.drawn(C, F, t) for q, t in zip(p, T)], ALL, True)); j = JN[col]
                t = (abs(d[0]) <= .01 and abs(d[1:].mean()) <= .01, abs(la[0]) <= .005 and abs(la[1:].mean()) <= .005, abs(j["la"] - true) <= .01 and abs(j["mean"] - true) <= .01); (res if way == 1 else res2).extend(t); w = lambda x: ok(x) if way == 1 else "ok" if x else "not ok"; n = ND ** .5
                P(f"way {way} [{f}] {col}: {w(t[0])} stars of the lenses off by {d[0]:+.4f} dex without noise, {d[1:].mean():+.4f} +- {d[1:].std() / n:.4f} mean of the draws (line 0.01), single draws scatter {d[1:].std():.3f}; {w(t[1])} log A {la[0]:+.5f} without noise, {la[1:].mean():+.4f} +- {la[1:].std() / n:.4f} (line 0.005), scatter {la[1:].std():.3f}; {w(t[2])} joint a0 off by {j['la'] - true:+.5f} without noise, {j['mean'] - true:+.4f} +- {j['sd'] / n:.4f} (line 0.01), scatter {j['sd']:.3f}")
                J[f"a way {way} {f} {col}"] = dict(stars=(d[0], d[1:].mean(), d[1:].std()), logA=(la[0], la[1:].mean(), la[1:].std()), a0=(j["la"] - true, j["mean"] - true, j["sd"]))
        k = pick(S, "blue", BASE); big = NOISE * np.random.default_rng(42).standard_normal((4000, len(k))); x = lambda share: weigh(S, k, a0, share=share, lmt=plant_motions(S, a0, share=share)[k] + big) - true_mass(S.old[k], S.new[k], S.red[k]); P(f"    cause of way 1's shift, [{f}] blue, plain mean over the galaxies, 4,000 draws, no line and nothing dropped: {np.nanmean(x(0.)):+.4f} dex without gas (the law's own bend: M g/(g + a0) is not a power law), {np.nanmean(x(.25)):+.4f} with the gas taken off")
    S.lmt = tables; J["a"], J["a_way2"], J["a_without_noise"] = all(res), all(res2), all(abs(J[f"a way 1 {f} {c}"]["stars"][0]) <= .01 and abs(J[f"a way 1 {f} {c}"]["logA"][0]) <= .005 and abs(J[f"a way 1 {f} {c}"]["a0"][0]) <= .01 for f in FOOT for c in COL)

    P(); P("(b) cross shear in place of the light, against the law's light on the weighed masses (line: 2.5 errors)"); LX = Lenses(sk, "cross"); res = []; CF = {}
    for f, a0 in FOOT.items():
        for col, red in COL.items():
            k = pick(S, col, BASE); y = weigh(S, k, a0); C, nd, sc = go(S, k, y); CF[f, col] = C[0]; p = LX(col, BASE); A = amp(p, [q.redrawn(C[0], law(a0)) for q in p], ALL); e = L.err(A); res.append(abs(A[0]) <= 2.5 * e); J[f"b {f} {col}"] = (A[0], e); P(f"[{f}] {col}: {ok(res[-1])} A {A[0]:+.3f} +- {e:.3f} ({A[0] / e:+.1f} errors). Weighing: {len(k)} galaxies, {int((~np.isfinite(y)).sum())} with nothing left after gas, {nd} dropped beyond 4 robust errors, scatter round the line {sc:.3f} dex")
    J["b"] = all(res)

    P(); P("(c) whole star mass over old mass, canonical, no gas inside r, old mass 10.8 to 11.4 (line: 0.06 dex from every number the page gives)"); res = []
    for col, ref in (("red", (2.08,)), ("blue", (1.42, 1.56))):
        k = pick(S, col, BASE); y = weigh(S, k, FOOT["canonical"], share=0.); q = (S.old[k] >= 10.8) & (S.old[k] <= 11.4); v = (y - S.old[k])[q]; c = go(S, k, y, "old")[0][0]; w = float(np.mean(c[0] + c[1] * (S.old[k][q] - 11) - S.old[k][q])); d = [v.mean() - np.log10(x) for x in ref]; res.append(all(abs(x) <= .06 for x in d)); J[f"c {col}"] = (10 ** v.mean(), d)
        P(f"{col}: {ok(res[-1])} mean factor {10 ** v.mean():.2f} (mean of the logs, {q.sum()} galaxies, +- {v.std() / np.sqrt(q.sum()):.3f} dex; median {10 ** np.median(v):.2f}; from the line on the old mass alone {10 ** w:.2f}) against " + ", ".join(f"{x:.2f} ({e:+.3f} dex)" for x, e in zip(ref, d)))
    J["c"] = all(res); Z = S.anyz(); k = np.arange(Z.n); y = weigh(Z, k, FOOT["canonical"], share=0.) - Z.old; q = (Z.old >= 10.8) & (Z.old <= 11.4); o = S.flag[Z.row] == 0; J["c any flag"] = {c: 10 ** y[q & (Z.red == r)].mean() for c, r in COL.items()}
    P("    beside, looking for the cause: MaNGA galaxies with any redshift flag in the group catalogue, new mass not asked for: " + "; ".join(f"{c} {10 ** y[q & (Z.red == r)].mean():.2f} from {(q & (Z.red == r)).sum()}, of them flag 0 {10 ** y[q & o & (Z.red == r)].mean():.2f} from {(q & o & (Z.red == r)).sum()}, flag -1 {10 ** y[q & (S.flag[Z.row] == -1) & (Z.red == r)].mean():.2f} from {(q & (S.flag[Z.row] == -1) & (Z.red == r)).sum()}, redshift assigned (flag above 0) {10 ** y[q & (S.flag[Z.row] > 0) & (Z.red == r)].mean():.2f} from {(q & (S.flag[Z.row] > 0) & (Z.red == r)).sum()}" for c, r in COL.items()))

    P(); P("(d) sabotage, on planted light: the law's light on the weighed masses with the real cross shear as noise"); res = []
    for f, a0 in FOOT.items():
        plant_light(sk, a0, True, mass=lambda s, i: np.where(s.red[i], *[CF[f, c][0] + CF[f, c][1] * (s.lm[i] - 11) + CF[f, c][2] * (s.new[i] - 11) for c in ("red", "blue")])); LN = Lenses(sk, "standin"); F = law(a0); at = lambda col, c, m=0.: float(lg(amp(LN(col, BASE), [q.one(CF[f, c], F, m) for q in LN(col, BASE)], ALL, True))[0]); v = {c: (at(c, c), at(c, c, np.log10(1.6))) for c in COL}; res += [v[c][1] - v[c][0] < -.08 for c in COL]; D0, D1 = v["red"][0] - v["blue"][0], at("red", "blue") - at("blue", "red"); J[f"d {f}"] = dict(moved={c: v[c][1] - v[c][0] for c in COL}, D=(D0, D1))
        P(f"[{f}] weighed masses times 1.6: " + "; ".join(f"{c} {ok(v[c][1] - v[c][0] < -.08)} log A {v[c][0]:+.3f} -> {v[c][1]:+.3f} ({v[c][1] - v[c][0]:+.3f}, line -0.08)" for c in COL) + f". Red lenses weighed with the blue line and the reverse: D {D0:+.3f} -> {D1:+.3f} ({D1 - D0:+.3f})")
    J["d"] = all(res); P(); P("SUMMARY: " + "; ".join(f"({x}) {ok(J[x])}" for x in "abcd")); P.write("c_checks", J)


# ---------------------------------------------------------------- the reading
def rings(*out): r = ALL.copy(); r[list(out)] = False; return r
def far(S): return S.z > .05
def central(S): return S.psat < .5
ROWS = [("1 old mass alone as go-between", dict(between="old")), ("2 new mass alone as go-between", dict(between="new")), ("3 JAM table HDU 5 (spherical)", dict(hdu=5)), ("4 HDU 2 (mass follows light)", dict(hdu=2)), ("5 MaNGA above redshift 0.05", dict(sel=far)), ("6 centrals only (P_SAT < 0.5)", dict(sel=central)), ("7 only the inner half heavy", dict(half=True)), ("8 no gas inside r", dict(share=0.)), ("9 half the cold gas inside r", dict(share=.5)), ("10 no gas in the light", dict(gas="none")), ("11 gas from the weighed mass", dict(gas="weighed")),
        ("12 without the innermost ring", dict(rg=rings(0))), ("13 without 190 to 300 kpc", dict(rg=rings(5, 6))), ("14 extra pull cut at 300 kpc", dict(rcut=300.)), ("15 KiDS alone", dict(skies=("kids",))), ("16 DECADE alone", dict(skies=("new",)))]
BESIDE = [("9 the other way: half of 0.25 inside r", dict(share=.125)), ("11 and also for the gas inside r", dict(gas="weighed", inner="weighed")), ("6 and lenses with P_SAT < 0.5 only", dict(sel=central, cut=central))]


def final(planted, told=False):
    P = Log("PLANTED " if planted else ""); J = dict(PLANTED=planted)
    if not planted: c = json.load(open(os.path.join(HERE, "c_checks.json"))); assert c["b"], "check (b) did not pass: no reading"; assert c["a"] or told, "check (a) did not pass: no reading. If that has been settled in the open in a committed note, add --a-settled"
    cat, new, S, sk = load(); head(P, S, sk)
    if planted:
        hide(sk); at = 1.25e-10; g = np.random.default_rng(77); com = NOISE * g.standard_normal(S.n); S.lmt = {h: plant_motions(S, at, h) + com + .03 * g.standard_normal(S.n) for h in S.lmt}; plant_light(sk, at, True); P(f"NOTHING BELOW IS A RESULT. Motions: made-up stars under the law with a0 {at * 1e10:.2f}e-10 and 0.15 dex of noise; light: the law on the same stars, the real cross shear as noise. The real motions and the real tangential shear are not used")
    LN = Lenses(sk, "standin" if planted else "real"); M = {}
    if planted: P("truth: mean log star mass of the lenses " + ", ".join(f"{c} {np.mean(np.concatenate([true_mass(p.old, p.new, np.full(len(p.k), COL[c])) for p in LN(c, BASE)])):.3f}" for c in COL))
    tell = lambda lab, o, m="": P(f"{lab:42s}" + " | ".join(f"{c} A {o[c]['A']:.3f}, log A {o[c]['la']:+.3f}, s {o[c]['s']:.3f} ({o[c]['la'] / o[c]['s']:+.1f} s)" for c in COL) + f" | D {o['D']['D']:+.3f}, s_D {o['D']['s']:.3f} | {o['Q1']} | {o['Q2']}{m}")
    for f, a0 in FOOT.items():
        o = M[f] = read(S, LN, a0, BASE); J[f] = dict(main=clean(o), rows={}, beside={}); gb = {c: o[c]["gb"] for c in COL}; P(); P(f"==== {f}, a0 {a0 * 1e10:.4f}e-10 ====")
        for c in COL:
            r = o[c]; d = r["gb_means"]; P(f"{c}: {r['n_gal']} galaxies weighed ({r['n_none']} with nothing left after gas, {r['n_drop']} dropped beyond 4 robust errors), log M_w = {r['coef'][0]:.3f} + {r['coef'][1]:.3f} (old - 11) + {r['coef'][2]:.3f} (new - 11), scatter {r['scatter']:.3f} dex; {r['n_lens']:,} lenses")
            P(f"{c}: A = {r['A']:.3f}, log A = {r['la']:+.3f}, s = {r['s']:.3f} dex: light {r['light']:.3f}, weighing {r['weigh']:.3f}, calibration {r['cal']:.3f}, scale of the motions {r['scale']:.3f} (from {SCALE} in mass), go-between {r['gb']:.3f} (from {r['gb_mass']:.3f} in mass; mean log M_w of the lenses less the main one: old alone {d['old']:+.3f}, new alone {d['new']:+.3f}, Wisconsin's alone {d['wis']:+.3f} from {r['gb_gal']} galaxies on {r['gb_lens']:,} lenses)")
            P(f"{c}: shape chi-square {r['chi2']:.1f} for {r['dof']}, chance {r['p']:.3f}{' -> DOES NOT FIT' if r['p'] < .01 else ''}"); Q = LN(c, BASE)
            for t, u in (("light", [p.Y[0] for p in Q]), ("A x law", [r["A"] * v for v in r["_T"]]), ("+-", [np.sqrt(p.v) for p in Q])): P(f"    {t:8s}" + "   ".join({"kids": "KiDS ", "new": "DECADE "}[p.nm] + " ".join(f"{x:6.1f}" for x in v) for p, v in zip(Q, u)))
        d = o["D"]; P(f"D = log A(red) - log A(blue) = {d['D']:+.3f}, s_D = {d['s']:.3f}: light {d['light']:.3f}, weighing {d['weigh']:.3f}, go-between {d['gb']:.3f}")
        P("mean log(M_w / catalogue mass) of the lenses (error: weighing, go-between, scale of the motions; the last drops out of the difference)"); J[f]["over_catalogue"] = {}
        for cm, i in (("old", 1), ("new", 2)):
            v = {}
            for c in COL: Q = LN(c, BASE); a, b = (np.mean(np.concatenate([getattr(p, x) for p in Q])) for x in ("old", "new")); C = o[c]["_C"]; w = C[:, 0] + C[:, 1] * (a - 11) + C[:, 2] * (b - 11) - (a if i == 1 else b); v[c] = (float(w[0]), float(np.std(w[1:])), o[c]["gb_mass"])
            e = {c: float(np.sqrt(v[c][1] ** 2 + v[c][2] ** 2 + SCALE ** 2)) for c in COL}; dd, ed = v["red"][0] - v["blue"][0], float(np.sqrt(sum(v[c][j] ** 2 for c in COL for j in (1, 2)))); J[f]["over_catalogue"][cm] = {**{c: (v[c][0], e[c]) for c in COL}, "red less blue": (dd, ed)}; P(f"    over the {cm} mass: " + ", ".join(f"{c} {v[c][0]:+.3f} +- {e[c]:.3f} (weighing {v[c][1]:.3f})" for c in COL) + f"; red less blue {dd:+.3f} +- {ed:.3f}")
        P(f"WORDS {f}: Q1 {o['Q1']}; Q2 {o['Q2']}"); P(); tell("MAIN", o); ch, no = dict(Q1=[], Q2=[]), dict(Q1=[], Q2=[])
        for lab, x in ROWS:
            q = read(S, LN, a0, {**BASE, **x}, gb); J[f]["rows"][lab] = clean(q); pw = dict(Q1=max(q[c]["s"] for c in COL) <= SMAX, Q2=q["D"]["s"] <= SMAX); [(ch if pw[w] else no)[w].append(lab) for w in pw if not pw[w] or q[w] != o[w]]; tell(lab, q, "".join(f"  [{w}: NO POWER]" if not pw[w] else f"  [{w} CHANGED]" if q[w] != o[w] else "" for w in pw))
        J[f].update(fragile=ch, nopower=no)
        for w in ch: P(f"{f} {w}: {o[w]}{', FRAGILE (' + '; '.join(ch[w]) + ')' if ch[w] else ', no row with power changes it'}. NO POWER: {'; '.join(no[w]) or 'none'}")
        P("beside, not counted")
        for lab, x in BESIDE: q = read(S, LN, a0, {**BASE, **x}, gb); J[f]["beside"][lab] = clean(q); tell(lab, q)
    P(); P("a0 at which light and motions agree (weighing and light with the same a0; no footing enters; no word)"); J["joint"] = joint(S, LN)
    for c, r in J["joint"].items(): P(f"{c}: a0 {r['a0']:.3f}e-10, error {r['s']:.3f} dex (x {10 ** -r['s']:.2f} to {10 ** r['s']:.2f}): light {r['light']:.3f}, weighing {r['weigh']:.3f}, calibration {r['cal']:.3f}, scale {r['scale']:.3f}, go-between {r['gb']:.3f}" + (f"; {r['edge']:.3f} of the redraws have none between {10 ** (NODES[0] + 10):.2f} and {10 ** (NODES[-1] + 10):.1f}" if r["edge"] else "") + (f"; planted 1.250, off by {r['la'] - np.log10(1.25e-10):+.3f}" if planted else ""))
    P(); P.write("c_run_PLANTED" if planted else "c_run_final", J)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a == ["checks"]: checks()
    elif a == ["final", "--planted"]: final(True)
    elif a in (["final"], ["final", "--a-settled"]): final(False, len(a) == 2)
    else: sys.exit(__doc__)
