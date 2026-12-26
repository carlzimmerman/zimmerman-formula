"""STW1 addendum A2, first program: the gas trend, line against line. Rules: ADDENDUM_A2.md, committed alone before this file.
    nice -n 5 python3 -B -W ignore stw1_a2.py check                 known answer (a): LWT1's stored numbers come back
    nice -n 5 python3 -B -W ignore stw1_a2.py mock PLANTED SEED     known answer (b): one made-up survey with FASHI's losses, every disc on the law with a planted slope
    nice -n 5 python3 -B -W ignore stw1_a2.py read GROUP LIST       GROUP O (the page's), L, E; LIST found, mended, light (star masses alone), survey (weights and cut alone), snr25 (mended, signal to noise 25 up)
    nice -n 5 python3 -B -W ignore stw1_a2.py light                 what the light's own error means for the number of halos of light
    nice -n 5 python3 -B -W ignore stw1_a2.py same [NEED]           by looking, after the reading, no vote: which a0 the mended discs and the discs with curves ask for when their lines are built; it led to ADDENDUM_A3.md
Lines are built by LWT1's builder with its wrong step taken out (lwt1_right.py). Added here: halos of light, weights, the cut, the light correction.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import inspect, json, math, os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); LW = os.path.join(HERE, "..", "..", "closure_2026_12_24", "LWT1_line_width_reading"); sys.path[:0] = [LW, os.path.join(LW, "second_program")]
import numpy as np, pandas as pd, lwt1_lib as L
_s = inspect.getsource(L.level); assert _s.count("* s0 / F[q][1]") == 1; exec(compile(_s.replace("* s0 / F[q][1]", ""), "level", "exec"), L.__dict__)
import lwt1 as Z, lwt1b_lib as B; sys.path.insert(0, HERE); import stw1_a1 as A; T = A.T; say = T.say; L10 = np.log10
FULL = dict(canonical=.0230, alt=.0227, moster=.0206); CH = .0035      # LWT1's full errors for its group O (lwt1_run_O_*.out) and the chance part in them
# ------------------------------------------------------------------ halos of light in LWT1's builder
PJ = {q: json.load(open(os.path.join(HERE, f"stw1_a1_part_all{l}.json"))) for q, l in (("three", "_both"), ("frozen", ""))}
def desi(name): d = pd.read_pickle(os.path.join(A.STORE, f"list_{name}.pkl")); d = d[d.kind == "radio"].drop_duplicates("k"); return np.polyfit(d.lms.values.astype(float) - 10.4, d.lmd.values.astype(float), 1)
OLD, RHO, FB = L.curve, 136., 5.41
def curve(ms, mg, Rd, rh, w, a0, bulge=None):
    """LWT1's curve; a0 = ("light", A, B, line to DESI's star mass, squeezed): PLG1's halo of light round the same ordinary matter"""
    if not (isinstance(a0, tuple) and a0[0] == "light"): return OLD(ms, mg, Rd, rh, w, a0, bulge)
    _, a, b_, m, sq = a0; b = OLD(ms, mg, Rd, rh, w, 0., bulge); r = L.U[None] * rh[:, None]; lM = (a + b_ * (np.polyval(m, ms - 10.4) - 10.4))[:, None]; M = 10 ** lM; c = 10 ** (.905 - .101 * (lM - 12 + math.log10(.7))); f = lambda x: np.log1p(x) - x / (1 + x); v = L.G * M * f(c * r / (M / (4 / 3 * np.pi * 200 * RHO)) ** (1 / 3)) / f(c) / r
    return b + (v * (.45 + .38 * (FB * b / v + 1.16) ** .53) if sq else v)
L.curve = curve
# ------------------------------------------------------------------ discs
def discs(light, need=15.):
    """LWT1's table; star masses corrected or not, all tilts on one level; with each disc its share of lines found and whether its line would stay above need"""
    t = L.table(); f = A.catalogue().reindex(t["n"]); t["C"] = f.completeness.values.astype(float); assert np.isfinite(t["C"]).all() and np.allclose(f.W_50.values, t["W"])
    if light: d = A.shift(f.v_opt.values.astype(float) / A.KM, t["gr"], "radio"); t["ms"] = t["ms"] + d; t["m0"] = t["m0"] + d
    t = L.level(t); return dress(t, need)
def dress(t, need): V = dict(ms=t["ms"], hi=t["mg"] - L.HE, lv=L10(t["W"] / 2 / np.sin(np.radians(t["inc"]))), W=t["W"], snr=t["snr"], tilt=t["inc"]); t["safe"] = A.safe(V, need); t["wt"] = 1 / np.maximum(t["C"], .05); return t
def two(y, e, w): return np.array([L.beta(y, e["x"], e["mb"], w), B.slope(y, e["x"], e["mb"], w)])      # GSH1's reader, the second program's
def chance(y, e, w, n=60):
    g = np.random.default_rng(5); N = len(y); return np.std([two(y, e, w * np.bincount(g.integers(0, N, N), minlength=N)) for _ in range(n)], 0, ddof=1)
def pictures(line, names=("canonical", "alt", "moster", "three", "frozen")):
    o = {}
    for q in names: o[q] = [L.A0[q]] if q in L.A0 else [(q, 0., 0.)] if q == "moster" else [("light", PJ[q]["halo"]["A"], PJ[q]["halo"]["B"], line, s) for s in (False, True)]
    return o
NAME = dict(canonical="the law, canonical", alt="the law, alt", moster="Moster's halos", three="halos of light, three times the light", frozen="halos of light, as frozen")
def built(e, par, slp, d, p): return np.stack([L.logw(e, a, slp, d, p) for a in par])
def read(group, name):
    light, survey = name in ("mended", "light", "snr25"), name in ("mended", "survey", "snr25"); need = 25. if name == "snr25" else 15.; t = discs(light, need); slp = L.density(L.cut(t, t["comp"] == 0)); e = Z.group(t, group); k = (e["safe"] if survey else np.ones(len(e["W"]), bool)) & (e["snr"] >= need); e = L.cut(e, k); w = e["wt"] if survey else np.ones(len(e["W"])); d = L.donors("SPARC"); p = L.pick(d, e["mb"], e["x"], K=3); lw = L10(e["W"]); sin = L10(2 * np.sin(np.radians(e["inc"]))); line = desi("all" if light else "same"); R = {}
    say(f"STW1 A2, group {group}, {name}: {len(lw)} discs, share of lines found, middle {np.median(e['C']):.2f}; DESI's star mass = {line[1]:.3f} + {line[0]:.3f} (ours - 10.4)"); s = two(lw - sin, e, w); say(f"   the width itself goes with gas share by {s[0]:+.4f}, second reader {s[1]:+.4f}")
    for q, par in pictures(line).items():
        Y = lw - built(e, par, slp, d, p); v = np.mean([two(y, e, w) for y in Y], 0); c = chance(Y[0], e, w); mid = np.mean([A.middle(y, w) for y in Y]); R[q] = dict(n=len(lw), slope=v.tolist(), chance=c.tolist(), middle=float(mid), each=[two(y, e, w).tolist() for y in Y]); say(f"   {NAME[q]:40s} width seen less built, slope on gas share {v[0]:+.4f} +- {c[0]:.4f} (chance), second reader {v[1]:+.4f} +- {c[1]:.4f}; middle {mid:+.4f} dex")
    json.dump(R, open(os.path.join(HERE, f"stw1_a2_read_{group}_{name}.json"), "w"), indent=1); T.save(f"a2_read_{group}_{name}")
# ------------------------------------------------------------------ known answers
def check():
    t = discs(False); slp = L.density(L.cut(t, t["comp"] == 0)); e = Z.group(t, "O"); d = L.donors("SPARC"); p = L.pick(d, e["mb"], e["x"], K=3); lw = L10(e["W"]); ok = True
    for q in ("canonical", "moster"):
        W = json.load(open(os.path.join(LW, f"lwt1_right_{q}.json")))["O"]; v = two(lw - L.logw(e, pictures(None, (q,))[q][0], slp, d, p), e, np.ones(len(lw))); g = max(abs(v[0] - W["built"]), abs(v[1] - W["biweight"])); ok &= g < 1e-6; say(f"{'PASS' if g < 1e-6 else 'FAIL'} (a) {NAME[q]}, {len(lw)} discs: {v[0]:+.4f}, {v[1]:+.4f}; stored {W['built']:+.4f}, {W['biweight']:+.4f}")
    say("KNOWN ANSWER (a): " + ("PASS" if ok else "NOT PASSED")); T.save("a2_check")
def mock(plant, seed, n=30000):
    """LWT1's made-up sky (true masses = the listed ones; then errors of masses, tilts, sizes) with FASHI's losses: discs put nearer or farther, lines lost by the paper's formula"""
    g = np.random.default_rng(700 + seed); t0 = L.level(L.cut(L.table(), L.table()["comp"] == 0)); f = A.catalogue().reindex(t0["n"]); d = L.donors("SPARC"); j = g.integers(0, len(t0["n"]), n); t = {k: v[j] for k, v in t0.items()}; N = lambda s: g.normal(size=n) * s; up = 10 ** g.uniform(-.5, .1, n); ci = np.where(t["ba"] > .22, np.cos(np.radians(t["inc"])), g.random(n) * .12); sin = np.sqrt(1 - ci ** 2)
    pk = L.pick(d, t["mb"], t["x"], K=6)[np.arange(n), g.integers(0, 6, n)][:, None]; lw = L.logw(t, L.A0["canonical"], None, d, pk, e=0., shrink=False, sin=sin) + N(.05) - np.where(g.random(n) < .1, abs(N(.15)), 0) + plant * t["x"]; W = 10 ** lw; C = A.found(f.S_bf.values[j] / 1000 * up, W, f.rms_beam.values[j]); snr = t["snr"] * up * np.sqrt(t["W"] / W); q0 = np.clip(.2 + N(.04), .08, .35); ba = np.clip(np.sqrt(ci ** 2 * (1 - q0 ** 2) + q0 ** 2) + N(.02), .05, 1.)
    u = dict(t, W=W, C=C, snr=snr, ba=ba, inc=L.B2.tilt(ba), ms=t["ms"] + N(.12), mg=t["mg"] + N(1.) * t["eg"], Rd=t["Rd"] * 10 ** N(.05)); u["m0"] = u["ms"]; u["mb"], u["x"] = L.xof(u["ms"], u["mg"]); u = L.level(L.cut(u, u["inc"] >= 30)); o = []
    for lab, k in (("all, found or not", np.ones(len(u["W"]), bool)), ("found", None), ("mended", None)):
        if k is None: k = (np.random.default_rng(seed).random(len(u["W"])) < u["C"]) & (u["snr"] >= 15)
        v = dress(L.cut(u, k), 15.); slp = L.density(v); e = L.cut(v, (v["inc"] >= 45) & (v["inc"] <= 80)); e = L.cut(e, e["safe"]) if lab == "mended" else e; w = e["wt"] if lab == "mended" else np.ones(len(e["W"])); y = L10(e["W"]) - L.logw(e, L.A0["canonical"], slp, d, L.pick(d, e["mb"], e["x"], K=3)); r = two(y, e, w); o.append(r); say(f"   planted {plant:+.3f}, survey {seed}, {lab:18s} {len(y):6d} discs: {r[0]:+.4f}, second reader {r[1]:+.4f}; middle {A.middle(y, w):+.4f}")
    json.dump(np.array(o).tolist(), open(os.path.join(HERE, f"stw1_a2_mock_{plant}_{seed}.json"), "w")); T.save(f"a2_mock_{plant}_{seed}")
def light():
    """what the light's own error means for the slope that halos of light leave on the mended list (group O): the slope of halo mass on star mass moved by 0.1 at log star mass 10.4 and at 10.7, all halos moved by 0.1 dex; and the same moves put to PLG1's third line, whose error from the light is stored"""
    n = A.load("all", "_both"); t = discs(True); slp = L.density(L.cut(t, t["comp"] == 0)); e = Z.group(t, "O"); e = L.cut(e, e["safe"]); w = e["wt"]; d = L.donors("SPARC"); p = L.pick(d, e["mb"], e["x"], K=3); lw = L10(e["W"]); m = desi("all"); a0, b0 = PJ["three"]["halo"]["A"], PJ["three"]["halo"]["B"]; f = lambda a, b: np.mean([two(lw - L.logw(e, ("light", a, b, m, s), slp, d, p), e, w) for s in (False, True)], 0); g = lambda a, b: n["one"](dict(A=a, B=b), n["STD"])["g"].mean(); v0, g0 = f(a0, b0), g(a0, b0); say(f"STW1 A2, the light's own error. Halos of light on the mended list, group O: {v0[0]:+.4f}, {v0[1]:+.4f}; PLG1's third line with the same halos {g0:+.4f}, stored {PJ['three']['L3']:+.4f}")
    for t_, a, b in (("slope of halo mass +0.1 about 10.4", a0, b0 + .1), ("slope of halo mass +0.1 about 10.7", a0 - .03, b0 + .1), ("all halos +0.1 dex", a0 + .1, b0)): v = f(a, b) - v0; say(f"   {t_:38s}: line against line {v[0]:+.4f}, {v[1]:+.4f}; PLG1's third line {g(a, b) - g0:+.4f}")
    T.save("a2_light")
LA = np.array([-10.9, -10.5, -10.2, -9.9, -9.6, -9.2])
def misses(e, slp, d, lwt):
    """log width seen less built for the law with each a0 of LA (m/s^2, turned into LWT1's (km/s)^2 per kpc); lwt = LWT1's way with errors of the masses undone, else the masses as listed"""
    p = L.pick(d, e["mb"], e["x"], K=3); return np.stack([L10(e["W"]) - L.logw(e, 10 ** la * L.A0["canonical"] / 9.3603e-11, slp, d, p, **({} if lwt else dict(e=0., shrink=False))) for la in LA], 1)
def a0of(Y, w): m = np.array([A.middle(y, w) for y in Y.T]); return float(np.interp(0., -m, LA))
def owna0(Y, la): z = np.array([np.interp(0., -y, LA) if y[0] > 0 > y[-1] else (LA[-1] if y[-1] >= 0 else LA[0]) for y in Y]); return np.clip(z - la, -1.5, 1.5)
def same(need=15.):
    """after the reading, no vote: STW1's discs with a curve and a FASHI line, their a0 by the curve (C), by the line and the old width rule (W), by the line built (L); and the mended discs of LWT1's table, all at tilts from 45 up on one scale of distance (67.4), by the rule and by lines built, as look-alikes and by distance"""
    at = dict(np.load(os.path.join(L.EX, "car1", "atlas.npz"))); d = L.donors("SPARC"); s = 74 / T.H0; l = 2 * math.log10(s)
    t = L.table(); f = A.catalogue().reindex(t["n"]); t["C"] = f.completeness.values.astype(float); t["ms"] = t["ms"] + A.shift(f.v_opt.values.astype(float) / A.KM, t["gr"], "radio") + l; t["mg"] = t["mg"] + l; t["Rd"] = t["Rd"] * s; t["D"] = t["D"] * s; t["m0"] = t["ms"]; t["mb"], t["x"] = L.xof(t["ms"], t["mg"]); t = dress(L.cut(t, (t["comp"] == 0) & (t["inc"] >= 45) & (t["ms"] >= 9.3) & (t["ms"] < 11.3) & (t["D"] >= 30)), need); slp = L.density(t); k = t["safe"] & (t["snr"] >= need); u = L.cut(t, k); w = u["wt"]; g = np.random.default_rng(11)
    Q = [q for q in A.curves(True) if q["tel"] == "F" and np.isfinite(at["a50"][q["k"]]) and at["a50"][q["k"]] > 0]; R = [(q, T.curve_way(q), T.width_way(q)) for q in Q]; R = [r for r in R if r[1] is not None]; col = lambda i, j: np.array([r[i][j] for r in R]); ms, hi, D = col(2, 3), col(2, 4), np.array([r[0]["D"] for r in R]); i = np.array([r[0]["k"] for r in R])
    e = dict(ms=ms, mg=hi + L.HE, eg=np.full(len(R), .05), Rd=L.KD * at["a50"][i] * D * 1e3 / 206265, sersic=np.nan_to_num(at["n"][i], nan=1.4), inc=np.array([r[0]["tilt"] for r in R]), W=np.array([r[0]["W50"] for r in R])); e["mb"], e["x"] = L.xof(e["ms"], e["mg"])
    rule = lambda ms, hi, W, inc, x: math.log10(150.) + T.NUM["width_fashi"]["p0"] + T.NUM["width_fashi"]["p1"] * L10(W / (2 * np.sin(np.radians(inc))) / 150.) + T.NUM["lean"] * x
    ru = T.ringof(u["mg"] - L.HE - l) * s; ou = T.G * (1.12 * 10 ** u["ms"] + 1.28 * 10 ** u["mg"]) / ru; _, xu = T.B.mbx(u["ms"], u["mg"] - L.HE); lv = rule(u["ms"], None, u["W"], u["inc"], xu); V = dict(ms=u["ms"], hi=u["mg"] - L.HE, D=u["D"], lv=lv, r=ru, own=ou, wt=w)
    N = [T.near(V, a, b, n=60) for a, b in zip(ms, hi)]; ok = [j for j, n in enumerate(N) if n is not None]; N = np.array([N[j] for j in ok]); say(f"STW1 A2, after the reading, no vote. {len(ok)} discs with a curve and a FASHI line, {len(w)} mended discs of LWT1's table (signal to noise {need:.0f} up, tilt 45 up); one scale of distance; a0 in 1e-10, steps in dex")
    y1, g1 = 2 * col(1, 2) - L10(col(1, 0)), col(1, 1) / col(1, 0); y2, g2 = 2 * col(2, 2) - L10(col(2, 0)), col(2, 1) / col(2, 0); yn, gn = A.pulls(V); lu = A.level(yn, gn, w); one = np.ones(len(R))
    for lab, lwt in (("masses as listed", False), ("LWT1's way, errors of masses undone", True)):
        Yq, Yu = misses(e, slp, d, lwt), misses(u, slp, d, lwt); la = a0of(Yu, w)
        def num(j): j = np.asarray(j); q = np.array(ok)[j]; n = N[j].ravel(); return np.array([T.a0(y1[q], g1[q]), T.a0(y2[q], g2[q]), a0of(Yq[q], one[q]), A.level(yn[n], gn[n], w[n]), a0of(Yu[n], w[n])])
        v = num(np.arange(len(ok))); b = np.array([num(g.integers(0, len(ok), len(ok))) for _ in range(200)]); c = lambda i, j: f"{v[i] - v[j]:+.3f} +- {np.std(b[:, i] - b[:, j], ddof=1):.3f}"
        say(f"\n{lab}\n   the same discs: curve {10 ** (v[0] + 10):.3f}, line by the rule {10 ** (v[1] + 10):.3f}, line built {10 ** (v[2] + 10):.3f}; look-alikes among the mended ones: rule {10 ** (v[3] + 10):.3f}, lines built {10 ** (v[4] + 10):.3f}"); say(f"   by the rule: whole {c(0, 3)} = reading {c(0, 1)} and discs {c(1, 3)}"); say(f"   lines built: whole {c(0, 4)} = reading {c(0, 2)} and discs {c(2, 4)}")
        r = owna0(Yu, la); X = [u["ms"], u["mg"], L10(u["D"] / 100)]; M = np.stack([np.ones(len(w))] + [x - np.median(x) for x in X], 1)
        def fit(i, r):
            h = np.ones(len(i))
            for _ in range(25): t_ = h * w[i]; p = np.linalg.lstsq(M[i] * np.sqrt(t_)[:, None], r[i] * np.sqrt(t_), rcond=None)[0]; h = 1 / np.maximum(abs(r[i] - M[i] @ p), .03)
            return p[1:]
        al = np.arange(len(w)); p = fit(al, r); se = np.std([fit(g.integers(0, len(w), len(w)), r) for _ in range(60)], 0, ddof=1); say(f"   all {len(w)} mended discs: a0 by the rule {10 ** (lu + 10):.3f}, lines built {10 ** (la + 10):.3f}; slope of log a0, lines built, on star mass {p[0]:+.3f} +- {se[0]:.3f}, hydrogen {p[1]:+.3f} +- {se[1]:.3f}, distance {p[2]:+.3f} +- {se[2]:.3f}"); q = A.slopes(V, np.ones(len(w), bool), w, X, g, 60); say(f"      by the rule: star mass {q[2][0]:+.3f}, hydrogen {q[2][1]:+.3f}, distance {q[2][2]:+.3f} +- {q[3][2]:.3f}")
        for lo, hi_ in ((30, 60), (60, 90), (90, 130), (130, 180), (180, 400)): k = (u["D"] >= lo) & (u["D"] < hi_); say(f"      {lo:3d} to {hi_:3d} Mpc {k.sum():5d} discs: rule {10 ** (A.level(yn[k], gn[k], w[k]) + 10):.3f}, lines built {10 ** (a0of(Yu[k], w[k]) + 10):.3f}")
    T.save("a2_same" + ("" if need == 15 else f"_{need:.0f}"))
if __name__ == "__main__": c = sys.argv[1]; same(*[float(x) for x in sys.argv[2:3]]) if c == "same" else light() if c == "light" else check() if c == "check" else mock(float(sys.argv[2]), int(sys.argv[3])) if c == "mock" else read(sys.argv[2], sys.argv[3])
