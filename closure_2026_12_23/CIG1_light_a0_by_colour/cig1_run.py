"""CIG1, first program. python3 -W ignore -B cig1_run.py checks | standin | final
checks:  section 8 (a), (b), (c), (e) and the forecast of the errors, on the OLD masses; the real light is read for (c) alone, where star masses are fitted at a held a0 -> cig1_checks.out
standin: the whole reading on STAND-IN masses and STAND-IN light (a model put in, on the cross shear as noise); no real light is read -> cig1_standin.out
final:   the reading itself; needs _external_data/cig1/cigale_ours.fits made by cig1_fetch.py -> cig1_final.out, cig1_final.json
Information only: adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import sys, json, re, time; from cig1_lib import *
T0 = time.time(); OUT = []; BAD = []; TAG = ""
def P(s=""): s = TAG + s; print(s, flush=True); OUT.append(s)
def ck(ok, s): P(("PASS " if ok else "FAIL ") + s); BAD.append(s) if not ok else None
def save(name): open(os.path.join(HERE, name), "w").write("\n".join(OUT) + "\n")
SCALE = "x 0.79 to 1.26 for +- 0.1 dex of star mass"
def a0(f): return f"a0 {10 ** f['la']:.2f}e-10 (log error {f['s']:.3f}; {10 ** (f['la'] - f['s']):.2f} to {10 ** (f['la'] + f['s']):.2f}; {SCALE})"
def full(f): return "+".join(f"{v:,}" for v in f["n"].values()) + f" lenses; chi-square {f['x2']:.1f} for {f['nu']}, p {f['p']:.3f}" + ("; DOES NOT FIT" if f["p"] < .01 else "") + (f"; {f['edge']} redraws ran to the end of the a0 grid" if f["edge"] else "")
ALL = {nm: np.ones(sky(nm).n, bool) for nm in SKIES}; QS = (1., 1.4)

# ================================================================= the reading
def rows(M, again):
    """the counted rows: name -> what is changed. M: match() per sky; again: [sky] -> still lone with the new masses"""
    lm0 = {nm: sky(nm).lm for nm in SKIES}; med = {}
    for c in COLS: med[c] = np.nanmedian(np.concatenate([M[nm]["x2"][(sky(nm).red == (c == "red")) & np.isfinite(M[nm]["lm"])] for nm in SKIES]))
    low = {nm: M[nm]["x2"] < np.where(sky(nm).red, med["red"], med["blue"]) for nm in SKIES}; no = lambda *a: [r for r in RINGS if r not in a]
    return {"KiDS alone": dict(skies=("kids",)), "DECADE alone": dict(skies=("new",)), "DECADE's bins 1 and 2 left out": dict(tag={"new": "f"}), "without the innermost ring": dict(rings=no(0)), "without 190 to 300 kpc": dict(rings=no(5, 6)), "extra mass cut at 300 kpc": dict(rcut=300.), "extra mass cut at 2 Mpc": dict(rcut=2000.), "no gas": dict(gas=False), "McGaugh's curve": dict(curve="mcg"),
            "hot gas spread to 100 kpc": dict(spreadgas=True), "CHI2 below the median of its colour": dict(keep=low), "lone again (takes away only)": dict(keep=again), "old mass 10.6 to 11.0": dict(keep={nm: lm0[nm] < 11. for nm in SKIES}), "old mass 11.0 to 11.7": dict(keep={nm: lm0[nm] >= 11. for nm in SKIES})}
def reading(path, light, real):
    """sections 4 to 8 on one file of masses"""
    J = {}; m = match(path, real); c = catalogue(); M = {nm: {k: m[k][sky(nm).k] for k in ("lm", "x2", "ssfr")} for nm in SKIES}; new = {nm: M[nm]["lm"] for nm in SKIES}; lm0 = old(); has = {nm: np.isfinite(new[nm]) for nm in SKIES}; J["match"] = m["count"]
    P("MATCH: " + ", ".join(f"{k.replace('_', ' ')} {v:,}" for k, v in m["count"].items())); share = {}
    for col in COLS:
        g = {nm: sky(nm).red == (col == "red") for nm in SKIES}; share[col] = sum((g[nm] & has[nm]).sum() for nm in SKIES) / sum(g[nm].sum() for nm in SKIES); P(f"   {col}: matched {100 * share[col]:.1f} per cent (" + ", ".join(f"{SKN[nm]} {100 * has[nm][g[nm]].mean():.1f}" for nm in SKIES) + "); of lenses with DESI's own redshift " + ", ".join(f"{SKN[nm]} {100 * has[nm][g[nm] & (sky(nm).fl == 0)].mean():.1f}" for nm in SKIES))
    tm = model(lm0, 1.131, gas=False)
    for col in COLS:
        ok = share[col] >= .85; P(("PASS" if ok else "FAIL") + f" (d) at least 85 per cent of the {col} lenses matched")
        if not ok or not real: g = [{nm: (sky(nm).red == (col == "red")) & (has[nm] == q) for nm in SKIES} for q in (True, False)]; (a, e), (b, f) = amplitude(light, tm, g); P(f"   light of the matched less that of the unmatched {col} lenses, at equal old mass, in units of one common model: {a - b:+.2f} +- {math.hypot(e, f):.2f}")
    e_ = amplitude(Light("cross"), tm, [{nm: has[nm] & (sky(nm).red == (col == "red")) for nm in SKIES} for col in COLS]); P(("PASS" if all(abs(a) < 3 * e for a, e in e_) else "FAIL") + " (b) cross shear of the matched lenses, amplitude: " + ", ".join(f"{col} {a:+.3f} +- {e:.3f}" for col, (a, e) in zip(COLS, e_)))
    P(); P("Q3, new less old star mass (dex, both on H0 70, matter 0.3): median, half the 16 to 84 per cent range"); d = {nm: new[nm] - lm0[nm] for nm in SKIES}
    for col in COLS:
        o = []
        for lab, f in (("all", lambda S: S.kl >= 0), *((f"{W.EB[i]} to {W.EB[i + 1]}", lambda S, i=i: S.kl == i) for i in range(3))): x = np.concatenate([d[nm][has[nm] & f(sky(nm)) & (sky(nm).red == (col == "red"))] for nm in SKIES]); q = np.percentile(x, (16, 50, 84)); o.append(f"{lab} {q[1]:+.3f}, {(q[2] - q[0]) / 2:.3f} ({len(x):,})"); J[f"offset {col} {lab}"] = [q[1], (q[2] - q[0]) / 2, len(x)]
        P(f"   {col}: " + "; ".join(o))
    old_on = {nm: np.where(has[nm], lm0[nm], np.nan) for nm in SKIES}
    def do(mass=new, **kw):
        b = fit(light, mass, "blue", **{k: v for k, v in kw.items() if k != "Q"}); return {Q: ask(b, fit(light, mass, "red", Q=Q, **kw)) for Q in QS}
    main = do(); before = do(old_on); P()
    P("Q1, BLUE: " + a0(main[1.]["b"])); P("   " + full(main[1.]["b"])); w1 = main[1.]["w1"]
    for mk in MARKS: P(f"   {mk}: {w1[mk]}")
    ag = [mk for mk in MARKS if w1[mk] == "AGREES"]
    if len(ag) > 1: P("   the light does not choose between " + " and ".join(ag))
    for Q in QS: q = main[Q]; P(f"Q2, RED with star masses times {Q}: {a0(q['r'])}"); P("   " + full(q["r"])); P(f"   red less blue, log a0: {q['D']:+.3f} +- {q['sD']:.3f}: {q['w2']}")
    P("Q3, log a0 on the new masses less that on the old, same lenses, same redraws: " + "; ".join(f"{lab} {x:+.3f} +- {e:.3f}" for lab, (x, e) in (("blue", spread(main[1.]["b"]["A"] - before[1.]["b"]["A"], 2)), *((f"red (x{Q})", spread(main[Q]["r"]["A"] - before[Q]["r"]["A"], 2)) for Q in QS))))
    P("   on the old masses: blue " + a0(before[1.]["b"]) + "; " + "; ".join(f"red (x{Q}) {a0(before[Q]['r'])}, red less blue {before[Q]['D']:+.3f} +- {before[Q]['sD']:.3f}" for Q in QS))
    slim = lambda f: {k: f[k] for k in ("la", "stat", "s", "x2", "nu", "p", "n", "edge")}; J["main"] = {str(Q): dict(blue=slim(main[Q]["b"]), red=slim(main[Q]["r"]), D=main[Q]["D"], sD=main[Q]["sD"], w1=main[Q]["w1"], w2=main[Q]["w2"]) for Q in QS}; J["old"] = {str(Q): dict(blue=slim(before[Q]["b"]), red=slim(before[Q]["r"]), D=before[Q]["D"], sD=before[Q]["sD"]) for Q in QS}
    P(); P("ROWS (counted). Blue against canonical / alt / SPARC; red less blue for red star masses x 1.0 and x 1.4. NO POWER: error above 0.12 dex, cannot make a word fragile"); again, off = alone_again(m["lm"]); P(f"lone rule again: medians given to galaxies without a new mass, blue {off['blue']:+.3f}, red {off['red']:+.3f} dex; still lone " + ", ".join(f"{SKN[nm]} {again[nm].sum():,} of {len(again[nm]):,}" for nm in SKIES))
    ch = {**{("1", mk): [] for mk in MARKS}, **{("2", Q): [] for Q in QS}}; J["rows"] = {}
    def show(lab, r):
        b = r[1.]["b"]; np1 = b["s"] > LINE; o = f"{lab:36s} blue {10 ** b['la']:6.2f} (log error {b['s']:.3f}) " + ("NO POWER" if np1 else " / ".join(r[1.]["w1"].values()))
        for Q in QS: q = r[Q]; o += f" | red x{Q} {10 ** q['r']['la']:6.2f}, less blue {q['D']:+.3f} +- {q['sD']:.3f} " + ("NO POWER" if q["sD"] > LINE else q["w2"])
        P(o); J["rows"][lab] = {str(Q): dict(blue=slim(r[Q]["b"]), red=slim(r[Q]["r"]), D=r[Q]["D"], sD=r[Q]["sD"], w1=r[Q]["w1"], w2=r[Q]["w2"]) for Q in QS}; return np1
    for lab, kw in rows(M, again).items():
        r = do(**kw); np1 = show(lab, r)
        for mk in MARKS: ch["1", mk] += [lab] if not np1 and r[1.]["w1"][mk] != w1[mk] else []
        for Q in QS: ch["2", Q] += [lab] if r[Q]["sD"] <= LINE and r[Q]["w2"] != main[Q]["w2"] else []
    P("reported, not counted:"); show("x 1.4 after the hot gas (A1, 1)", do(late=True)); kp = {nm: np.isfinite(M[nm]["ssfr"]) for nm in SKIES}; show("red and blue by the new star formation", do(keep=kp, red={nm: M[nm]["ssfr"] < -11 for nm in SKIES}))
    P(); P("WORDS OF THIS PROGRAM (they stand only where the blind second program gives the same)")
    for (q, k), v in ch.items(): w = w1[k] if q == "1" else main[k]["w2"]; P(f"   {'Q1, blue against ' + k if q == '1' else f'Q2, red star masses x {k}'}: {w}" + (f", FRAGILE ({', '.join(v)})" if v else "")); J[f"word {q} {k}"] = [w, v]
    P("   Q1 cannot rule out that the a0 of blue lies 0.3 dex below a mark (check (e)); the shape test does not see wrong masses and is no support for a set of masses."); P(); shuffled(light, new, main, "(e) the new masses"); return J, main, before, m
def shuffled(light, mass, main, lab, n=5):
    """section 8 (e): masses handed out at random, within each sky, over all its matched lenses"""
    o = {c: [] for c in COLS}
    for t in range(n):
        g = np.random.default_rng(700 + t); z = {}
        for nm in SKIES: z[nm] = mass[nm].copy(); k = np.flatnonzero(np.isfinite(z[nm])); z[nm][k] = z[nm][g.permutation(k)]
        for c in COLS: f = fit(light, z, c, once=True); o[c].append((f["la"] - main[1.]["b" if c == "blue" else "r"]["la"], f["x2"] - main[1.]["b" if c == "blue" else "r"]["x2"]))
    r = {c: np.mean(o[c], 0) for c in COLS}; ok = all(abs(v[0]) > .01 or v[1] > 1 for v in r.values()); (ck if not TAG else lambda k, s: P(("PASS " if k else "FAIL ") + s))(ok, f"{lab} handed out at random among the lenses, mean of {n} draws: " + "; ".join(f"{c} log a0 moves {v[0]:+.3f}, chi-square {v[1]:+.1f}" for c, v in r.items()) + " (asked: chi-square up by more than 1, or a0 moved by more than 0.01)"); return r

# ================================================================= the checks on the old masses
def by_law(lm, a, gas, Q):
    """the model's light by WFI7's own law() on a fine table of masses: a second way to the same numbers"""
    W.A0K["_"] = a * 1e-10 * 3.0857e19 / 1e6; g = np.arange(10.4, 12.8, .02); t = np.log(np.array([W.ring(np.r_[W.law(10 ** x, "_", W.RM[:2 * NR]), np.zeros(2 * (W.NR - NR))])[:NR] for x in g])); o = {}
    for nm in SKIES:
        S = sky(nm); M = 10 ** (lm[nm] + np.where(S.red, math.log10(Q), 0.)); X = .75 - 38.2 * (M / 1.5e24) ** .22; b = np.log10(M + (np.where(S.red, M * 10 ** -5.414 * M ** .47, M * (11550 * M ** -.46 + .07) / X) if gas else 0.)); o[nm] = np.exp(np.column_stack([np.interp(b, g, t[:, r]) for r in range(NR)]))
    return o
def checks():
    P("CIG1 checks on the OLD star masses. No a0 is read from the real light here; the real light enters in (c) alone."); lm = old()
    for nm in SKIES: S = sky(nm); P(f"{SKN[nm]}: {S.n:,} lenses, red {S.red.sum():,}, blue {(~S.red).sum():,}; redshift not DESI's own (no CIGALE mass can be expected) {(S.fl != 0).sum():,}")
    w = []
    for gas, Q in ((True, 1.), (True, 1.4), (False, 1.)):
        L = Light("made", by_law(lm, 1.131, gas, Q), noise=False)
        for sk in (SKIES, ("kids",), ("new",)): w += [(fit(L, lm, c, skies=sk, gas=gas, Q=Q, once=True)["la"] - math.log10(1.131), f"{c}{'' if gas else ', no gas'}{', x1.4' if Q > 1 else ''}, {'both' if len(sk) > 1 else SKN[sk[0]]}") for c in COLS if c == "red" or Q == 1.]
    k = max(w, key=lambda x: abs(x[0])); ck(abs(k[0]) < .01, f"(a) light of a0 1.131 put in, made with WFI7's own law(): comes back within {abs(k[0]):.5f} dex in {len(w)} fits (worst: {k[1]}); asked 0.01")
    t = model(lm, 1.131, gas=False); e = amplitude(Light("cross"), t, [{nm: sky(nm).red == (c == "red") for nm in SKIES} for c in COLS]); ck(all(abs(a) < 3 * s for a, s in e), "(b) cross shear in place of the light, amplitude against the model (old masses, no gas, a0 1.131): " + ", ".join(f"{c} {a:+.3f} +- {s:.3f} ({a / s:+.1f} errors)" for c, (a, s) in zip(COLS, e)))
    # (c)
    R7, R21 = (os.path.join(TOP, "closure_2026_12_22", *p) for p in (("WFI7_equal_mass_by_light", "wfi7_kids_real.out"), ("WFI21_decade_light_own_distances", "wfi21_real.out"))); V = open(os.path.join(TOP, "closure_2026_12_22", "WFI21_decade_light_own_distances", "wfi21_rival.out")).read(); real = Light("real"); ok, own = [], []; B = json.load(open(os.path.join(HERE, "cig1_stored.json")))
    P("(c) the number the old star masses must be multiplied by, no gas, a0 held; beside it what WFI7 (KiDS) and WFI21 (DECADE, joined) stored")
    for ft in W.FT:
        la = math.log10(W.A0[ft] / 1e-10)
        for lab, sk in (("kids", ("kids",)), ("new", ("new",)), ("joined", SKIES)):
            sec = V.split(f"== {lab}:")[1].split("==")[0]; r, b = map(float, re.search(rf"\[{ft}\].*one N per colour, red ([\d.]+) blue ([\d.]+)", sec).groups()); o = f"   [{ft}] {'joined' if lab == 'joined' else SKN[lab]}: "
            for c, st in (("red", r), ("blue", b)): f = fit(real, lm, c, skies=sk, gas=False, fixed=la); q = (f["la"] - math.log10(st)) / f["stat"]; z = B[f"{lab} {ft}"][c]; assert abs(z[0] - st) < .006; ok += [abs(q) < 2] if lab == "joined" else []; own += [z[1] <= 10 ** f["la"] <= z[2]] if lab == "joined" else []; o += f"{c} {10 ** f['la']:.2f} [{10 ** (f['la'] - f['stat']):.2f}, {10 ** (f['la'] + f['stat']):.2f}] stored {st:.2f} [{z[1]:.2f}, {z[2]:.2f}] ({q:+.1f} of our errors), chi-square {f['x2']:.1f} for {f['nu']}; "
            P(o[:-2])
    far = []
    for ft in W.FT:
        la = math.log10(W.A0[ft] / 1e-10)
        for nm, p in (("kids", R7), ("new", R21)):
            ln = next(x for x in open(p) if x.startswith(f"[{ft}] star masses the law must be fed")); o = f"   [{ft}] {SKN[nm]} by class: "
            for c in ("red", "blue"):
                for i, cl in enumerate(("light", "middle", "heavy")): st, lo, hi = map(float, re.search(rf"{c} {cl} ([\d.]+) \[([\d.]+), ([\d.]+)\]", ln).groups()); f = fit(real, lm, c, skies=(nm,), gas=False, fixed=la, keep={nm: sky(nm).kl == i}, once=True); n = 10 ** f["la"]; far.append(lo - .05 <= n <= hi + .05); o += f"{c} {cl} {n:.1f} stored {st:.1f} [{lo:.1f}, {hi:.1f}]; "
            P(o[:-2])
    ck(all(ok), f"(c) joined, one number per colour: {sum(ok)} of 4 within two of our errors of the stored ones (amendment A1, 9), {sum(own)} of 4 inside the stored fit's own error range (cig1_stored.py); by class {sum(far)} of {len(far)} inside the stored error ranges")
    # (e) and forecast: made-up light with the cross shear as noise
    P("made-up light from here on: model on the old masses with gas, a0 put in, the lenses' own cross shear as noise"); g = np.random.default_rng(20261223); sg = [{nm: g.choice([-1., 1.], sky(nm).n) for nm in SKIES} for _ in range(40)]; F = {}
    for Q in QS:
        L = Light("made", model(lm, 1.131, Q=Q)); b, r = fit(L, lm, "blue"), fit(L, lm, "red", Q=Q); q = F[Q] = ask(b, r); fl = np.array([[fit(Light("made", L.put, sign=s), lm, c, Q=Q if c == "red" else 1., once=True)["la"] for c in COLS] for s in sg]); fl = fl[:, :] - math.log10(1.131)
        P(f"FORECAST, a0 1.131 in both colours, red star masses x {Q}: s blue {b['s']:.3f} (without calibration {b['stat']:.3f}), s red {r['s']:.3f} ({r['stat']:.3f}), s_D {q['sD']:.3f}; 40 draws of the noise with random signs scatter by {fl[:, 0].std():.3f}, {fl[:, 1].std():.3f}, difference {(fl[:, 1] - fl[:, 0]).std():.3f}, mean shifts {fl[:, 0].mean():+.3f}, {fl[:, 1].mean():+.3f}")
    P("forecast error of blue by the a0 it has: " + ", ".join(f"{a:.3f}: {fit(Light('made', model(lm, a)), lm, 'blue')['s']:.3f}" for a in (.6, .936, 1.131, 1.2, 1.8)) + " (a low a0 is read worse: less of the light is then the law's)")
    shuffled(Light("made", model(lm, 1.131), noise=False), lm, {1.: {k: dict(la=math.log10(1.131), x2=0.) for k in "br"}}, "(e) no noise: the old masses"); s = F[1.]["b"]["s"]; got = []
    for up in (.3, -.3):
        for mk, a in MARKS.items(): L = Light("made", model(lm, a * 10 ** up)); f = fit(L, lm, "blue"); ws = [word1(fit(Light("made", L.put, sign=x), lm, "blue", once=True)["la"], f["s"])[mk] for x in sg]; bare = fit(Light("made", L.put, noise=False), lm, "blue", once=True)["la"]; w0 = word1(bare, f["s"])[mk]; got.append(w0 == "OFF"); P(f"   a0 of blue put in {up:+.1f} dex from {mk}: noise off, error {f['s']:.3f}: {w0}; this noise: {word1(f['la'], f['s'])[mk]}; 40 noises: OFF {np.mean([x == 'OFF' for x in ws]):.2f}, BETWEEN {np.mean([x == 'BETWEEN' for x in ws]):.2f}, AGREES {np.mean([x == 'AGREES' for x in ws]):.2f}, CANNOT TELL {np.mean([x == 'CANNOT TELL' for x in ws]):.2f}")
    ck(all(got), f"(e) a0 put in 0.3 dex off is called OFF by the frozen lines with the forecast error, in {sum(got)} of {len(got)} cases")
    a = {nm: W.lone(catalogue(), sky(nm).k) for nm in SKIES}; ck(all(v.all() for v in a.values()), "the lone rule run again with the OLD masses keeps " + ", ".join(f"{a[nm].sum():,} of {len(a[nm]):,} ({SKN[nm]})" for nm in SKIES))
    P(f"{'ALL PASS' if not BAD else str(len(BAD)) + ' FAIL'}"); P(f"{time.time() - T0:.0f} s"); save("cig1_checks.out")

# ================================================================= stand-in masses
OFF, SCAT, SEED, TRUE = dict(blue=-.12, red=.06), .10, 20261223, dict(blue=1.20, red=1.20)
def make_standin(p):
    """a made-up file as cig1_fetch.py would write it: old mass + offset by colour + scatter, with every fault the matching must catch"""
    c = catalogue(); g = np.random.default_rng(SEED); n = len(c["id"]); red = c["q"] == 1; t = c["lm"] + np.where(red, OFF["red"], OFF["blue"]) + g.normal(0, SCAT, n); u = np.flatnonzero((c["fl"] == 0) & (g.random(n) > .05) & np.isfinite(t)); f = np.dtype([("TARGETID", "i8"), ("SURVEY", "S7"), ("PROGRAM", "S6")] + [(k, "f8") for k in ("Z", "CHI2", "LOGM", "LOGM_ERR", "LOGSFR", "LOGSFR_ERR", "FLAG_MASSPDF", "FLAG_SFRPDF")]); a = np.zeros(len(u), f)
    a["TARGETID"], a["SURVEY"], a["PROGRAM"], a["Z"], a["CHI2"], a["LOGM"] = c["id"][u], b"main", b"bright", c["z"][u], g.lognormal(0, .6, len(u)), (t - shift(c["z"]))[u]; a["LOGSFR"] = a["LOGM"] + np.where(red[u], -11.8, -10.2) + g.normal(0, .5, len(u)); a["FLAG_MASSPDF"] = a["FLAG_SFRPDF"] = np.exp(g.normal(0, .2, len(u))); bad = g.random(len(u)); a["Z"][bad < .01] += .01; a["LOGM"][(bad > .01) & (bad < .02)] = np.nan; a["FLAG_MASSPDF"][(bad > .02) & (bad < .03)] = 9.; a["LOGM"][(bad > .03) & (bad < .032)] = 7.; good = (bad > .032) & (a["LOGM"] > 8)                 # the catalogue has some 10,000 dwarfs whose made-up mass lies below the rule's 8
    b = a[good & (g.random(len(u)) < .03)].copy(); b["CHI2"] += .5; b["LOGM"] += 1.; a_ = np.concatenate([b[::2], a, b[1::2]]); h = fits.Header(); h["STANDIN"] = True; h["COMMENT"] = "MADE-UP masses for trying the program; not CIGALE"; fits.BinTableHDU(a_, h).writeto(p, overwrite=True); w = np.full(n, np.nan); w[u[good]] = t[u[good]]; return w, t, len(b)
def standin():
    global TAG
    TAG = "STAND-IN  "; p = os.path.join(BIG, "standin.fits"); os.makedirs(BIG, exist_ok=True); w, t, nb = make_standin(p); P("STAND-IN masses AND STAND-IN light: nothing below is a result. Masses: old mass " + ", ".join(f"{k} {v:+.2f}" for k, v in OFF.items()) + f" dex, scatter {SCAT} dex, seed {SEED}; {nb:,} galaxies twice, 1 per cent each with a wrong redshift, no mass, a bad flag, 5 per cent missing."); P(f"Light: the model on these masses with a0 {TRUE['blue']}e-10 for both colours (red star masses x 1.0), the lenses' own cross shear as noise.")
    lm = {nm: t[sky(nm).k] for nm in SKIES}; put = model(lm, TRUE); L = Light("made", put); T1 = time.time(); J, main, before, m = reading(p, L, False); dur = time.time() - T1; P(); P("does the program give back what was put in?"); x = m["lm"]; ck(np.array_equal(np.isfinite(x), np.isfinite(w)) and np.nanmax(np.abs(x - w)) < 1e-9 and m["count"]["second_rows_dropped"] == nb, f"matching: exactly the {np.isfinite(w).sum():,} good galaxies, each with its own mass; {nb:,} second rows dropped")
    N0 = Light("made", put, noise=False); q = {c: fit(N0, {nm: x[sky(nm).k] for nm in SKIES}, c, once=True)["la"] - math.log10(TRUE[c]) for c in COLS}; ck(all(abs(v) < .01 for v in q.values()), "without noise a0 comes back: " + ", ".join(f"{c} {v:+.4f} dex" for c, v in q.items()))
    b = main[1.]; ck(all(abs(b[k]["la"] - math.log10(1.2)) < 3 * b[k]["stat"] for k in "br") and abs(b["D"]) < 3 * b["sD"], f"with noise within 3 errors: blue {b['b']['la'] - math.log10(1.2):+.3f} +- {b['b']['stat']:.3f}, red {b['r']['la'] - math.log10(1.2):+.3f} +- {b['r']['stat']:.3f}, red less blue {b['D']:+.3f} +- {b['sD']:.3f}")
    ck(all(abs(J[f"offset {c} all"][0] - OFF[c]) < .005 and abs(J[f"offset {c} all"][1] - SCAT) < .005 for c in COLS), "Q3 gives back offsets and scatter")
    P("ALL PASS" if not BAD else f"{len(BAD)} FAIL"); P(f"the reading took {dur:.0f} s, with loading and making the stand-ins {time.time() - T0:.0f} s"); save("cig1_standin.out")

def final():
    c = open(os.path.join(HERE, "cig1_checks.out")).read()
    if not all(f"PASS ({x})" in c for x in "abc"): sys.exit("a check (a), (b) or (c) has not passed: NOT EVALUABLE until understood in the open")
    if not os.path.exists(REAL): sys.exit("no CIGALE masses on disk; cig1_fetch.py brings them, after Carl's yes")
    if os.path.exists(os.path.join(HERE, "cig1_final.out")): sys.exit("cig1_final.out is already there")
    P("CIG1, first program: a0 from the light of lone galaxies, by colour, on DESI's CIGALE star masses. Criteria frozen in d57fa8ca7c."); J = reading(REAL, Light("real"), True)[0]; P("CIG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); P(f"{time.time() - T0:.0f} s"); save("cig1_final.out"); json.dump(J, open(os.path.join(HERE, "cig1_final.json"), "w"), indent=1, default=float)
if __name__ == "__main__": {"checks": checks, "standin": standin, "final": final}[sys.argv[1]]()
