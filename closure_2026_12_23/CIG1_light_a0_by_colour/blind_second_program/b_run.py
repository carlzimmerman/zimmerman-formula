"""CIG1 blind second program, part 5: the reading.
  python3 -W ignore -B b_run.py standin
      makes STAND-IN star masses and STAND-IN light (model light on top of the real cross shear) and runs everything on them -> b_run_STANDIN.out, .json
  python3 -W ignore -B b_run.py final <path to cigale_rows.npz>
      the real light on the real CIGALE masses -> b_run_final.out, .json. Refuses a stand-in file and a file whose masses are the old ones.
Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
from b_light import *
import sys, json, time
from scipy.stats import chi2 as CH2
SCAL, SMAX = .026, .12
COL = {"blue": False, "red": True}; Q14 = np.log10(1.4)


def q1word(la, s):
    o = {}
    for m, v in MARKS.items(): d = abs(la - np.log10(v)); o[m] = "CANNOT TELL" if s > SMAX else "AGREES" if d <= 2 * s else "OFF" if d > 3 * s else "BETWEEN"
    return o
def q2word(D, s): return "ONE a0 FOR BOTH" if abs(D) <= 2 * s and s <= SMAX else "RED NEEDS MORE" if D > 3 * s else "RED NEEDS LESS" if D < -3 * s else "CANNOT TELL"


def make_standin(cat, path):
    """STAND-IN masses for every galaxy of the group catalogue with a redshift of its own from DESI"""
    seed, off, sc = 20261223, {False: -.12, True: .05}, {False: .15, True: .08}; g = np.random.default_rng(seed); k = np.flatnonzero(cat.fl == 0); k = k[g.random(len(k)) > .03]; tw = g.random(len(k)) < .02; k = np.r_[k, k[tw]]; r = cat.red[k]; n = len(k)
    lm = cat.lm[k] - wmap7_shift(cat.z[k]) + np.where(r, off[True], off[False]) + np.where(r, sc[True], sc[False]) * g.standard_normal(n); lm[g.random(n) < .003] = np.nan; z = cat.z[k] + np.where(g.random(n) < .002, .01, 1e-5 * g.standard_normal(n)); ss = np.where(r, -11.8, -10.4) + .4 * g.standard_normal(n)
    np.savez(path, STANDIN=np.array(True), TARGETID=cat.tid[k], SURVEY=np.full(n, "main"), PROGRAM=np.full(n, "bright"), Z=z, CHI2=np.exp(.6 * g.standard_normal(n)), LOGM=lm, LOGM_ERR=np.full(n, .1), LOGSFR=lm + ss, LOGSFR_ERR=np.full(n, .2), FLAG_MASSPDF=np.exp(.45 * g.standard_normal(n)), FLAG_SFRPDF=np.exp(.45 * g.standard_normal(n)))
    return f"seed {seed}; offset blue {off[False]:+.2f}, red {off[True]:+.2f} dex; scatter blue {sc[False]:.2f}, red {sc[True]:.2f} dex; 3 per cent without a mass, 2 per cent twice, 0.3 per cent not finite, 0.2 per cent at another redshift, the catalogue's flags log-normal with width 0.45"


def main(mode, path):
    T0 = time.time(); OUT = []; J = {}; tag = "STANDIN" if mode == "standin" else "final"; mark = "STAND-IN " if mode == "standin" else ""

    def P(s=""): s = (mark + s) if s else s; print(s, flush=True); OUT.append(s)
    cat = Cat()
    if mode == "standin": path = os.path.join(EXT, "cig1_blind", "STANDIN_cigale_rows.npz"); P("NOTHING BELOW IS A RESULT. Star masses are made up: " + make_standin(cat, path))
    new, c2, ssfr, rep, standin = match(cat, path); light = "standin" if mode == "standin" else "real"; full = np.isfinite(new)
    assert standin == (mode == "standin"), "a stand-in file may only be read in stand-in mode, a real one only in final mode"
    dlm = new - cat.lm; assert np.nanstd(dlm[cat.fl == 0]) > .02, "these masses are the old ones: refused"
    P(f"CIGALE rows {rep['rows']:,}; TARGETID in the group catalogue {rep['hit']:,}; redshift within 0.001 {rep['z']:,}; mass finite and above 8 {rep['mass']:,}; flag within 1/5 to 5 {rep['flag']:,}; one row each {rep['one']:,} ({rep['twice']:,} second rows dropped by CHI2). Were the smaller CHI2 taken before the cuts, {rep['lost_other_order']:,} fewer")
    SK = {"kids": Sky("kids"), "new": Sky("new")}; FAR = Sky("new", "far"); ALLS = [SK["kids"], SK["new"], FAR]
    for s in ALLS: assert np.abs(cat.z[s.k] - s.z).max() < 1e-9 and (cat.red[s.k] == s.red).all(); s.new, s.c2, s.ss = new[s.k], c2[s.k], ssfr[s.k]; s.ok = np.isfinite(s.new)

    P(); P("(d) share of the lenses with a CIGALE mass"); J["matched"] = {}; low = []
    for col, q in COL.items():
        a = [(s.ok[s.red == q]).mean() for s in ALLS[:2]]; n = [int((s.red == q).sum()) for s in ALLS[:2]]; m = np.dot(a, n) / sum(n); J["matched"][col] = m; P(f"{col}: KiDS {a[0]:.3f} of {n[0]:,}, DECADE {a[1]:.3f} of {n[1]:,}; together {m:.3f} -> {'PASS' if m >= .85 else 'FAIL'}"); low += [col] if m < .85 else []

    if mode == "standin":
        truth = {"blue": np.log10(1.131e-10), "red": np.log10(1.131e-10) + .35}
        for s in ALLS:
            y = np.zeros((s.n, NR)); lm = np.where(s.ok, s.new, s.lm)
            for col, q in COL.items(): i = s.red == q; y[i] = recipe(col).at(lm[i], truth[col])
            s.plant(y)
        P(); P(f"light is made up: the model on the stand-in masses with a0 {10 ** truth['blue'] * 1e10:.3f} for blue and {10 ** truth['red'] * 1e10:.3f} for red (Q 1.0), put on the REAL cross shear as noise. The real tangential shear is not used")
    for col in low:
        r = recipe(col); f = lambda lm: r.at(lm, np.log10(1.131e-10)); a, b = (amplitude([(s, k, s.lm[k]) for s in ALLS[:2] for k in [np.flatnonzero((s.red == COL[col]) & (s.ok == m))]], f, light) for m in (True, False)); P(f"{col}: light of matched over unmatched lenses, each against the same model on the old masses: {a[0] / b[0]:.2f}; difference {(a[0] - b[0]) / np.hypot(err(a), err(b)):+.1f} errors")

    def fits(skies=("kids", "new"), cut=lambda s: s.ok, mass=lambda s: s.new, rings=slice(0, NR), rcut=1000., curve="simple", gas="point", red=lambda s: s.red, q14=True):
        o = {}
        for col, q in COL.items():
            sk = [SK.get(n, FAR) for n in skies]; p = [(s, k, mass(s)[k]) for s in sk for k in [np.flatnonzero(cut(s) & (red(s) == q))]]; r = recipe(col, rcut, curve, gas); o[col] = Fit(p, r.node, r.LA, light, rings=rings, seed=1 + q); o[col].n = sum(len(k) for _, k, _ in p)
            if q and q14: o["red14"] = Fit([(s, k, l + Q14) for s, k, l in p], r.node, r.LA, light, rings=rings, seed=1 + q); o["red14"].n = o[col].n
        return o
    def grade(f):
        b = f["blue"]; s = float(np.hypot(b.e, SCAL)); g = dict(a0={c: 10 ** (x.val + 10) for c, x in f.items()}, s={c: float(np.hypot(x.e, SCAL)) for c, x in f.items()}, chi2={c: (x.chi2, x.dof, float(CH2.sf(x.chi2, x.dof))) for c, x in f.items()}, n={c: x.n for c, x in f.items()}, edge={c: x.edge for c, x in f.items()}, fisher={c: x.fisher for c, x in f.items()}); bad = {c: g["chi2"][c][2] < .01 for c in f}
        g["Q1"] = {m: "DOES NOT FIT" if bad["blue"] else w for m, w in q1word(b.val, s).items()}; g["Q2"], g["D"] = {}, {}
        for c in ("red", "red14"):
            if c in f: D = f[c].p - b.p; e = err(D); g["D"][c] = (float(D[0]), e); g["Q2"][c] = "DOES NOT FIT" if bad["blue"] or bad[c] else q2word(D[0], e)
        return g
    def line(lab, g): P(f"{lab:48s} blue {g['n']['blue']:6,d}: a0 {g['a0']['blue']:6.2f}, s {g['s']['blue']:.3f}, " + " / ".join(g["Q1"].values()) + "".join(f" | {'Q 1.0' if c == 'red' else 'Q 1.4'}: red a0 {g['a0'][c]:6.2f}, D {d[0]:+.3f} +- {d[1]:.3f}, {g['Q2'][c]}" for c, d in g["D"].items()))

    F0 = fits(); M = J["main"] = grade(F0); P(); P("MAIN READING. a0 in 1e-10 m/s^2; every a0 is x 0.79 to 1.26 for +- 0.1 dex of star mass")
    for c, lab in (("blue", "blue"), ("red", "red, star masses as catalogued (Q 1.0)"), ("red14", "red, star masses times 1.4 (Q 1.4)")):
        x = F0[c]; h = M["chi2"][c]; P(f"{lab}: {M['n'][c]:,} lenses; a0 {M['a0'][c]:.3f} (x 0.79 to 1.26 for +- 0.1 dex of star mass); s {M['s'][c]:.3f} dex (own {x.e:.3f}, calibration {SCAL}; from the ring errors alone {x.fisher:.3f}); shape chi-square {h[0]:.1f} for {h[1]}, chance {h[2]:.3f}{' -> DOES NOT FIT' if h[2] < .01 else ''}" + (f"; {x.edge:.3f} of the redraws at the end of the a0 table" if x.edge else ""))
        for t, u in (("light", x.Y[0]), ("model", x.T), ("+-", np.sqrt(x.v))): P(f"    {t:5s} KiDS " + " ".join(f"{v:6.1f}" for v in u[:NR]) + "   DECADE " + " ".join(f"{v:6.1f}" for v in u[NR:]))
    ag = [m for m, w in M["Q1"].items() if w == "AGREES"]; P("Q1, blue: " + "; ".join(f"{m} {MARKS[m] * 1e10:.3f}: {w}" for m, w in M["Q1"].items()) + ("; the light does not choose between " + " and ".join(ag) if len(ag) > 1 else ""))
    for c, lab in (("red", "Q 1.0"), ("red14", "Q 1.4")): P(f"Q2, {lab}: D {M['D'][c][0]:+.3f} +- {M['D'][c][1]:.3f} dex (red over blue x {10 ** M['D'][c][0]:.2f}): {M['Q2'][c]}")

    P(); P("Q3. what the masses do (numbers, no word)"); O = fits(mass=lambda s: s.lm, q14=True); J["Q3"] = {}
    for c in ("blue", "red", "red14"): d = F0[c].p - O[c].p; J["Q3"][c] = (float(d[0]), err(d)); P(f"{c}: log a0 moves by {d[0]:+.3f} +- {err(d):.3f} dex from the old masses to CIGALE, same lenses")
    for col, q in COL.items():
        v = np.concatenate([(s.new - s.lm)[s.ok & (s.red == q)] for s in ALLS[:2]]); k = np.concatenate([s.kl[s.ok & (s.red == q)] for s in ALLS[:2]]); sc = lambda x: (np.percentile(x, 84) - np.percentile(x, 16)) / 2; P(f"{col}: CIGALE less old, median {np.median(v):+.3f}, scatter {sc(v):.3f} dex (half of the middle 68 per cent), {len(v):,} lenses; by class of old mass 10.6 / 10.9 / 11.2 / 11.7: " + "; ".join(f"{np.median(v[k == i]):+.3f}, {sc(v[k == i]):.3f}" for i in range(3)))

    # the lone rule run again: stored lenses only
    mo = {q: float(np.median(dlm[full & (cat.fl == 0) & (cat.red == q)])) for q in (False, True)}; fill = np.where(full, new, cat.lm + np.where(cat.red, mo[True], mo[False])); P(); P(f"lone rule: galaxies without a CIGALE mass get the old one plus {mo[False]:+.3f} (blue), {mo[True]:+.3f} (red)")
    for s in ALLS[:2]: o_, n_ = lone(cat, s.k, cat.lm), lone(cat, s.k, fill); s.lone = n_; P(f"{s.nm}: my own lone rule on the old masses keeps {o_.sum():,} of {s.n:,} stored lenses (must be all); on CIGALE masses {n_.sum():,}")
    FAR.lone = SK["new"].lone; med = {q: np.median(np.concatenate([s.c2[s.ok & (s.red == q)] for s in ALLS[:2]])) for q in (False, True)}; no = lambda *a: np.array([i for i in range(NR) if i not in a])
    R = [("KiDS alone", dict(skies=("kids",))), ("DECADE alone", dict(skies=("new",))), ("DECADE's bins 1 and 2 left out", dict(skies=("kids", "far"))), ("without the innermost ring", dict(rings=no(0))), ("without 190 to 300 kpc", dict(rings=no(5, 6))), ("extra mass cut at 300 kpc", dict(rcut=300.)), ("extra mass cut at 2 Mpc", dict(rcut=2000.)), ("no gas", dict(gas="none")), ("McGaugh's curve", dict(curve="mcgaugh")), ("hot gas spread to 100 kpc", dict(gas="spread")),
         ("CHI2 below the median of the colour", dict(cut=lambda s: s.ok & (s.c2 < np.where(s.red, med[True], med[False])))), ("lone rule with CIGALE masses", dict(cut=lambda s: s.ok & s.lone)), ("old mass 10.6 to 11.0", dict(cut=lambda s: s.ok & (s.lm < 11))), ("old mass 11.0 to 11.7", dict(cut=lambda s: s.ok & (s.lm >= 11)))]
    P(); P("ROWS (counted). Q1 words in the order canonical / alt / SPARC"); line("MAIN", M); J["rows"] = {}; ch = {m: [] for m in MARKS}; ch.update(red=[], red14=[]); npw = {"Q1": [], "red": [], "red14": []}
    for lab, kw in R:
        g = J["rows"][lab] = grade(fits(**kw)); line(lab, g)
        if g["s"]["blue"] > SMAX: npw["Q1"].append(lab)
        else: [ch[m].append(lab) for m in MARKS if g["Q1"][m] != M["Q1"][m]]
        for c in ("red", "red14"):
            if g["D"][c][1] > SMAX: npw[c].append(lab)
            elif g["Q2"][c] != M["Q2"][c]: ch[c].append(lab)
    P(); J["fragile"], J["nopower"] = ch, npw
    for k in ch: lab = f"Q1 {k}: {M['Q1'][k]}" if k in MARKS else f"Q2 {'Q 1.0' if k == 'red' else 'Q 1.4'}: {M['Q2'][k]}"; P(f"WORD {lab}{', FRAGILE (' + '; '.join(ch[k]) + ')' if ch[k] else ', no row with power changes it'}; NO POWER: {'; '.join(npw['Q1' if k in MARKS else k]) or 'none'}")
    P(); P("reported, not counted"); r_ = J["rows"]["red and blue by CIGALE's star formation"] = grade(fits(cut=lambda s: s.ok & np.isfinite(s.ss), red=lambda s: s.ss < -11)); line("red and blue by CIGALE's star formation", r_)
    a, b = [np.concatenate(x) for x in zip(*[((s.ss < -11)[s.ok & np.isfinite(s.ss)], s.red[s.ok & np.isfinite(s.ss)]) for s in ALLS[:2]])]; P(f"    of the red by label {np.mean(a[b]):.3f} are red by star formation, of the blue {np.mean(a[~b]):.3f}")
    # Q 1.4 read the other way: the hot gas from the star mass as catalogued
    x = recipe("red"); LM = Recipe.LM; M_ = 10 ** LM; T = np.log(np.stack([ring_excess(1.4 * M_ + hot_gas(M_), 0 * M_, np.full(len(LM), 10 ** l * A0U), 1000.) for l in Recipe.LA])); cs = [CubicSpline(LM, t, axis=0) for t in T]; f = Fit([(s, k, s.new[k]) for s in ALLS[:2] for k in [np.flatnonzero(s.ok & s.red)]], lambda lm, i: np.exp(cs[i](lm)), Recipe.LA, light, seed=2); D = f.p - F0["blue"].p; J["Q14_gas_as_catalogued"] = (float(D[0]), err(D)); P(f"Q 1.4 with the hot gas worked out from the star mass as catalogued: red a0 {10 ** (f.val + 10):.2f}, D {D[0]:+.3f} +- {err(D):.3f} (main way {M['D']['red14'][0]:+.3f})")
    # (e) on this run
    g = np.random.default_rng(8); P(); P("(e) masses handed out at random among the lenses")
    for how in ("within each colour and sky", "colours mixed"):
        o = {c: [] for c in COL}
        for _ in range(6):
            mix = {}
            for s in ALLS[:2]:
                m = s.new.copy()
                for q in ((s.ok & s.red, s.ok & ~s.red) if how[0] == "w" else (s.ok,)): i = np.flatnonzero(q); m[i] = s.new[g.permutation(i)]
                mix[s.nm] = m
            u = fits(mass=lambda s: mix[s.nm], q14=False); [o[c].append((u[c].val, u[c].chi2)) for c in COL]
        for c in COL: v = np.array(o[c]); P(f"{how}, {c}: log a0 moves {v[:, 0].mean() - F0[c].val:+.4f} (scatter {v[:, 0].std():.4f}), shape chi-square {F0[c].chi2:.2f} -> {v[:, 1].mean():.2f}")
    P(); P(f"time {time.time() - T0:.0f} s"); P("CIG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); J["STANDIN"] = mode == "standin"
    open(os.path.join(HERE, f"b_run_{tag}.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE, f"b_run_{tag}.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in ("standin", "final") or (sys.argv[1] == "final" and len(sys.argv) != 3): sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
