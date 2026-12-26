"""PLG1, second program, follow-up: b_plg1_follow.py light | curves | climb. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, json, os
import numpy as np
import b_plg1 as P
from scipy.optimize import brentq
OUT = os.path.join(P.HERE, "b_plg1_follow.json"); out = json.load(open(OUT)) if os.path.exists(OUT) else {}; FIRST = json.load(open(os.path.join(P.HERE, "b_plg1.json"))); LINE = FIRST["A"]["line"]; UN = ("UniverseMachine", "Simba", "TNG100", "TNG300"); st = sys.argv[1]
def use(name):
    P.L = np.load(os.path.join(P.HERE, "..", f"plg1_light_{name}.npz")); P.LM = P.L["lm"]; P.fit_line.__defaults__ = (P.LM,); P.KN = P.noise_k()
def show(k, q): print(f"{k:32s} {q['word']:28s} " + " ".join(f"{a}:{b}" for a, b in q["lines"].items()) + f" | a0 {q['a0_light']:.3e} d {q['d']:+.3f} +- {q['e']['L1']:.3f} | climb {q['climb_light']:+.3f} less {q['climb_spin']:+.3f} = {q['dclimb']:+.3f} +- {q['e']['L2']:.3f} | gas {q['gas_slope']:+.4f} +- {q['e_gas_own']:.4f} (with GSH1's {q['e']['L3']:.4f}) | L4 {q['L4']['ratio1']:.3f} {q['L4']['ratio2']:.3f} | line {q['line'][0]:.3f} +- {q['e_line'][0]:.3f}, {q['line'][1]:.3f} +- {q['e_line'][1]:.3f}", flush=True)

if st == "light":
    use("old"); r = P.one(*P.stack(), full=False); a = float(10 ** r["la"].mean()); off = float(np.log10(a / FIRST["A"]["a0_light"])); out["check_old"] = dict(a0=a, off=off, line=[float(v) for v in r["ab"]], ok=abs(off) < .05); print("CHECK old set:", out["check_old"])
    if abs(off) >= .05: json.dump(out, open(OUT, "w"), indent=1); sys.exit("check failed")
    for n in ("both", "new"): use(n); q, _ = P.partA(); out[n] = q; show(n, q); print("   parts of the errors", q["errs"], "bare, squeezed", q["a0_light_bare_squeezed"], "classes", q["class_masses"], "chi2 line, each", q["chi2_line"], q["chi2_each"], "kappa", {f: .5 * q["a0_light"] / v for f, v in P.FOOT.items()})
    use("both"); out["rows_both"] = {}
    for k, c in P.ROWS.items(): q, _ = P.partA(c); out["rows_both"][k] = q; show("both, " + k, q)
    ch = [k for k, q in out["rows_both"].items() if q["word"] != out["both"]["word"]]; out["changed"] = ch; print("WORD with three times the light:", out["both"]["word"], "FRAGILE by" if ch else "", ch)

# ---------- SPARC under the universes' halos
gid = np.unique(P.SP[:, 0], return_inverse=True)[1]; NGAL = gid.max() + 1; sm, sr, sv, so = P.sm, P.sr, P.sv, P.so; first = np.unique(gid, return_index=True)[1]; last = np.r_[first[1:], len(gid)] - 1; gm = np.log10(sv / sr); npt = np.bincount(gid)
lines = dict(light=LINE); 
if "both" in out: lines["light, three times"] = out["both"]["line"]
def sparc_forecasts():
    F = {}
    for n in UN:
        S = P.simset(n); ix = P.nearest(S, sm[first] + .04); V = np.empty(len(sr))
        for g in range(NGAL): k = gid == g; i = ix[g]; b = sr[k][:, None]; V[k] = np.median(P.G * S["share"][i] * S["M"][i] * P.mu(S["c"][i] * b / S["R"][i]) / P.mu(S["c"][i]) / b, 1)
        F[n] = np.log10((so + V) / sr)
    for n, l in lines.items(): h = P.halo_v2(l[0] + l[1] * (sm - 10.4), sr); F[n] = (np.log10((so + h) / sr) + np.log10((so + P.squeeze(h, so)) / sr)) / 2
    return F
LA = np.arange(-12, -8.5, .004)
def sq_table(g, o=None): o = so if o is None else o; return np.array([np.bincount(gid, (g - np.log10(P.law_g(o / sr, 10 ** a / P.SI))) ** 2) for a in LA])   # (a0, galaxy)
def best(T, w): return LA[np.argmin(T @ w)]
if st == "curves":
    F = sparc_forecasts(); T = sq_table(gm); one_ = np.ones(NGAL); la = best(T, one_); law = lambda a: np.log10(P.law_g(so / sr, a / P.SI)); F["law, a0 fitted"] = law(10 ** la); F["law, canonical"] = law(P.FOOT["canonical"]); F["law, alt"] = law(P.FOOT["alt"]); print("points", len(sr), "galaxies", NGAL, "fitted a0", 10 ** la); out["curves"] = {}
    W = np.random.default_rng(11).multinomial(NGAL, np.ones(NGAL) / NGAL, 300); N = W @ npt; q = (T @ W.T); lawfit = np.sqrt(q.min(0) / N); bl = LA[q.argmin(0)]; lawg = np.sqrt(np.array([(T[:, :] / npt)[i] @ w for i, w in zip(q.argmin(0), W)]) / NGAL); print("fitted a0 over the draws: scatter", bl.std())
    for n, f in F.items():
        m = gm - f; s = np.bincount(gid, m * m); r = np.sqrt((W @ s) / N); rg = np.sqrt(W @ (s / npt) / NGAL); d, dg = r - lawfit, rg - lawg; d0 = np.sqrt(np.mean(m ** 2)) - np.sqrt((T @ one_).min() / len(sr))
        o = dict(points=float(np.sqrt(np.mean(m ** 2))), galaxies=float(np.sqrt(np.mean(s / npt))), last=float(np.sqrt(np.mean(m[last] ** 2))), mean=float(m.mean()), mean_gal=float(np.mean(np.bincount(gid, m) / npt)), mean_last=float(m[last].mean()), own_a0=float(10 ** best(sq_table(f), one_)), diff=float(d0), diff_draws=float(d.mean()), diff_scatter=float(d.std()), diff_gal=float(dg.mean()), diff_gal_scatter=float(dg.std()), share_better=float(np.mean(d < 0)))
        for ft in P.FOOT: sf = np.bincount(gid, (gm - law(P.FOOT[ft])) ** 2); z = r - np.sqrt((W @ sf) / N); o["less_" + ft] = [float(z.mean()), float(z.std())]
        out["curves"][n] = o; print(f"{n:20s} rms points {o['points']:.4f} galaxies {o['galaxies']:.4f} last {o['last']:.4f} | mean {o['mean']:+.4f} gal {o['mean_gal']:+.4f} last {o['mean_last']:+.4f} | own a0 {o['own_a0']:.3e} | less law refitted {o['diff']:+.4f}, draws {o['diff_draws']:+.4f} +- {o['diff_scatter']:.4f} (better in {o['share_better']:.2f}); galaxies alike {o['diff_gal']:+.4f} +- {o['diff_gal_scatter']:.4f} | less canonical {o['less_canonical'][0]:+.4f} +- {o['less_canonical'][1]:.4f}, alt {o['less_alt'][0]:+.4f} +- {o['less_alt'][1]:.4f}")

# ---------- the climb
if st == "climb":
    lms = P.D.lms.values; own = P.own_v2(); mb = P.mb_of(); lo = P.LOW; D2 = {}
    for n in UN: S = P.simset(n); D2[n] = P.full(np.median(P.dark(S, P.nearest(S, P.lmd[lo] + .04)), 1))
    def fores(ow):
        o = {n: [.5 * np.log10(ow + v)] for n, v in D2.items()}
        for n, l in lines.items(): o[n] = P.forecast(lambda m, l=l: l[0] + l[1] * (m - 10.4), ow, 0., "mid")
        return o
    def slope(F, ow, m, kinds=P.KINDS, idx=None):
        """mean climb over the list F; idx: discs drawn again"""
        c = [(P.climb(f, ow, m, kinds)) for f in F]; return float(np.mean([q[0] for q in c])), [float(10 ** v) for v in np.mean([q[1] for q in c], 0)]
    F0 = dict(measured=[P.VOBS], **fores(own)); R = {n: slope(f, own, mb) for n, f in F0.items()}
    # discs drawn again, the same draws for all
    rng = np.random.default_rng(5); IX = [[np.flatnonzero((P.CL == i) & k) for k in P.KINDS] for i in range(6)]; print("discs per class, radio, DESI", [[len(j) for j in i] for i in IX]); B = {n: [] for n in F0}; keep = P.BR
    for _ in range(200):
        dr = [[rng.choice(j, len(j)) for j in i] for i in IX]; xm = [np.mean([np.median(mb[j]) for j in i]) for i in dr]
        for n, f in F0.items():
            y = []
            for i in dr:
                t = 0.
                for g in f:
                    dat = [(g[j], own[j] / keep[j], keep[j]) for j in i]; t += brentq(lambda la: np.mean([np.median(l - .5 * np.log10(P.law_g(a, 10 ** la / P.SI) * b)) for l, a, b in dat]), -14, -7, xtol=1e-3) / len(f)
                y.append(t)
            B[n].append(np.polyfit(xm, y, 1)[0])
    B = {n: np.array(v) for n, v in B.items()}; out["climb"] = {}
    for n in F0: d = B["measured"] - B[n]; out["climb"][n] = dict(slope=R[n][0], scatter=float(B[n].std()), a0=R[n][1], measured_less=float(R["measured"][0] - R[n][0]), less_scatter=float(d.std())); print(f"{n:20s} slope {R[n][0]:+.3f} +- {B[n].std():.3f} | measured less this {R['measured'][0] - R[n][0]:+.3f} +- {d.std():.3f} | a0 by class " + " ".join(f"{v:.2e}" for v in R[n][1]), flush=True)
    V = {}
    for nm, k in (("radio alone", P.KINDS[:1]), ("DESI alone", P.KINDS[1:])): V[nm] = {n: slope(f, own, mb, k)[0] for n, f in F0.items()}
    for nm, a in (("stars +0.1", (.1, None)), ("stars -0.1", (-.1, None)), ("lmd for lms", (0., P.lmd))): ow, m = P.own_v2(*a), P.mb_of(*a); V[nm] = {n: slope(f, ow, m)[0] for n, f in dict(measured=[P.VOBS], **fores(ow)).items()}
    out["climb_variants"] = V
    for k, v in V.items(): print(f"variant {k:14s} " + " ".join(f"{a} {b:+.3f}" for a, b in v.items()), flush=True)
    # own test: true log stars = lms + t (lms - 10.4)
    ts = np.arange(-.5, .51, .1); tab = {n: [] for n in F0}
    for t in ts: q = lms + t * (lms - 10.4); ow, m = P.own_v2(0., q), P.mb_of(0., q); [tab[n].append(slope(f, ow, m)[0]) for n, f in dict(measured=[P.VOBS], **fores(ow)).items()]
    tab = {n: np.array(v) for n, v in tab.items()}; print("tilt t", np.round(ts, 1)); [print(f"  {n:20s}", np.round(v, 3)) for n, v in tab.items()]
    def root(y):
        z = np.flatnonzero(np.sign(y[1:]) != np.sign(y[:-1])); z = sorted((ts[i] - y[i] * .1 / (y[i + 1] - y[i]) for i in z), key=abs); return float(z[0]) if z else None
    out["tilt"] = dict(t=ts.tolist(), table={n: v.tolist() for n, v in tab.items()}, need_fixed={n: root(tab["measured"] - R[n][0]) for n in F0 if n != "measured"}, need_both={n: root(tab["measured"] - tab[n]) for n in F0 if n != "measured"}); print("tilt needed, forecast held", out["tilt"]["need_fixed"]); print("tilt needed, forecast given the same stars", out["tilt"]["need_both"], flush=True)
    # SPARC in three groups
    hi = {}
    for ln in open(os.path.join(P.REPO, "real_research/data/SPARC_Lelli2016c.mrt")).read().split("\n")[98:]:
        t = ln.split()
        if len(t) > 17: l = float(t[7]); hi[round(np.log10(.5 * l * 1e9) - .284, 9)] = np.log10(.5 * l * 1e9 + 1.33e9 * float(t[13]))
    gs = sm[first]; bm = np.array([hi[round(v, 9)] for v in gs]); o = np.argsort(gs); grp = np.empty(NGAL, int); grp[o] = np.arange(NGAL) // (NGAL // 3); FS = dict(measured=gm, **sparc_forecasts()); TT = {n: sq_table(f) for n, f in FS.items()}; dr = [[rng.choice(np.flatnonzero(grp == g), (grp == g).sum()) for g in range(3)] for _ in range(300)]
    def sl(T, sets, div=1.): a = [LA[np.argmin((T[:, j] / (npt[j] if div != 1. else 1.)).sum(1))] for j in sets]; return np.polyfit([np.median(bm[j]) for j in sets], a, 1)[0], a
    base = [np.flatnonzero(grp == g) for g in range(3)]; BS = {n: np.array([sl(T, d)[0] for d in dr]) for n, T in TT.items()}; out["sparc_climb"] = dict(mass=[float(np.median(bm[j])) for j in base], stars=[[float(gs[j].min()), float(gs[j].max())] for j in base]); print("SPARC groups: middle log ordinary mass", out["sparc_climb"]["mass"], "stars", out["sparc_climb"]["stars"], "points", [int(npt[j].sum()) for j in base])
    for n, T in TT.items(): s, a = sl(T, base); sg = sl(T, base, 2.)[0]; d = BS["measured"] - BS[n]; out["sparc_climb"][n] = dict(slope=float(s), scatter=float(BS[n].std()), a0=[float(10 ** v) for v in a], galaxies_alike=float(sg), measured_less=float(sl(TT["measured"], base)[0] - s), less_scatter=float(d.std())); print(f"SPARC {n:20s} slope {s:+.3f} +- {BS[n].std():.3f} (galaxies alike {sg:+.3f}) | measured less this {out['sparc_climb'][n]['measured_less']:+.3f} +- {d.std():.3f} | a0 " + " ".join(f"{10 ** v:.2e}" for v in a))
    # stars heavier and lighter on SPARC, measured: the gas part read again from the files, points matched by radius and speed
    gas = {}
    for ln in open(os.path.join(P.REPO, "real_research/data/SPARC_Lelli2016c.mrt")).read().split("\n")[98:]:
        t = ln.split()
        if len(t) > 17 and t[0] in P.NG: r = np.loadtxt(os.path.join(P.REPO, "real_research/data/sparc_data", t[0] + "_rotmod.dat"), ndmin=2); key = round(np.log10(.5 * float(t[7]) * 1e9) - .284, 9); gas.update({(key, a, round(b * b, 6)): c * abs(c) for a, b, c in r[:, [0, 1, 3]]})
    vg = np.array([gas[(round(a, 9), b, round(c, 6))] for a, b, c in zip(sm, sr, sv)])
    for ds in (.1, -.1): oo = np.maximum(vg + (so - vg) * 10 ** ds, 1e-3 * so); s, a = sl(sq_table(gm, oo), base); out["sparc_climb"][f"measured, stars {ds:+.1f}"] = dict(slope=float(s), a0=[float(10 ** v) for v in a]); print(f"SPARC measured, stars {ds:+.1f}: slope {s:+.3f} a0 " + " ".join(f"{10 ** v:.2e}" for v in a))
json.dump(out, open(OUT, "w"), indent=1)
