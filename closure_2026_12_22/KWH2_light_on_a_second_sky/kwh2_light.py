"""KWH2 step 2: the light round lone galaxies on two skies against the whole halo of the clock that is soft where it is held. FROZEN_CRITERIA.md sections 4 to 6.
  python3 -W ignore -B kwh2_light.py path | checks | power | mutate | joint | real      (each stops unless path and checks have passed; mutate must exit 1; joint: AMENDMENT_A1.md, item 3)
  SEED=1 python3 -W ignore -B kwh2_light.py mocks, then mocksum: after the fact, no vote. Many skies with a known halo planted on both, noise drawn from the errors: how often would a true clock look as bad as the real light does?
Halos, models, fit and rows are KWH1's and CLF5's, imported unchanged; new are DECADE's lenses and sums (kwh2_sky.py) and the fit of both skies at once: the same star mass factor N and charge X in each mass bin and the same A.
path, checks, power, mutate and joint never use DECADE's tangential sums of a lone lens. Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled. Cold dark energy, never a particle."""
import os, sys, json, math; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); UP_ = os.path.dirname(ME); MODE, sys.argv = sys.argv[1], ["x"]; sys.path.insert(0, UP_ + "/KWH1_whole_halo_of_the_soft_clock")
from kwh1_light import *; from scipy.linalg import block_diag; from scipy.stats import norm, chi2 as X2
MY = os.path.join(EXT, "kwh2"); OUT = []; NBAD = 0; MUP = (3.5, 5., 6.3, 7., 8., 10.); MUA = (2., *MUP, 16.); THP = (.5, .8, .95); SETS = [(m, t) for m in MUA for t in THP]; PAGE = [(m, t) for m in MUP for t in THP]; KW1 = UP_ + "/KWH1_whole_halo_of_the_soft_clock"; CR = UP_ + "/CLR1_closing_rule"
def say(s=""): print(s, flush=True); OUT.append(s)
def test(ok, s):
    global NBAD; NBAD += not ok; say(("PASS " if ok else "FAIL ") + s)
def nsig(c, k): p = X2.logsf(c, k) - math.log(2); return max(0., float(norm.isf(math.exp(p)))) if p > -600 else math.sqrt(-2 * p)
class Second(Data):
    """DECADE's lenses and sums in CLF5's format; the calibration is already in the sums"""
    def __init__(s): z = np.load(MY + "/lenses.npz"); s.c = {k: z[k] for k in z.files}; q = np.load(MY + "/sums.npz"); s.q = {k: q[k] for k in q.files}; s.GR = np.array([0., .5]); s.cal = {k[1:]: np.ones(2) for k in s.q if k[0] == "O"}; s.NP = int(s.q["pt"].max()) + 1
def rows(c1, c2):
    """name -> (what KiDS gets, what DECADE gets)"""
    a, b = ROWS(c1), ROWS(c2); o = {k: (a[k], b[k]) for k in a}; o["DECADE: extra sources left in"] = ({}, dict(src="left")); o["DECADE: two far distance bins only"] = ({}, dict(src="far")); return o
F5.ONE_ = One(); CO = CP["CO"]; D1 = Data(); D2 = None if MODE == "path" else Second(); _m = {}
def bins(D, o, comp=0): return [D.bin(b, comp, o.get("sel"), o.get("src", "0.2"), o.get("scat", .15)) for b in range(NB)]
def mods(D, o, sets=SETS):
    """models of one sky for one choice of lenses, sources and scatter"""
    k = (id(D), id(o.get("sel")), o.get("src", "0.2"), o.get("scat", .15))
    if k not in _m: h = [x["h"] for x in bins(D, o, 1)]; _m[k] = {**{(f, m, t): [wmodel(f, m, t, h[b]) for b in range(NB)] for f in FT for m, t in sets}, "ORD": [model("ORD", None, None, h[b]) for b in range(NB)]}
    return _m[k]
def one(B, o, y=None): r = o.get("r", V); return Fit([x["y"] for x in B] if y is None else y, [inv(x["C"], x["n"], r) for x in B], r, CO[o.get("co", 0)], o.get("sA", .15))
def both(B1, B2, o, y=None):
    r = o.get("r", V); K = CO[o.get("co", 0)]; return Fit([np.r_[a["y"], b["y"]] for a, b in zip(B1, B2)], [block_diag(inv(a["C"], a["n"], r), inv(b["C"], b["n"], r)) for a, b in zip(B1, B2)], list(r) + [NR + i for i in r], [np.r_[k, k] for k in K], o.get("sA", .15))
glue = lambda M1, M2, k: [np.concatenate([a, b], 2) for a, b in zip(M1[k], M2[k])]
def score(F, get, ref=PAGE, full=True):
    """per footing: chi-square of ordinary halos and of every setting, S and S with the charge held to 60; reference: ordinary halos or the best of ref"""
    out = {}; od = F(get("ORD"), True)
    for ft in FT:
        q = {}
        for m, t in SETS if full else ref: X = tab(t)[0]; M = get((ft, m, t)); a = F(M, True); F.cols = np.flatnonzero(X <= 60); a6 = F(M); F.cols = None; q[m, t] = dict(chi2=a["chi2"], c60=a6, N=a["N"], X=[float(X[j]) for j in a["X"]], j=a["X"], A=a["A"], bin=a["bin"])
        best = min(od["chi2"], min(q[k]["chi2"] for k in ref)); b6 = min(od["chi2"], min(q[k]["c60"] for k in ref))
        for v in q.values(): v["S"] = math.sqrt(max(v["chi2"] - best, 0)); v["S60"] = math.sqrt(max(v["c60"] - b6, 0))
        out[ft] = dict(ORD=od, W=q)
    return out
def planted(D, B, o, M, fit, key):
    """signal of a fitted model (N, X, A per bin from a fit on KiDS) round DECADE's lenses, plus their cross shear"""
    return [B[b]["y"] + M[key][b][int(np.argmin(abs(NG - fit["N"][b]))), fit["j"][b] if "j" in fit else fit["X"][b]] + fit["A"] * CO[o.get("co", 0)][b] for b in range(NB)]
def need(*f):
    for x in f: assert "ALL PASS" in open(f"{ME}/kwh2_light_{x}.out").read(), x + " has not passed"
if MODE == "path":
    J = json.load(open(KW1 + "/kwh1_light_real.json"))["rows"]; ref = [(m, t) for m in MU7 for t in THP]; w = 0.
    for nm, o in ROWS(D1.c).items():
        B, M = bins(D1, o), mods(D1, o, ref); z = score(one(B, o), lambda k: M[k], ref, False); d = [abs(z[ft]["W"][m, t]["S"] - J[nm][ft]["W"][f"{m:g}|{t:g}"]["S"]) for ft in FT for m, t in ref]; w = max(w, *d); say(f"  {nm}: largest difference from KWH1's S {max(d):.1e}"); _m.clear()
    test(w < .02, f"(c) KWH1's scores on KiDS come back through this path: {w:.1e}")
if MODE == "checks":
    B = bins(D2, {}, 1); tot = 0
    for b, x in enumerate(B): q = float(x["y"][V] @ inv(x["C"], x["n"], V) @ x["y"][V]); tot += q; say(f"cross shear, bin {BE[b]}-{BE[b + 1]} ({x['N']:,} lenses): chi-square {q:.1f} for {NV}, p {X2.sf(q, NV):.2f}; error by ring " + " ".join(f"{e:.1f}" for e in np.sqrt(np.diag(x["C"]))) + " Msun/pc^2")
    test(X2.sf(tot, 4 * NV) > .01, f"(d) cross shear, all bins: chi-square {tot:.1f} for {4 * NV}, p {X2.sf(tot, 4 * NV):.2f}")
    M = [model("ORD", None, None, x["h"]) for x in B]; tm = [M[b][13, int(np.argmin(abs(YF - OWN[b] / 10 ** (BE[b] / 2 + BE[b + 1] / 2))))] for b in range(NB)]; Rn = bins(D2, {}, "random"); a = e = q = 0
    for b, x in enumerate(Rn): W = inv(x["C"], x["n"], V); a += tm[b][V] @ W @ x["y"][V]; e += tm[b][V] @ W @ tm[b][V]; q += x["y"][V] @ W @ x["y"][V]
    test(abs(a / e) * e ** .5 < 2.5, f"(d) random points in place of lenses: {a / e:+.4f} +- {e ** -.5:.4f} of an ordinary halo's signal ({a / e ** .5:+.1f} errors); chi-square {q:.1f} for {4 * NV}, p {X2.sf(q, 4 * NV):.2f}"); w = []
    for b in range(NB): x = D2.bin(b, "plant", scat=0); t = model("ONE", "canonical", 2.6, x["h"])[:, IX]; k = math.log10(1.3 / .7) / DN; i = int(k); t = (1 - k + i) * t[i] + (k - i) * t[i + 1]; r = x["y"] / t; w.append(r); say(f"plant, bin {BE[b]}-{BE[b + 1]}: back over model by ring " + " ".join(f"{v:.3f}" for v in r))
    w = np.array(w); test(np.abs(w[:, V] - 1).max() < .03, f"(d) planted source by source: every voting ring within 3 per cent (largest {np.abs(w[:, V] - 1).max():.3f}), mean {w[:, V].mean():.4f}")
    for b in range(NB): k = D2.c["b"] == b; c = D2.q["O0.2"][k][:, 3].sum(0) / (D2.q["R0.2"][:, k][:, :, 3].sum((0, 1)) / float(D2.q["NRAN"])); say(f"counts of sources round lenses over random points, bin {BE[b]}-{BE[b + 1]} (the repair takes the extra ones out of the signal): " + " ".join(f"{v:.2f}" for v in c))
if MODE in ("power", "mutate"):
    need("path", "checks"); M1 = mods(D1, {}, [(6.3, .5)]); F1 = one(bins(D1, {}), {}); od = F1(M1["ORD"], True); say(f"KiDS, main row, ordinary halos: chi-square {od['chi2']:.1f} (KWH1: 48.7), N {np.round(od['N'], 2).tolist()}, halo {[f'{YF[j]:.0f}' for j in od['X']]} star masses, A {od['A']:.2f}"); best = {ft: F1(M1[ft, 6.3, .5], True) for ft in FT}; _m.clear(); t = {"ordinary halos": {ft: {} for ft in FT}, "KWH1's best halo at 6.3 per Mpc, theta 0.5": {ft: {} for ft in FT}}
    for nm, (o1, o) in rows(D1.c, D2.c).items():
        B, M = bins(D2, o, 1), mods(D2, o, PAGE)
        for lab in t:
            for ft in FT:
                if lab[0] == "K" and MODE == "power": continue
                y = planted(D2, B, o, M, od, "ORD") if lab[0] == "o" else planted(D2, B, o, M, best[ft], (ft, 6.3, .5)); t[lab][ft][nm] = {f"{m:g}|{h:g}": v["S"] for (m, h), v in score(one(B, o, y), lambda k: M[k], PAGE, False)[ft]["W"].items()}
        if nm not in ("main", "A 1 +- 0.3", "without rings inside 84 kpc"): _m.clear()
    for lab in t:
        for ft in FT:
            if not t[lab][ft]: continue
            s = lambda k: (t[lab][ft]["main"][k], min(v[k] for v in t[lab][ft].values())); say(f"DECADE's lenses, planted {lab}, {ft}: S, main row (weakest row), by 3.5 5 6.3 7 8 10 per Mpc: " + "; ".join(f"theta {h:g} " + " ".join("%.1f (%.1f)" % s(f"{m:g}|{h:g}") for m in MUP) for h in THP))
    for ft in FT:
        a = min(v["6.3|0.5"] for v in t["ordinary halos"][ft].values())
        if MODE == "power": test(a >= 2, f"(e) power, {ft}: S at theta 0.5, 6.3 per Mpc, weakest row, {a:.2f}, main row {t['ordinary halos'][ft]['main']['6.3|0.5']:.2f}; line 2")
        else: v = min(q["6.3|0.5"] for q in t["KWH1's best halo at 6.3 per Mpc, theta 0.5"][ft].values()); test(word(v) != word(a) and v < a, f"(f) sabotage, {ft}: the clock's own halo in place of the light reads {v:.2f} {word(v)}; ordinary halos {a:.2f} {word(a)}")
    json.dump(t, open(f"{ME}/kwh2_light_{MODE}.json", "w"), indent=0)
if MODE == "joint":
    need("path", "checks"); assert os.path.exists(ME + "/AMENDMENT_A1.md"); M1 = mods(D1, {}, [(6.3, .5)]); F1 = one(bins(D1, {}), {}); od = F1(M1["ORD"], True); best = {ft: F1(M1[ft, 6.3, .5], True) for ft in FT}; _m.clear(); t = {"ordinary halos": {ft: {} for ft in FT}, "KWH1's best halo at 6.3 per Mpc, theta 0.5": {ft: {} for ft in FT}}
    for nm, (o1, o2) in rows(D1.c, D2.c).items():
        B1, B2, M1, M2 = bins(D1, o1, 1), bins(D2, o2, 1), mods(D1, o1, PAGE), mods(D2, o2, PAGE); o = {**o1, **{k: v for k, v in o2.items() if k in ("r", "sA", "co")}}
        for lab in t:
            for ft in FT:
                a = (od, "ORD") if lab[0] == "o" else (best[ft], (ft, 6.3, .5)); y1, y2 = planted(D1, B1, o1, M1, *a), planted(D2, B2, o2, M2, *a); t[lab][ft][nm] = {f"{m:g}|{h:g}": v["S"] for (m, h), v in score(both([dict(x, y=y) for x, y in zip(B1, y1)], [dict(x, y=y) for x, y in zip(B2, y2)], o), lambda k: glue(M1, M2, k), PAGE, False)[ft]["W"].items()}
        if nm not in ("main", "A 1 +- 0.3", "without rings inside 84 kpc"): _m.clear()
    for lab in t:
        for ft in FT:
            s = lambda k: (t[lab][ft]["main"][k], *min((v[k], n) for n, v in t[lab][ft].items())); say(f"both skies at once, planted {lab}, {ft}: S_J, main row (weakest row), by 3.5 5 6.3 7 8 10 per Mpc: " + "; ".join(f"theta {h:g} " + " ".join("%.1f (%.1f)" % s(f"{m:g}|{h:g}")[:2] for m in MUP) for h in THP)); say(f"    weakest rows at theta 0.5: " + "; ".join(f"{m:g}: {s(f'{m:g}|0.5')[2]}" for m in MUP))
    json.dump(t, open(ME + "/kwh2_light_joint.json", "w"), indent=0)
if MODE == "mocks":
    sd = int(os.environ["SEED"]); rng = np.random.default_rng([2026, sd]); ND = int(os.environ.get("DRAWS", "70")); RWS = ("main", "without rings beyond 400 kpc"); RS = {k: v for k, v in rows(D1.c, D2.c).items() if k in RWS}; B0 = [bins(D, {}, 1) for D in (D1, D2)]; M0 = [mods(D, {}) for D in (D1, D2)]; get = lambda k: glue(M0[0], M0[1], k); fr = both(bins(D1, {}), bins(D2, {}), {}); TR = {"ordinary halos": fr(get("ORD"), True)}
    for ft in FT:
        for m in (3.5, 5., 6.3, 8.): TR[f"clock {m:g}, {ft}"] = fr(get((ft, m, .5)), True)
    RES = {}
    for lab, f in TR.items():
        key = "ORD" if lab[0] == "o" else (lab.split(", ")[1], float(lab.split()[1].strip(",")), .5); mu = [[M0[a][key][b][int(np.argmin(abs(NG - f["N"][b]))), f["X"][b]] + f["A"] * CO[0][b] for b in range(NB)] for a in (0, 1)]; fts = FT if lab[0] == "o" else (key[0],); o = np.zeros((ND, len(RWS), len(fts), 1 + len(SETS)))
        for i in range(ND):
            Z = []
            for a in (0, 1):
                z = []
                for b in range(NB): x = B0[a][b]; L_ = np.linalg.cholesky(x["C"]); y = L_ @ rng.standard_normal((NR, x["n"] - 1)); z.append(dict(x, y=mu[a][b] + L_ @ rng.standard_normal(NR), C=y @ y.T / (x["n"] - 1)))
                Z.append(z)
            for r, nm in enumerate(RWS):
                F = both(Z[0], Z[1], RS[nm][0]); c0 = F(get("ORD"))
                for k, ft in enumerate(fts): o[i, r, k] = [c0] + [F(get((ft, m, t))) for m, t in SETS]
        RES[lab] = o; say(f"{lab}: {ND} skies done")
    np.savez(f"{MY}/mocks_{sd}.npz", **{k.replace(" ", "_"): v for k, v in RES.items()}); sys.exit()
if MODE == "mocksum":
    Z = [np.load(f) for f in sorted(__import__("glob").glob(MY + "/mocks_*.npz"))]; R = {k: np.concatenate([z[k] for z in Z]) for k in Z[0].files}; ip = [1 + SETS.index(s) for s in PAGE]; J = json.load(open(ME + "/kwh2_light_real.json")); RWS = ("main", "without rings beyond 400 kpc"); O = {}; T5 = {f"{m:g}": 1 + SETS.index((m, .5)) for m in MUP}
    real = {ft: [min(math.sqrt(max(v["chi2"] - J["ordinary"]["both"], 0)) for v in J["S"]["both"][ft].values()), min(v["weakest"] for v in J["S"]["both"][ft].values())] for ft in FT}; say("least S over the page's 18 settings, both skies at once: " + "; ".join(f"{ft} main row {real[ft][0]:.2f}, weakest row {real[ft][1]:.2f}" for ft in FT))
    for k, o in R.items():
        for a, ft in enumerate(FT if k[0] == "o" else (k.split(",_")[1],)):
            S = np.sqrt(np.maximum(o[:, :, a, ip] - o[:, :, a, :1], 0)).min(2); t = np.sqrt(np.maximum(o[:, :, a, :] - np.minimum(o[:, :, a, :1], o[:, :, a, ip].min(2)[:, :, None]), 0)); w = S.min(1); n = len(w); O[f"{k}|{ft}"] = dict(n=n, main=float(np.median(S[:, 0])), low=float(np.median(w)), above_main=int((S[:, 0] >= real[ft][0]).sum()), above_low=int((w >= real[ft][1]).sum()), three=int((w >= 3).sum()))
            say(f"planted {k.replace('_', ' ')}, graded on {ft}, {n} skies: least S over the settings, middle (16 to 84 per cent) main row {np.median(S[:, 0]):.1f} ({np.quantile(S[:, 0], .16):.1f} to {np.quantile(S[:, 0], .84):.1f}), weaker of the two rows {np.median(w):.1f} ({np.quantile(w, .16):.1f} to {np.quantile(w, .84):.1f}); at least 3 in the weaker row {(w >= 3).sum()}; as bad as the real light: main {(S[:, 0] >= real[ft][0]).sum()}, weaker row {(w >= real[ft][1]).sum()}; S at theta 0.5 by 3.5 5 6.3 7 8 10, main row, middle " + " ".join(f"{np.median(t[:, 0, T5[m]]):.1f}" for m in T5))
    json.dump(O, open(ME + "/kwh2_light_mocksum.json", "w"), indent=0)
if MODE == "real":
    need("path", "checks"); assert os.path.exists(ME + "/kwh2_light_power.out") and os.path.exists(ME + "/kwh2_light_joint.out") and os.path.exists(ME + "/AMENDMENT_A1.md"); say("no word is given: check (e) failed, AMENDMENT_A1.md"); T = {k: {} for k in ("KiDS", "DECADE", "both")}; same = None
    for nm, (o1, o2) in rows(D1.c, D2.c).items():
        B1, B2, M1, M2 = bins(D1, o1), bins(D2, o2), mods(D1, o1), mods(D2, o2); f1, f2, fj = one(B1, o1), one(B2, o2), both(B1, B2, {**o1, **{k: v for k, v in o2.items() if k in ("r", "sA", "co")}}); T["KiDS"][nm], T["DECADE"][nm], T["both"][nm] = score(f1, lambda k: M1[k]), score(f2, lambda k: M2[k]), score(fj, lambda k: glue(M1, M2, k))
        if nm == "main":
            c = [T[k]["main"]["canonical"]["ORD"]["chi2"] for k in T]; d = c[2] - c[0] - c[1]; same = X2.sf(max(d, 0), 9); say(f"do the skies agree? Ordinary halos, main row: chi-square KiDS {c[0]:.1f}, DECADE {c[1]:.1f}, both at once {c[2]:.1f}; difference {d:.1f} for 9, p {same:.3f} -> " + ("SKIES AGREE" if same >= .01 else "[SKIES DISAGREE]")); say("light by ring, Msun/pc^2, KiDS | DECADE")
            for b in range(NB): say(f"  bin {BE[b]}-{BE[b + 1]}: " + " ".join(f"{v:.0f}+-{e:.0f}" for v, e in zip(B1[b]["y"], np.sqrt(np.diag(B1[b]["C"])))) + " | " + " ".join(f"{v:.0f}+-{e:.0f}" for v, e in zip(B2[b]["y"], np.sqrt(np.diag(B2[b]["C"])))))
        for k in T: say(f"{nm}, {k}: chi-square ORDINARY {T[k][nm]['canonical']['ORD']['chi2']:.1f}; " + " | ".join(f"{ft} S " + "; ".join(f"theta {t:g} " + " ".join(f"{T[k][nm][ft]['W'][m, t]['S']:.2f}" for m in MUP) for t in THP) for ft in FT))
        if nm not in ("main", "A 1 +- 0.3", "without rings inside 84 kpc"): _m.clear()
    OWN8 = {k: [r for r in T[k] if k != "KiDS" or not r.startswith("DECADE")] for k in T}; WK = {k: {ft: {s: min((T[k][r][ft]["W"][s]["S"], r) for r in OWN8[k]) for s in PAGE} for ft in FT} for k in T}; W6 = {k: {ft: {s: min(T[k][r][ft]["W"][s]["S60"] for r in OWN8[k]) for s in PAGE} for ft in FT} for k in T}; say()
    for ft in FT:
        for t in THP: say(f"{ft}, theta {t:g}, S at 3.5 5 6.3 7 8 10 per Mpc, weakest row (main row): " + " | ".join(f"{k} " + " ".join(f"{WK[k][ft][m, t][0]:.2f} ({T[k]['main'][ft]['W'][m, t]['S']:.2f})" for m in MUP) for k in T))
        for m in (6.3, 7., 8.): say(f"    {ft} {m:g} per Mpc, theta 0.5, main row: " + "; ".join(f"{k} chi-square {v['chi2']:.1f} by bin {np.round(v['bin'], 1).tolist()}, N {np.round(v['N'], 2).tolist()}, X {np.round(v['X'], 1).tolist()}, A {v['A']:.2f}" for k in T for v in [T[k]["main"][ft]["W"][m, .5]]))
    for k in T: o = T[k]["main"]["canonical"]["ORD"]; say(f"ordinary halos, main row, {k}: chi-square {o['chi2']:.1f} by bin {np.round(o['bin'], 1).tolist()}, N {np.round(o['N'], 2).tolist()}, halo {[f'{YF[j]:.0f}' for j in o['X']]} star masses, A {o['A']:.2f}")
    WA = {k: {ft: {s: min(T[k][r][ft]["W"][s]["S"] for r in OWN8[k]) for s in SETS if s not in PAGE} for ft in FT} for k in T}; [say(f"{ft}, not on the page's list, no word: S at 2 and 16 per Mpc, weakest row (main row), both skies: " + "; ".join(f"theta {t:g} " + " ".join(f"{WA['both'][ft][m, t]:.2f} ({T['both']['main'][ft]['W'][m, t]['S']:.2f})" for m in (2., 16.)) for t in THP)) for ft in FT]
    json.dump(dict(same=float(same), beyond={k: {ft: {f"{m:g}|{t:g}": v for (m, t), v in WA[k][ft].items()} for ft in FT} for k in T}, S={k: {ft: {f"{m:g}|{t:g}": dict(weakest=WK[k][ft][m, t][0], row=WK[k][ft][m, t][1], main=T[k]["main"][ft]["W"][m, t]["S"], x60=W6[k][ft][m, t], left=T[k]["DECADE: extra sources left in"][ft]["W"][m, t]["S"], far=T[k]["DECADE: two far distance bins only"][ft]["W"][m, t]["S"], chi2=T[k]["main"][ft]["W"][m, t]["chi2"]) for m, t in PAGE} for ft in FT} for k in T}, ordinary={k: T[k]["main"]["canonical"]["ORD"]["chi2"] for k in T}), open(ME + "/kwh2_light_real.json", "w"), indent=0)
say("ALL PASS" if not NBAD else f"{NBAD} FAIL"); say("KWH2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(f"{ME}/kwh2_light_{MODE}.out", "w").write("\n".join(OUT) + "\n"); sys.exit(1 if MODE == "mutate" or NBAD else 0)
