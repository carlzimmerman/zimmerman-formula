"""CNL1 blind, step 5: the sky. Reads companions' speeds by rung. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle. Information only.
python3 -W ignore -B blind_sky.py main|rows|gas -> blind_sky_<mode>.out/.json. 'gas' = grade again from blind_sky_main.json with the gas in gas_input.json, no speeds read."""
from blind_lib import *; from blind_words import *
BACK = {"wing": (1500., 3000.), "near": (1000., 1500.), "far": (4500., 7500.)}
CFG = json.load(open(os.path.join(HERE, "choice.json")))        # the estimator chosen on the simulation: back, k
def sky(): return dict(np.load(os.path.join(TMP, "pairs.npz")))
def make(Z, cl, arm, host=None, back=None, k=None, win=WIN, once=False):
    back, k = back or CFG["back"], k or CFG["k"]; p = "f_" if arm == "fresh" else "c_"; i, R, v, rg = Z[p + "i"], Z[p + "R"], Z[p + "v"], Z[p + "rg"]; av = np.abs(v); hs = (Z["cl"] == cl) & (True if host is None else host); ok = hs[i] & ((rg > 0) | Z["far"][i]); lo, hi = BACK[back]
    zl, zh = (.0125, .1748) if arm == "fresh" else (.0015, .2095); z = Z["h_z"]; vp, vm = C * (zh - z) / (1 + z), C * (z - zl) / (1 + z); cov = np.clip(vp, lo, hi) - lo + np.clip(vm, lo, hi) - lo; a = ok & (av < win); b = ok & (av > lo) & (av < hi); u = np.unique(i[ok]); new = np.full(int(Z["nh"]), -1); new[u] = np.arange(len(u)); m = Z["h_lm"]
    hw = 1 / np.maximum(np.bincount(new[i[(a | b) & (R < 300)]], minlength=len(u)), 1) if once else None
    P = Pairs(len(u), new[i[a]], R[a], v[a], m[i[a]], rg[a], new[i[b]], R[b], 1 / cov[i[b]], m[i[b]], rg[b], k=k, win=win, hw=hw); P.ids = u; return P
def stars(Z, cl, arm, host=None):
    """companions' stars per rung in host star masses, background off, over 0.804; mean over hosts (fresh) or over the pairs' hosts (catalogue); and the mean star mass"""
    i, R, v = Z["c_i"], Z["c_R"], Z["c_v"]; av = np.abs(v); n = int(Z["nh"]); m = 10 ** (Z["c_lm"] - Z["h_lm"][i]); s = (np.bincount(i[(R < 300) & (av < 1000)], m[(R < 300) & (av < 1000)], n) - np.bincount(i[(R < 300) & (av > 1500) & (av < 3000)], m[(R < 300) & (av > 1500) & (av < 3000)], n) * 2 / 3) / .804; hs = (Z["cl"] == cl) & (True if host is None else host); M = 10 ** Z["h_lm"]
    if arm == "fresh": r = rung(Z["N"]); g = hs & ((r > 0) | Z["far"]); wt = [(g & (r == q)).astype(float) for q in range(NR)]
    else: q_ = (R < 300) & (av < 1500) & hs[i] & ((Z["c_rg"] > 0) | Z["far"][i]); wt = [np.bincount(i[q_ & (Z["c_rg"] == q)], minlength=n).astype(float) for q in range(NR)]
    return [float((w * s).sum() / max(w.sum(), 1)) for w in wt], [float((w * M).sum() / max(w.sum(), 1)) for w in wt]
def pick(r, f): return np.array([a[0] if a else np.nan for a in r["need"][f]]), np.array([a[1] if a else np.nan for a in r["need"][f]])
def grade(res, gas, Q=None, drop=0):
    """res[cl] = dict(need, stars, mass) for one arm; words per footing"""
    out = {}
    for f in FT:
        X = {}
        for cl in (2, 1):
            if cl not in res: continue
            r = res[cl]; n, e = pick(r, f); few = np.array(r["n"]) < max(drop, 10); n = np.where(few, np.nan, n); H, G_ = holds(r["stars"], WSTAR[f, cl], gas["best"][str(cl)], gas["upper"][str(cl)]); X[cl] = dict(n=n, e=e, H=H, G=G_, ra=np.array(SIM[r["arm"], cl][f]), ha=np.array(SIM[r["arm"], cl]["halos_" + f]), m=np.array(r["mass"]))
        o = {}
        for cl, x in X.items(): o[f"word1_{cl}"], o[f"grades_{cl}"] = word1(x["n"], x["e"], x["ra"], x["H"], x["G"]); 
        cl0 = 2 if 2 in X else 1; x = X[cl0]; o["word2"], o["chi"] = word2(x["n"], x["e"], x["ra"], x["H"], x["ha"]); o["word2_both"], o["chi_both"] = word2(x["n"], x["e"], x["ra"], x["H"], x["ha"], True)
        if len(X) == 2:
            lx = np.concatenate([np.log(X[c]["H"] * X[c]["m"]) for c in (2, 1)]); ly = np.concatenate([np.log(X[c]["n"] * X[c]["m"]) for c in (2, 1)]); er = np.concatenate([X[c]["e"] for c in (2, 1)]); lr = np.concatenate([np.log(X[c]["ra"]) for c in (2, 1)]); o["raw3"] = word3(lx, ly, er); o["cor3"] = word3(lx, ly - lr, er); o["word3"] = (o["raw3"] if CFG["slope"] == "raw" else o["cor3"])[0]
        o["H"] = {c: X[c]["H"].tolist() for c in X}; o["G"] = {c: X[c]["G"].tolist() for c in X}; out[f] = o
    return out
def simtab():
    """planted ratios and simulated ladders by arm and class, for the chosen estimator"""
    T = {}; tag = f"{CFG['back']}|{float(CFG['k'])}|1500"
    for cl in (1, 2):
        W = json.load(open(os.path.join(HERE, f"blind_worlds_{cl}_chosen.json")))
        for arm in ("fresh", "catalogue"): w = W[f"{arm}|{tag}"]; T[arm, cl] = {**{f: w[f]["ratio"] for f in FT}, **{"halos_" + f: [a[0] for a in w["halos"]["need"][f]] for f in FT}, "halos_sd": [a[0] for a in w["halos"]["sd"]]}
    return T
SIM = simtab()
def fm(x, d=2): return " ".join(f"{a:7.{d}f}" if a is not None and np.isfinite(a) else "      -" for a in x)
def show(Q, arm, res, W):
    for cl in res:
        r = res[cl]; Q(f"\n-- {arm}, class {cl} (rungs {'  '.join(RUNG)})"); Q("pairs                " + " ".join(f"{a:7d}" for a in r["n"])); Q("width km/s           " + fm([a[0] if a else None for a in r["sd"]], 0)); Q("   error             " + fm([a[1] if a else None for a in r["sd"]], 0)); Q("simulated width      " + fm(SIM[arm, cl]["halos_sd"], 0)); Q("profile rs kpc by group (0-1, 2 to 4, 5+): " + "; ".join(f"{a[0]:.0f} [{a[1]:.0f}, {a[2]:.0f}]" for a in r["rs"].values())); Q("companions' stars    " + fm(r["stars"]))
        for f in FT:
            n, e = pick(r, f); H, G_ = np.array(W[f]["H"][cl]), np.array(W[f]["G"][cl]); ra = np.array(SIM[arm, cl][f]); Q(f" {f}"); Q("  need, raw          " + fm(n)); Q("  error in ln        " + fm(e)); Q("  planted ratio      " + fm(ra)); Q("  need, ratio off    " + fm(n / np.maximum(ra, 1))); Q("  holds H            " + fm(H)); Q("  at most G          " + fm(G_)); Q("  ordinary halos     " + fm(SIM[arm, cl]["halos_" + f])); Q("  need over H        " + fm(n / np.maximum(ra, 1) / H)); Q("  gas needed (best)  " + fm(n / np.maximum(ra, 1) - (H - np.array(GAS["best"][str(cl)])))); Q("  grade              " + "  ".join(W[f][f"grades_{cl}"])); Q(f"  WORD 1 (class {cl}): {W[f][f'word1_{cl}']}")
def words(Q, W, name):
    for f in FT: o = W[f]; c = o["chi"]; Q(f"{name} {f}: WORD 1 {o.get('word1_2', o.get('word1_1'))} | WORD 2 {o['word2']} (chi2 law {c['law']:.1f} p {c['p_law']:.3g} level {c['level_law']:.2f}; halos {c['halos']:.1f} p {c['p_halos']:.3g} level {c['level_halos']:.2f}; with 0.10 on both sides {o['word2_both']} {o['chi_both']['law']:.1f} / {o['chi_both']['halos']:.1f})" + (f" | WORD 3 {o['word3']} (slope raw {o['raw3'][1]:.2f} +- {o['raw3'][2]:.2f} {o['raw3'][0]}; ratio off {o['cor3'][1]:.2f} +- {o['cor3'][2]:.2f} {o['cor3'][0]})" if "raw3" in o else ""))
GAS = json.load(open(os.path.join(HERE, "gas_input.json")))
def one(Z, arm, cl, tabs, nd=300, host=None, rlo=30., rhi=300., rsf=1., rsfix=None, **kw):
    P = make(Z, cl, arm, host=host, **kw); r = measure(P, tabs, nd, rlo=rlo, rhi=rhi, rsf=rsf, rsfix=rsfix); r.pop("D"); r["stars"], r["mass"] = stars(Z, cl, arm, host); r["arm"] = arm; return r
if __name__ == "__main__":
    mode = sys.argv[1]; OUT = []
    def Q(s): print(s, flush=True); OUT.append(s)
    note = "measured gas" if GAS["measured"] else "PLACEHOLDER gas: words 1 and 3 rest on it"
    if mode in ("main", "gas"):
        J = {}
        if mode == "gas": J = json.load(open(os.path.join(HERE, "blind_sky_main.json")))["res"]
        else: Z = sky(); tabs = {f: table(f) for f in FT}; J = {arm: {str(cl): one(Z, arm, cl, tabs) for cl in (2, 1)} for arm in ("fresh", "catalogue")}
        Q(f"CNL1 blind; estimator {CFG}; {note}"); Wd = {}
        for arm in J: res = {int(c): r for c, r in J[arm].items()}; res = {c: {**r, "rs": {int(a): b for a, b in r["rs"].items()}} for c, r in res.items()}; W = grade(res, GAS); Wd[arm] = W; show(Q, arm, res, W); Q(""); words(Q, W, arm)
        if mode == "main": json.dump(dict(res=J, words=Wd), open(os.path.join(HERE, "blind_sky_main.json"), "w"), indent=1, default=float)
    else:
        # rows: each graded with its own planted ratio and simulated ladder (blind_rowsims) where the row changes the estimator, the distances, the speeds or the redshifts
        Z = sky(); tabs = {f: table(f) for f in FT}; red = Z["h_red"].astype(bool); z = Z["h_z"]; de, ra = Z["h_de"], Z["h_ra"]; md = np.median(de[Z["cl"] == 2]); mr = np.median(ra[Z["cl"] == 2]); RS_ = {cl: json.load(open(os.path.join(HERE, f"blind_rowsims_{cl}.json"))) for cl in (1, 2)}; M0 = json.load(open(os.path.join(HERE, "blind_sky_main.json")))["res"]["catalogue"]
        R = {"as it is": {}, "50 to 300 kpc": dict(rlo=50.), "30 to 200 kpc": dict(rhi=200.), "window 1000 km/s": dict(win=1000.), "each host once": dict(once=True), "red hosts": dict(host=red), "blue hosts": dict(host=~red), "redshift below 0.10": dict(host=z < .1), "redshift above 0.10": dict(host=z >= .1), "declination above median": dict(host=de >= md), "declination below median": dict(host=de < md), "right ascension above median": dict(host=ra >= mr), "right ascension below median": dict(host=ra < mr), "background 1000 to 1500, k 2": dict(back="near", k=2.), "background 1500 to 3000, k 1.5": dict(back="wing", k=1.5), "background 1500 to 3000, k 2 (the plan's)": dict(back="wing", k=2.), "background moved by 6000, k 2": dict(back="far", k=2.), "rs x 0.7": dict(rsf=.7), "rs x 1.4": dict(rsf=1.4), "profile of the catalogue arm": None}; J = {}
        for arm in ("fresh", "catalogue"):
            for nm, kw in R.items():
                if kw is None and arm == "catalogue": continue
                for cl in (1, 2):
                    if f"{arm}|{nm}" in RS_[cl]: SIM[arm, cl] = {k: np.array(v, float) for k, v in RS_[cl][f"{arm}|{nm}"].items()}
                    else: SIM[arm, cl] = simtab()[arm, cl]
                res = {cl: one(Z, arm, cl, tabs, 100, **(kw if kw is not None else dict(rsfix=[M0[str(cl)]["rs"][str(g)][0] for g in range(3)]))) for cl in (2, 1)}; W = grade(res, GAS, drop=60); Q(f"\n[{arm}: {nm}] pairs class 2 {res[2]['n']}, class 1 {res[1]['n']}; width class 2 {fm([a[0] if a else None for a in res[2]['sd']], 0)}")
                for f in FT: Q(f"  {f:9s} need, ratio off, class 2 {fm(pick(res[2], f)[0] / np.maximum(SIM[arm, 2][f], 1))} err {fm(pick(res[2], f)[1])} | class 1 {fm(pick(res[1], f)[0] / np.maximum(SIM[arm, 1][f], 1))} | grades {', '.join(W[f]['grades_2'])}; class 1 alone {W[f]['word1_1']}")
                words(Q, W, "  "); J[f"{arm}|{nm}"] = {f: {k: v for k, v in W[f].items() if k.startswith(("word", "grades", "raw3", "cor3"))} for f in FT}
        m = J["fresh|as it is"]; mc = J["catalogue|as it is"]
        for f in FT:
            for w in ("word1_2", "word2", "word3"): Q(f"{f} {w}: {m[f][w]}; other words in rows: " + "; ".join(f"{k} -> {v[f][w]}" for k, v in J.items() if v[f][w] != m[f][w]))
        json.dump(J, open(os.path.join(HERE, "blind_sky_rows.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"blind_sky_{mode}.out"), "w").write("\n".join(OUT) + "\n")
