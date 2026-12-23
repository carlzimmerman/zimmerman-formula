"""CNL1 blind, step 3: the two simulated worlds read by the blind estimator, before the sky. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled.
python3 -W ignore -B blind_worlds.py <class> [options|chosen] -> blind_worlds_<class>[_options|_chosen].out/.json"""
from blind_lib import *
GAS0 = dict(best=[.5, 1.1, 1.2, 1.5, 2., 2.5], upper=[.9, 1.5, 1.8, 2.3, 3., 4.])      # planted gas, fixed here whatever gas_input.json says later
BACK = {"wing": (1500., 3000.), "near": (1000., 1500.), "far": (4500., 7500.)}
def load(cl): return dict(np.load(os.path.join(TMP, f"sim_{cl}.npz")))
def build(S, arm, v=None, back="wing", rng=None, k=K, win=WIN, hw=None):
    """Pairs of one arm of the simulation; v = speeds to use (else the box's own)"""
    rng = rng or np.random.default_rng(5); i = S["p_i"]; v = S["p_v"] if v is None else v; av = np.abs(v); L = S["h_lim"][i]; N = S["N"]; lm = S["h_lm"]
    cnt = S["p_meas"] & (S["p_lm"] > L) & (S["p_R"] < 300) & (av < 1000)
    if arm == "fresh": a = ((S["p_lm"] <= L) & S["p_meas"]) | ((S["p_lm"] > L) & ~S["p_meas"] & (rng.random(len(i)) < .5)); rg = rung(N[i])
    else: a = S["p_meas"] & (S["p_lm"] > L); rg = rung(np.bincount(i[cnt], minlength=len(N))[i] - cnt)
    a &= (rg > 0) | S["h_far"][i]; lo, hi = BACK[back]; b = a & (av > lo) & (av < hi); a = a & (av < win)
    return Pairs(len(N), i[a], S["p_R"][a], v[a], lm[i[a]], rg[a], i[b], S["p_R"][b], np.full(b.sum(), 1 / (2 * (hi - lo))), lm[i[b]], rg[b], k=k, win=win, hw=hw)
def fit3d(r):
    """rs of the bound companions' true distances, 30 to 500 kpc, greatest likelihood"""
    r = r[(r > 30) & (r < 500)]; gs = np.geomspace(20, 5000, 150); q = np.geomspace(30, 500, 2000); y = [np.log(r * r * nu(r, s)).sum() - len(r) * np.log(np.trapz(q ** 3 * nu(q, s), np.log(q))) for s in gs]; return gs[int(np.argmax(y))]
def held(S, foot, cl):
    """what each host holds in host star masses in the planted world"""
    i = S["p_i"]; b = S["p_bound"] & (S["p_r3"] < 300) & (S["p_lm"] > S["h_lim"][i]); m = np.bincount(i[b], 10 ** (S["p_lm"][b] - S["h_lm"][i[b]]), len(S["N"])); return WSTAR[foot, cl] + .25 + 1.95 * m + np.array(GAS0["best"])[rung(S["N"])]
def plant(S, foot, cl, seed=11):
    rng = np.random.default_rng(seed); i, r = S["p_i"], S["p_r3"]; M = held(S, foot, cl); lM = np.log10(M) + S["h_lm"]; b = S["p_bound"]; gr = GROUP[rung(S["N"])]; v = S["p_v"].copy(); s = np.zeros(len(i)); rs = []
    for g in range(3): a = np.flatnonzero(b & (gr[i] == g)); rs.append(fit3d(r[a])); s[a] = np.concatenate([sigma_r(10 ** lM[i[a[t:t + 20000]]], r[a[t:t + 20000]], rs[-1], foot) for t in range(0, len(a), 20000)])
    a = np.flatnonzero(b); v[a] = rng.standard_normal(len(a)) * s[a]; q = a[(S["p_lm"][a] > S["h_lim"][i[a]]) & (r[a] < 300)]; rec = np.sqrt(np.bincount(i[q], (1.5 * 10 ** (S["p_lm"][q] - lM[i[q]]) * s[q]) ** 2, len(M))); v += (rec * rng.standard_normal(len(M)))[i]; return v, M, rs, rec
def recount(S, v):
    """the count N again with the planted speeds"""
    a = S["p_meas"] & (S["p_lm"] > S["h_lim"][S["p_i"]]) & (S["p_R"] < 300) & (np.abs(v) < 1000); T = dict(S); T["N"] = np.bincount(S["p_i"][a], minlength=len(S["N"])); T["p_v"] = v; return T
def truth(P, M): return [float(M[P.h[(P.rg == q) & (P.R < 300)]].mean()) if ((P.rg == q) & (P.R < 300)).any() else np.nan for q in range(NR)]
def fmt(x): return " ".join(f"{a:7.2f}" if a is not None else "      -" for a in x)
if __name__ == "__main__":
    cl = int(sys.argv[1]); opt = len(sys.argv) > 2 and sys.argv[2] == "options"; OUT = []; RES = {}
    def Q(s): print(s, flush=True); OUT.append(s)
    S = load(cl); tabs = {f: table(f) for f in FT}; Q(f"class {cl}; rungs {' '.join(RUNG)}; {len(S['p_i']):,} pairs in reach" + ("; OPTIONS" if opt else ""))
    sets = [("wing", 2., 1500.)] if not opt else [("near", 2., 1500.), ("near", 1.5, 1500.), ("wing", 1.5, 1500.), ("far", 2., 1500.), ("wing", 3., 1500.)]; nd = 100 if not opt else 20
    if len(sys.argv) > 2 and sys.argv[2] == "chosen": opt = False; c_ = json.load(open(os.path.join(HERE, "choice.json"))); sets = [(c_["back"], float(c_["k"]), 1500.)]; nd = 60
    for arm in ("fresh",) if opt else ("fresh", "catalogue"):
        for back, k, win in sets:
            tag = f"{arm}|{back}|{k}|{win:.0f}"; P = build(S, arm, back=back, k=k, win=win); r = measure(P, tabs, nd); Q(f"\n== {tag}: pairs {r['n']}"); Q(f"ordinary halos: width km/s {fmt([s[0] for s in r['sd']])}; rs {[round(r['rs'][g][0]) for g in range(3)]}"); RES[tag] = dict(halos=dict(sd=r["sd"], need=r["need"], rs=r["rs"], n=r["n"]))
            for f in FT: Q(f"   {f:9s} need {fmt([a[0] for a in r['need'][f]])}   err ln {fmt([a[1] for a in r['need'][f]])}")
            for f in FT:
                v, M, rs, rec = plant(S, f, cl); T = recount(S, v); P = build(T, arm, back=back, k=k, win=win); r = measure(P, {f: tabs[f]}, nd); t = truth(P, M); n = [a[0] for a in r["need"][f]]; ra = [a / b for a, b in zip(n, t)]; RES[tag][f] = dict(need=r["need"][f], truth=t, ratio=ra, sd=r["sd"], n=r["n"], rs=r["rs"], rs3d=rs)
                Q(f"law planted {f:9s}: held {fmt(t)} found {fmt(n)}"); Q(f"   {'':9s} RATIO {fmt(ra)}   err ln {fmt([a[1] for a in r['need'][f]])}; width {fmt([s[0] for s in r['sd']])}; rs seen {[round(r['rs'][g][0]) for g in range(3)]} true {[round(x) for x in rs]}; host pushed {np.sqrt(np.mean(rec ** 2)):.0f} km/s; mean |ln ratio| rungs 1 to 5-7 {np.mean(np.abs(np.log(ra[1:5]))):.3f}")
    s = "_" + sys.argv[2] if len(sys.argv) > 2 else ""; json.dump(RES, open(os.path.join(HERE, f"blind_worlds_{cl}{s}.json"), "w"), indent=1); open(os.path.join(HERE, f"blind_worlds_{cl}{s}.out"), "w").write("\n".join(OUT) + "\n")
