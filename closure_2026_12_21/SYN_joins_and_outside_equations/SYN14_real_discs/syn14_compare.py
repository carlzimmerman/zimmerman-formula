"""SYN14: the two programs disc by disc (canonical and alt, n 8, slope 0.5, rigid). python3 -B syn14_compare.py -> syn14_compare.out. The second program was written blind (repeat/). Information only."""
import sys, os; HERE = os.path.dirname(os.path.abspath(__file__)); L = open(HERE + "/syn14_compare.out", "w")
def P(*a): print(*a, flush=True); print(*a, file=L, flush=True)
BADC = 0
for foot in ("canonical", "alt"):
    sys.argv = ["x", "mock0", foot]; src = open(HERE + "/syn14_fit.py").read().split('if mode == "mock":')[0].replace('open(os.path.join(HERE, f"syn14_fit_{mode}_{foot}.out"), "w")', 'open(os.devnull, "w")').replace("print(*a, flush=True); print(*a, file=O, flush=True)", "pass"); g = {"__name__": "f", "__file__": HERE + "/syn14_fit.py"}; exec(compile(src, "fit", "exec"), g)
    np = g["np"]; R = np.load(HERE + f"/repeat/repeat_{foot}.npz"); i = np.argsort(R["idx"]); dv, ds, w1 = R["dAv"][i], R["dAs"][i], R["w1"][i]; F, s, D = g["fc"]("main", 8, 0.5, "rigid"); a = g["dA"]("main", 8)[:, :, 0]; m, held, cnt = a.mean(1), g["held"], g["cnt"]; ok = np.isfinite(dv) & np.isfinite(w1); P(f"{foot}: discs in both {ok.sum()}")
    for tag, k in (("all", ok), ("alone", ok & (cnt == 1)), ("groups of 5 or more", ok & (cnt >= 5))):
        big = k & (np.abs(m) > np.median(np.abs(m[k]))); c = np.corrcoef(np.sign(m[k]) * np.abs(m[k]) ** 0.5, np.sign(dv[k]) * np.abs(dv[k]) ** 0.5)[0, 1]; P(f"   pull along the axis, {tag:20s}: same sign {np.mean(np.sign(m[k])==np.sign(dv[k])):.3f}, stronger half {np.mean(np.sign(m[big])==np.sign(dv[big])):.3f}; correlation of signed roots {c:.3f}; size theirs/mine, median {np.median(np.abs(dv[big]/m[big])):.2f}")
    r = (w1 / dv) / (F / m); P(f"   bend per unit pull, theirs over mine: (16, 50, 84) {np.percentile(r[np.isfinite(r)],[16,50,84]).round(2)}"); w, e = g["data"]("r"); sp = R["w1_spread"][i] if "w1_spread" in R.files else np.abs(w1 / dv) * ds
    lv = g["Bn"][f"{foot}|0.5|live"] / g["Bn"][f"{foot}|0.5|rigid"]
    for tag, FF, SS, k in (("my forecast, my discs", F, s, held), ("my forecast, all discs", F, s, np.ones(len(w), bool)), ("their forecast, my discs", w1, sp, held & ok), ("their forecast, all discs", w1, sp, ok), ("their pull, my live halo", w1 * lv, sp * lv, held & ok)):
        A, er, ef, _, _ = g["fit"](w, e, FF, SS, k, 1000, np.random.default_rng(5)); E = max(er, ef); P(f"   {tag:26s}: A = {A:+.4f} +- {E:.4f}, (0.55 - A)/error {(0.55-A)/E:.0f}, {k.sum()} discs"); BADC += (0.55 - A) / E < 5
P("both programs reject A = 0.55 by at least 5 errors everywhere" if not BADC else f"{BADC} DISAGREE"); sys.exit(1 if BADC else 0)
