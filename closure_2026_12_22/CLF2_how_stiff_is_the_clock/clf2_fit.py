"""CLF2 step 3: the discs at each stiffness mu_K. python3 -B clf2_fit.py <mock|real|mutate|calib|split> <foot> <k> <mu_K,mu_K,...|inf> [cut, for calib]. Rules FROZEN_CRITERIA.md section 4 and 5. Footings never pooled.
CLF1's fit, lines and two cuts on strong pulls (clf1_fit.py, its own lines, imported); the pull is CLF1's inside k R_3 plus the tail of clf2_pull.py. Cut (i), fixed before any fit: the median of the total over the draws inside a neighbour's standing region (CLF1's), and over all draws, below 0.2 of the law's own pull at 3 R_d. inf = no tail (control 1). real refuses a row whose mocks have not passed."""
import sys, os, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); C1 = os.path.join(os.path.dirname(HERE), "CLF1_does_the_clock_fall"); mode, foot, kk, rows = sys.argv[1:5]; ONLY = sys.argv[5] if len(sys.argv) > 5 else ""; SC = os.environ["CLF2_SCRATCH"]
src = open(C1 + "/clf1_fit.py").read().split("\nOUT = []")[0]; old = 'O = open(f"{HERE}/clf1_fit_{part}{row}_{mode}_{foot}.out", "w")'; assert src.count(old) == 1; sys.argv = ["x", mode, foot, "C", kk]; g = {"__name__": "g", "__file__": C1 + "/clf1_fit.py"}; exec(compile(src.replace(old, 'O = open(os.devnull, "w")'), "clf1", "exec"), g)
np, fit, w0, e, BA, law3, HS, IX, n_, W1, weak = (g[k] for k in ("np", "fit", "w", "e", "BA", "law3", "HS", "IX", "n_", "W1", "weak")); one, mock, controls, P, ck, FI = (g[k] for k in ("one", "mock", "controls", "P", "ck", "FI")); g["g_cnt"], g["g_close"] = g["cnt"], g["close"]; g["w"] = w0.copy()
E = np.load(C1 + "/edges.npz"); T = np.load(SC + "/tail.npz"); jk = int(np.argmin(np.abs(T["KV"] - float(kk)))); jc = int(np.argmin(np.abs(E["KS"] - float(kk)))); near = E["dA"][:, :, jc, FI].astype(float); cov = E["nc"][:, :, jc] > 0; lim = 0.2 * law3; name = lambda m, md: f"{HERE}/clf2_fit_k{kk}_m{m}_{md}{'_cut_' + ONLY if ONLY and md == 'calib' else ''}_{foot}.out"
def med(x, y): return np.array([np.median(a[b]) if b.any() else 0 for a, b in zip(x, y)])
def run(m):
    g["O"] = open(name(m, mode), "w"); g["BAD"] = 0; g["rng"] = rng = np.random.default_rng([22, 7]); w = g["w"] = w0.copy(); tail = 0 * near if m == "inf" else T["tail"][:, :, jk, int(np.argmin(np.abs(T["MU"] - float(m)))), FI].astype(float); a = near + tail; s = np.linalg.norm(a, axis=2); strong = s >= lim[:, None]; good = ~strong; ng = good.sum(1)
    CUT = {"i": (np.ones_like(good), (med(s, cov) < lim) & (med(s, s > 0) < lim)), "ii": (good, ng >= 0.5 * s.shape[1])}
    def fc(cut, h, col=0):
        q, k = CUT[cut]; f = a[:, :, col] * BA[h][:, None]; n = np.maximum(q.sum(1), 1); av = (f * q).sum(1) / n; sd = np.sqrt((np.where(q, f - av[:, None], 0) ** 2).sum(1) / n); return av, sd, np.where(q, f, av[:, None]), k
    P(f"CLF2, {mode}, {foot}: halos end at {kk} R_3, mu_K = {m} per Mpc. rms forecast (0.2, cut ii) {np.sqrt(np.mean(fc('ii', 0.2)[0][CUT['ii'][1]]**2)):.5f}; taken out by cut (i) {int((~CUT['i'][1]).sum())}, by cut (ii) {int((~CUT['ii'][1]).sum())} discs and {strong[CUT['ii'][1]].mean():.4f} of the other draws")
    if mode == "mock": return mock([(f"cut ({x})", *fc(x, 0.2)) for x in CUT])
    if mode == "calib":
        c0 = np.median(w); worst = 0
        for x in ([ONLY] if ONLY else CUT):
            for h in (0.1, 0.3): F, sd, D, k = fc(x, h); A = fit(w, e, F, sd, k)[0]; R = np.array([fit((w - c0) * rng.choice([-1, 1], n_) + 0.55 * D[IX, rng.integers(0, D.shape[1], n_)], e, F, sd, k)[0] for _ in range(100)]); worst = max(worst, int((R <= A).sum())); P(f"   cut ({x:2s}) thickness {h}: 0.55 put in, back {R.mean():.3f}, scatter {R.std(ddof=1):.4f}; measured {A:+.4f}, {(R.mean()-A)/R.std(ddof=1):.1f} scatters below; mocks as low {int((R<=A).sum())} of 100")
        P(f"CALIBRATION {foot} mu_K {m}: {'holds' if worst <= 1 else 'the word drops to STRAINED'} (worst {worst} of 100)"); return 0
    if mode == "split":                                                                    # after the fits were seen: does not vote
        cnt, close = g["g_cnt"], g["g_close"]; F, sd, _, k = fc("ii", 0.1); f_ = np.abs(F); P("SPLITS, written after the fits were seen (DEPARTURES.md): do not vote; cut (ii), thickness 0.1")
        for tag, k2 in (("all", k), ("lone discs", cnt == 1), ("pairs to 4", (cnt > 1) & (cnt < 5)), ("groups of 5 or more", cnt >= 5), ("never inside a neighbour's standing region", ~cov.any(1)), ("strongest 10 per cent of the forecasts out", f_ < np.percentile(f_[k], 90)), ("no close neighbour on the sky", ~close)): one(F, sd, k & k2, tag, 400)
        return 0
    if mode == "real" and m != "inf":
        z = name(m, "mock")
        if not (os.path.exists(z) and "ALL PASS" in open(z).read()): P("CLOSED: the mocks of this row have not passed"); return 1
    if mode == "mutate": D = a[:, :, 0] * BA[0.2][:, None]; w = g["w"] = w0 + D[IX, rng.integers(0, D.shape[1], n_)]; P("MUTATE: signal A = 1 added to the measured warps")
    ws = []
    for x in CUT:
        R = {h: one(*fc(x, h)[:2], fc(x, h)[3], f"cut ({x:2s}) thickness {h}") for h in HS}; h = min(HS, key=lambda h: (0.55 - R[h][0]) / R[h][1]); ws.append(W1(*R[h])); P(f"   cut ({x}): {ws[-1]}")
    wd = weak(*ws); P(f"WORD {foot} | k {kk} mu_K {m}: {wd}  ({ws})")
    if mode == "mutate": o = [l.split(": ")[1].split("  ")[0].strip() for l in open(name(m, "real")) if l.startswith("WORD")][0]; P(f"MUTATE: word {wd}, real word {o}: " + ("changed, exit 1" if wd != o else "NOT CHANGED: the test is blind")); return int(wd != o)
    F, sd, _, k = fc("ii", 0.1); wt = F ** 2 / (e ** 2 + sd ** 2) * k; P(f"   discs that count (sum of weights squared over sum of squares) {wt.sum()**2/(wt**2).sum():.0f}; the ten that count most hold {np.sort(wt)[-10:].sum()/wt.sum():.2f}")
    if m != "inf": controls(F, sd, *fc("ii", 0.1, 1)[:2], k, "cut (ii), h 0.1")
    P("controls " + ("ALL PASS" if not g["BAD"] else f"{g['BAD']} FAIL")); return int(g["BAD"] > 0)
rc = 0
for m in rows.split(","):
    try: c = run(m)
    except SystemExit as x: c = int(bool(x.code))
    g["O"].close(); rc |= c
sys.exit(rc)
