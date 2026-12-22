"""BLW3 part (b), step 3: SYN15's fit (its program, masks, words and lines unchanged) on the bends of the window law. python3 -B blw3_fit.py mock|real <foot>. mock never prints the unflipped data against a forecast. Information only; footings never pooled."""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__)); S15 = os.path.abspath(HERE + "/../../../closure_2026_12_21/SYN_joins_and_outside_equations/SYN15_law_alone_bends"); SC = os.environ["BLW3_SCRATCH"]; mode, foot = sys.argv[1:3]; sys.dont_write_bytecode = True
OUT = open(HERE + f"/blw3_fit_{mode}_{foot}.out", "w"); src = open(S15 + "/syn15_fit.py").read().split("rng = np.random.default_rng(15)")[0]; a = 'O = open(os.path.join(HERE, f"syn15_fit_{mode}_{foot}.out"), "w")'; assert src.count(a) == 1; g = {"__name__": "f", "__file__": S15 + "/syn15_fit.py"}; exec(compile(src.replace(a, 'O = open(os.devnull, "w")'), "syn15_fit", "exec"), g); np, fit, data, ok, ob, N, I, cnt, close, q = (g[k] for k in ("np", "fit", "data", "ok", "ob", "N", "I", "cnt", "close", "q")); BAD = 0
def P(*a): print(*a, flush=True); print(*a, file=OUT, flush=True)
def ck(o, m):
    global BAD; P(("PASS " if o else "FAIL ") + m); BAD += not o
W = {r: np.load(SC + f"/w_{r}.npz")["W"][:, :, ("canonical", "alt").index(foot)] for r in ("far",)}; BL = ("neighbours only", "with the mean matter", "denser than 5.55 means", "denser than 200 means")
def fc(run, t, b): D = W[run][:, :, t, b] * ob[:, None]; return D.mean(1), D.std(1), D
DN = np.median(np.load(SC + "/w_farn.npz")["W"][:, :, 0, 0, 0], 1); far = DN >= 60; k = ok[0] & far; rng = np.random.default_rng(3); w, e = data("r"); F15 = g["fc"](0, 0.2)[0]; nd = lambda r: W[r].shape[1]
P(f"BLW3 fit, {mode}, {foot}; {k.sum()} discs graded: SYN15's, less {np.sum(ok[0] & ~far)} with a mass nearer than 60 disc lengths (median draw), where the far-neighbour table fails. Forecast: rim TOWARD the neighbours")
for r in ("far",):
    for b in range(4): F = fc(r, 1, b)[0]; P(f"   {r:4s} {BL[b]:23s}: |w1| (16, 50, 84, 99 per cent) {np.percentile(np.abs(F[k]), [16, 50, 84, 99])}; rms over SYN15's {np.sqrt(np.mean(F[k]**2)/np.mean(F15[k]**2)):.3f}, correlation with it {np.corrcoef(F[k], F15[k])[0,1]:+.2f}")
if mode == "mock":
    c0 = np.median(w)
    for b in (0, 1):
        F, s, D = fc("far", 1, b)
        for At in (0., 1.):
            R = np.array([fit((w - c0) * rng.choice([-1, 1], len(w)) + At * D[np.arange(len(w)), rng.integers(0, D.shape[1], len(w))], e, F, s, k)[:2] for _ in range(100)]); mA, sA, er = R[:, 0].mean(), R[:, 0].std(ddof=1), np.median(R[:, 1]); ck(abs(mA - At) < max(er, 3 * sA / 10) and .8 < sA / er < 1.25, f"{BL[b]}: A put in {At:.0f}: back {mA:+.3f}, scatter {sA:.3f}, stated error {er:.3f}; 0.55 over error {.55/er:.1f}")
    P("ALL PASS: the real fit may be opened" if not BAD else f"{BAD} FAIL"); sys.exit(BAD > 0)
def line(tag, w_, e_, F, s, k_): A, er, ef, cen, p = fit(w_, e_, F, s, k_, 1000, rng); E = max(er, ef); P(f"   {tag:52s} A = {A:+.3f} +- {E:.3f} (likelihood {er:.3f}, flips {ef:.3f}); A/error {A/E:+.1f}; (0.55 - A)/error {(.55-A)/E:.1f}; 0.55/error {.55/E:.1f}; {int(k_.sum())} discs"); return A, E
def word(c): z = min((.55 - A) / E for A, E in c); pw = min(.55 / E for A, E in c); seen = all(A / E >= 5 and .55 <= A <= 1.8 for A, E in c); return "SEEN" if seen else "NO POWER" if pw < 3 else "RULED OUT BY THE DISCS" if z >= 5 else "STRAINED" if z >= 3 else "NOT DECIDED"
Z = {}
for r in ("far",):
    for b in range(4):
        for t in (0, 1): F, s, _ = fc(r, t, b); Z[r, b, t] = line(f"{r}, {BL[b]}, thickness {(.1, .2)[t]}", w, e, F, s, k)
W0 = word([Z["far", 0, t] for t in (0, 1)]); W1 = word([Z["far", 1, t] for t in (0, 1)]); WD = word([Z["far", b, t] for b in (0, 1) for t in (0, 1)]); P(f"WORD {foot} | neighbours only: {W0} | with the mean matter: {W1} | kindest case: {WD}")
P("NOT SAFE, for the record: all of SYN15's discs, near neighbours included")
for b in (0, 1): F, s, _ = fc("far", 1, b); line(f"all discs, {BL[b]}", w, e, F, s, ok[0])
for lim in (30, 120): F, s, _ = fc("far", 1, 0); line(f"nearest mass beyond {lim} R_d, neighbours only", w, e, F, s, ok[0] & (DN >= lim))
P("SUBSETS (thickness 0.2)"); wi, ei = data("i")
for b in (0, 1):
    F, s, _ = fc("far", 1, b); a = lambda t, *x: line(f"{BL[b]}, {t}", *x)
    a("alone", w, e, F, s, k & (cnt == 1)); a("pairs to 4", w, e, F, s, k & (cnt > 1) & (cnt < 5)); a("groups of 5 or more", w, e, F, s, k & (cnt >= 5)); a("i band", wi, ei, F, s, k & N["ok_i"][I]); a("no close neighbour on the sky", w, e, F, s, k & ~close); a("strongest 1 per cent out", w, e, F, s, k & (np.abs(F) < np.percentile(np.abs(F[k]), 99))); a("strongest 10 per cent out", w, e, F, s, k & (np.abs(F) < np.percentile(np.abs(F[k]), 90)))
R = []; hh = np.where(k)[0]; F, s, _ = fc("far", 1, 0)
for _ in range(20): qq = np.arange(len(w)); qq[hh] = rng.permutation(hh); R.append(fit(w, e, F[qq], s[qq], k)[:2])
R = np.array(R); ck(abs(R[:, 0].mean()) < R[:, 0].std(), f"forecasts handed to the wrong disc, 20 times: A = {R[:,0].mean():+.3f}, scatter {R[:,0].std():.3f}"); P("controls ALL PASS" if not BAD else f"{BAD} controls FAIL"); sys.exit(BAD > 0)
