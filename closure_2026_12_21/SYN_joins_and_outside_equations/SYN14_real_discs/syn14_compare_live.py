"""SYN14: the two live halos disc by disc, and the combination kindest to the theory. python3 -B syn14_compare_live.py -> syn14_compare_live.out. The second live halo was derived blind (repeat/live.py, live2d.py). n 8 and 10. Information only; footings never pooled."""
import sys, os; HERE = os.path.dirname(os.path.abspath(__file__)); L = open(HERE + "/syn14_compare_live.out", "w"); BADC = 0; low = 1e9
def P(*a): print(*a, flush=True); print(*a, file=L, flush=True)
for foot in ("canonical", "alt"):
    sys.argv = ["x", "mock0", foot]; src = open(HERE + "/syn14_fit.py").read().split('if mode == "mock":')[0].replace('open(os.path.join(HERE, f"syn14_fit_{mode}_{foot}.out"), "w")', 'open(os.devnull, "w")').replace("print(*a, flush=True); print(*a, file=O, flush=True)", "pass"); g = {"__name__": "f", "__file__": HERE + "/syn14_fit.py"}; exec(compile(src, "fit", "exec"), g)
    np = g["np"]; R = np.load(HERE + f"/repeat/repeat_live_{foot}.npz"); i = np.argsort(R["idx"]); q = {k: R[k][i] for k in R.files}; Bn, held = g["Bn"], g["held"]; w, e = g["data"]("r"); P(f"{foot}: keys {sorted(q)}" if foot == "canonical" else f"{foot}:")
    use = lambda k: q.get("used_" + k, np.ones(len(w), bool)).astype(bool); rat = {}
    for tag, num, den, mine in (("round, slope 0.5", "w1_live_05", "w1_rigid_05", "0.5"), ("round, slope 1", "w1_live_1", "w1_rigid_1", "1.0"), ("flat, slope 0.5", "w1_flat_05", "w1_rigid_05", "0.5"), ("flat, slope 1", "w1_flat_1", "w1_rigid_1", "1.0")):
        if num not in q or den not in q: P(f"   {tag}: not in the file"); continue
        t = q[num] / q[den]; m = Bn[f"{foot}|{mine}|live"] / Bn[f"{foot}|{mine}|rigid"]; ok = np.isfinite(t) & (np.abs(t) < 5); rat[tag] = (np.where(ok, t, np.nan), mine); P(f"   live over rigid, {tag:16s}: theirs (16, 50, 84) {np.percentile(t[ok],[16,50,84]).round(3)}, mine {np.percentile(m[ok],[16,50,84]).round(3)}; theirs over mine {np.percentile((t/m)[ok],[16,50,84]).round(2)}; rank correlation {g['np'].corrcoef(np.argsort(np.argsort(t[ok])), np.argsort(np.argsort(m[ok])))[0,1]:.3f}")
    rng = np.random.default_rng(8); cnt = g["cnt"]
    def go(tag, F, s, k, word=True):
        global BADC, low
        k = k & np.isfinite(F) & np.isfinite(s); A, er, ef, _, _ = g["fit"](w, e, np.nan_to_num(F), np.nan_to_num(s), k, 1000, rng); E = max(er, ef); z = (0.55 - A) / E; P(f"   {tag:66s}: A = {A:+.4f} +- {E:.4f} (likelihood {er:.4f}, flips {ef:.4f}), (0.55 - A)/error {z:.1f}, {k.sum()} discs")
        if word: BADC += z < 5; low = min(low, z)
    for tag, (t, mine) in rat.items():
        for n in (8, 10):
            F, s, _ = g["fc"]("main", n, float(mine), "rigid"); go(f"my pull n {n}, my rigid bend x their live ratio, {tag}", F * t, s * np.abs(t), held)
    t, _ = rat["round, slope 0.5"]; F, s, D = g["fc"]("main", 8, 0.5, "rigid"); F, s, D = F * t, s * np.abs(t), D * t[:, None]; top = np.abs(F) < np.nanpercentile(np.abs(F[held]), 99)
    go("   the same, round 0.5, n 8: top 1 per cent out", F, s, held & top)
    for nm, k in (("alone", cnt == 1), ("pairs to 4", (cnt > 1) & (cnt < 5)), ("groups of 5 or more", cnt >= 5)): go(f"   the same, round 0.5, n 8: {nm}", F, s, held & k, False)
    c0 = np.median(w); ok = held & np.isfinite(F)
    for At in (0.0, 1.0):
        M = np.array([g["fit"]((w - c0) * rng.choice([-1, 1], len(w)) + At * np.nan_to_num(D[np.arange(len(w)), rng.integers(0, D.shape[1], len(w))]), e, np.nan_to_num(F), np.nan_to_num(s), ok)[:2] for _ in range(200)]); r = M[:, 0].std(ddof=1) / np.median(M[:, 1]); P(f"   mocks for it, A put in {At:.0f}: back {M[:,0].mean():+.3f}, scatter {M[:,0].std(ddof=1):.4f}, stated (likelihood) {np.median(M[:,1]):.4f}, ratio {r:.2f}")
P(f"smallest distance from 0.55 in the whole-sample fits: {low:.1f} errors; " + ("RULED OUT stands with either live halo" if not BADC else f"{BADC} below 5: THE WORD DEPENDS ON THE LIVE HALO")); sys.exit(1 if BADC else 0)
