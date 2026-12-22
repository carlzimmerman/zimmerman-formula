"""CLF4 ADDENDUM A3 step 2: the discs with each neighbour's own growth time. python3 -B clf4_ownfit.py <mock|real|mutate> <foot> <mu_K,mu_K,...>. Rows: light (T from the pull that light sees), slow (momentum law), settled (all T infinite, control). CLF1's fit and lines, CLF4's bends. Footings never pooled."""
import sys, os; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); C1 = os.path.join(os.path.dirname(HERE), "CLF1_does_the_clock_fall"); mode, foot, mus = sys.argv[1:4]; SC = os.environ["CLF4_SCRATCH"]
src = open(C1 + "/clf1_fit.py").read().split("\nOUT = []")[0]; old = 'O = open(f"{HERE}/clf1_fit_{part}{row}_{mode}_{foot}.out", "w")'; assert src.count(old) == 1; sys.argv = ["x", mode, foot, "C", "1"]; g = {"__name__": "g", "__file__": C1 + "/clf1_fit.py"}; exec(compile(src.replace(old, 'O = open(os.devnull, "w")'), "clf1", "exec"), g)
np, fit, w0, e, law3, HS, IX, n_, W1, weak = (g[k] for k in ("np", "fit", "w", "e", "law3", "HS", "IX", "n_", "W1", "weak")); one, controls, P, ck, FI = (g[k] for k in ("one", "controls", "P", "ck", "FI")); src4 = open(HERE + "/clf4_fit.py").read(); a = src4.index("def NEWBA("); b = src4.index("sys.argv = ["); ns = {"HERE": HERE, "os": os, "foot": foot}; exec(src4[a:b], ns); NEWBA = ns["NEWBA"]
Z = np.load(SC + "/ownpull.npz"); TN = Z["TN"]; lim = 0.2 * law3; cov = Z["nc"] > 0
def run(ms):
    m = float(ms); g["O"] = open(f"{HERE}/clf4_ownfit_m{ms}_{mode}_{foot}.out", "w"); g["BAD"] = 0; g["rng"] = rng = np.random.default_rng([22, 9]); w = g["w"] = w0.copy(); im = int(np.argmin(np.abs(Z["MU"] - m))); A = Z["out"][:, :, :, :, im, FI].astype(float); tot = A[:, :, 0].sum(2); s = np.linalg.norm(tot, axis=2); good = (s < lim[:, None]) & ~cov; k = good.sum(1) >= 0.5 * good.shape[1]; n = np.maximum(good.sum(1), 1); BN = [NEWBA(f"{t:g}", ms, g) for t in TN]
    def fc(row, h, col=0):
        c = [np.ones(len(TN)) if 0 else None][0]; f = sum(A[:, :, 0 if row != "slow" else 1, i, col] * BN[0 if row == "settled" else i][h][:, None] for i in range(len(TN))); av = (f * good).sum(1) / n; sd = np.sqrt((np.where(good, f - av[:, None], 0) ** 2).sum(1) / n); return av, sd, np.where(good, f, av[:, None]), k
    P(f"CLF4 A3, {mode}, {foot}, mu_K {ms}: {int(k.sum())} discs with at least half their draws outside every neighbour's halo and below the cut on strong pushes; rms forecast (0.2) light {np.sqrt(np.mean(fc('light',.2)[0][k]**2)):.5f}, slow {np.sqrt(np.mean(fc('slow',.2)[0][k]**2)):.5f}, settled {np.sqrt(np.mean(fc('settled',.2)[0][k]**2)):.6f}, stars pinned {np.sqrt(np.mean(((tot[:,:,0]*NEWBA('0',ms,g)[.2][:,None]*good).sum(1)/n)[k]**2)):.5f}")
    if mode == "mock":
        c0 = np.median(w)
        for row in ("light", "slow"):
            F, sd, D, _ = fc(row, 0.2)
            for At in (0., 1.): R = np.array([fit((w - c0) * rng.choice([-1, 1], n_) + At * D[IX, rng.integers(0, D.shape[1], n_)], e, F, sd, k)[:2] for _ in range(40)]); mA, sA, er = R[:, 0].mean(), R[:, 0].std(ddof=1), np.median(R[:, 1]); ck(abs(mA - At) < max(er, 3 * sA / 40 ** .5) and er < 5, f"row {row}: A put in {At:.0f}: back {mA:+.3f}, scatter {sA:.4f}, stated error {er:.4f} (ratio {sA/er:.2f}); 0.55/error {0.55/er:.1f}")
        P("ALL PASS: the real fit may be opened" if not g["BAD"] else f"{g['BAD']} FAIL"); return int(g["BAD"] > 0)
    if mode == "real":
        z = f"{HERE}/clf4_ownfit_m{ms}_mock_{foot}.out"; zt = open(z).read() if os.path.exists(z) else ""
        if "slow: A put in 1" not in zt or any("FAIL" in l and not ("A put in 1: back +" in l and float(l.split("back ")[1].split(",")[0]) > 1) for l in zt.splitlines() if "A put in" in l): P("CLOSED: the mocks of this row have not passed"); return 1
    if mode == "mutate": D = fc("light", 0.2)[2]; w = g["w"] = w0 + D[IX, rng.integers(0, D.shape[1], n_)]; P("MUTATE: signal A = 1 added to the measured warps")
    ws = []
    for row in ("light", "slow"): R = {h: one(*fc(row, h)[:2], k, f"row {row} thickness {h}") for h in HS}; h = min(HS, key=lambda h: (0.55 - R[h][0]) / R[h][1]); ws.append(W1(*R[h])); P(f"   row {row}: {ws[-1]}")
    P(f"READING A3 {foot} | mu_K {ms}: {weak(*ws)}  ({ws})")
    if mode == "mutate": o = [l.split(": ")[1].split("  ")[0].strip() for l in open(f"{HERE}/clf4_ownfit_m{ms}_real_{foot}.out") if l.startswith("READING")][0]; P(f"MUTATE: {weak(*ws)}, real {o}: " + ("changed, exit 1" if weak(*ws) != o else "NOT CHANGED: the test is blind")); return int(weak(*ws) != o)
    F, sd, _, _ = fc("light", 0.1); controls(F, sd, *fc("light", 0.1, 1)[:2], k, "row light, h 0.1"); P("controls " + ("ALL PASS" if not g["BAD"] else f"{g['BAD']} FAIL")); return int(g["BAD"] > 0)
rc = 0
for m in mus.split(","): c = run(m); g["O"].close(); rc |= c
sys.exit(rc)
