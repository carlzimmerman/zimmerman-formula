"""SYN15 step 3: SYN14's fit, unchanged, on the bends the law alone makes. python3 -B syn15_fit.py mock <foot> | real <foot> | mutate <foot>. Rules ../FROZEN_CRITERIA_SYN15.md. mock mode never prints the unflipped data against a forecast. Information only; footings never pooled."""
import os, sys, math, time
HERE = os.path.dirname(os.path.abspath(__file__)); S14 = os.path.join(os.path.dirname(HERE), "SYN14_real_discs"); mode, foot = sys.argv[1], sys.argv[2]; t0 = time.time(); O = open(os.path.join(HERE, f"syn15_fit_{mode}_{foot}.out"), "w"); BAD = 0
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
def load(name, cut, env): src = open(f"{S14}/{name}.py").read().split(cut)[0].replace(f'open(os.path.join(HERE, "{name}.out"), "w")', 'open(os.devnull, "w")').replace('open(os.path.join(HERE, f"syn14_fit_{mode}_{foot}.out"), "w")', 'open(os.devnull, "w")').replace("print(*a, flush=True); print(*a, file=O, flush=True)", "pass"); exec(compile(src, name, "exec"), env); return env
sys.argv = ["x", "all", foot]; g = load("syn14_fit", 'if mode == "mock":', {"__name__": "f", "__file__": S14 + "/syn14_fit.py"}); np = g["np"]; fit, dA, data, like, LG, bins, cnt, close, N, I, S, Bn = (g[k] for k in ("fit", "dA", "data", "like", "LG", "bins", "cnt", "close", "N", "I", "S", "Bn"))
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}[foot]; GM = 6.6743e-11 * 1.98892e30 / 3.0856775814913673e22 ** 2; Rd, Mb, ob = Bn["Rd"], g["Mb"], Bn["ob"]; q = GM * Mb / (Rd * 1e-3) ** 2 / A0
T = np.load(HERE + "/ring.npz"); QG, HS = T["QG"], [float(h) for h in T["HS"]]; lq = np.log(np.clip(q, QG[0], QG[-1])); TQ = np.load(HERE + "/check.npz")
from scipy.interpolate import CubicSpline
BA = {h: -np.exp(CubicSpline(np.log(QG), np.log(-T[f"{h}"][:, 0]))(lq)) / A0 * ob for h in HS}                                                                 # w1 per m/s^2 of outside pull
y3 = q * (1 - 4 * math.exp(-3)) / 9; law3 = 0.5 * (y3 + np.sqrt(y3 ** 2 + 4 * y3)) * A0
RUN = {0: "far", 8: "main", 10: "main"}; med = {n: np.median(np.linalg.norm(dA(RUN[n], n), axis=2), 1) for n in (0, 8, 10)}; ok = {n: med[n] < 0.2 * law3 for n in med}
def fc(n, h, col=0):
    a = dA(RUN[n], n)[:, :, col]
    if h != "Q": a = a * BA[h][:, None]
    else:                                                            # QUMOND form: bend per pull depends on the pull itself
        ge = np.linalg.norm(dA(RUN[n], n), axis=2) / A0; lx, ly = np.log(TQ["QQ"]), np.log(TQ["GE"]); Z = np.log(np.maximum(-TQ["BQ"], 1e-7)); u = np.clip(np.log(q), lx[0], lx[-1])[:, None]; v = np.clip(np.log(ge), ly[0], ly[-1]); i = np.clip(np.searchsorted(lx, u) - 1, 0, len(lx) - 2); j = np.clip(np.searchsorted(ly, v) - 1, 0, len(ly) - 2); s = (u - lx[i]) / (lx[i + 1] - lx[i]); r = (v - ly[j]) / (ly[j + 1] - ly[j]); a = -a * np.exp((1 - s) * (1 - r) * Z[i, j] + s * (1 - r) * Z[i + 1, j] + (1 - s) * r * Z[i, j + 1] + s * r * Z[i + 1, j + 1]) / A0 * ob[:, None]
    return a.mean(1), a.std(1), a
rng = np.random.default_rng(15); w, e = data("r"); FORMS = [("AQUAL", h) for h in HS] + [("QUMOND", "Q")]
P(f"SYN15 fit, {mode}, {foot}. {len(w)} discs; q (1, 16, 50, 84, 99 per cent) {np.percentile(q,[1,16,50,84,99]).round(2)}, outside the table {np.mean((q<QG[0])|(q>QG[-1])):.3f}; law's own pull at 3 R_d {np.percentile(law3,[16,50,84])} m/s^2")
for n in (0, 8, 10):
    F, s, _ = fc(n, 0.2); FQ = fc(n, "Q")[0]; F14 = (dA(RUN[n], n)[:, :, 0] * Bn[f"{foot}|0.5|live"][:, None]).mean(1); k = ok[n]
    P(f"reach {'none' if n == 0 else f'n {n}'}: outside pull {np.percentile(med[n],[16,50,84,99])} m/s^2; taken out (pull above 0.2 of the law's own at 3 R_d) {np.sum(~k)}; |w1| forecast h 0.2 (16, 50, 84, 99) {np.percentile(np.abs(F[k]),[16,50,84,99])}; QUMOND form {np.percentile(np.abs(FQ[k]),[16,50,84,99])}; rms over SYN14's live forecast {np.sqrt(np.mean(F[k]**2)/np.mean(F14[k]**2)):.2f}, correlation with it {np.corrcoef(F[k],F14[k])[0,1]:.2f}")
if mode == "mock":
    c0 = np.median(w)
    for n in (0, 8, 10):
        F, s, D = fc(n, 0.2)
        for At in (0.0, 1.0):
            R = np.array([fit((w - c0) * rng.choice([-1, 1], len(w)) + At * D[np.arange(len(w)), rng.integers(0, D.shape[1], len(w))], e, F, s, ok[n])[:2] for _ in range(160)]); mA, sA, er = R[:, 0].mean(), R[:, 0].std(ddof=1), np.median(R[:, 1]); ck(abs(mA - At) < max(er, 3 * sA / 160 ** 0.5) and 0.8 < sA / er < 1.2, f"reach {n}: A put in {At:.0f}: back {mA:+.3f}, scatter {sA:.4f}, stated error {er:.4f} (ratio {sA/er:.2f}); 0.55/error {0.55/er:.1f} [{time.time()-t0:.0f} s]")
    P("ALL PASS: the real fit may be opened" if not BAD else f"{BAD} FAIL: mend before the real fit"); sys.exit(1 if BAD else 0)
if mode == "mutate": D = fc(0, 0.2)[2]; w = w + D[np.arange(len(w)), rng.integers(0, D.shape[1], len(w))]; P("MUTATE: signal A = 1 (no reach limit, h 0.2) added to the measured warps")
def line(tag, w_, e_, n, h, k, col=0, flips=1000):
    F, s, _ = fc(n, h, col); A, er, ef, cen, p = fit(w_, e_, F, s, k, flips, rng); E = max(er, ef) if flips else er
    P(f"   {tag:36s} reach {n:2d} h {h}: A = {A:+.4f} +- {E:.4f} (likelihood {er:.4f}, sign flips {ef:.4f} about {cen:+.4f}); A/error {A/E:+.1f}; (0.55 - A)/error {(0.55-A)/E:.1f}; {int((k & np.isfinite(w_)).sum())} discs"); return A, E, er
Z = {}; P("WORD FITS, r band")
for n in (0, 8, 10):
    for f_, h in FORMS: Z[n, h] = line(f_, w, e, n, h, ok[n])
def word(ns, hs, j=1):
    c = [min(((0.55 - Z[n, h][0]) / Z[n, h][j], h) for h in hs) for n in ns]; z = [x[0] for x in c]; pw = min(0.55 / Z[n, x[1]][j] for n, x in zip(ns, c)); seen = all(Z[n, x[1]][0] / Z[n, x[1]][j] >= 5 and 0.55 <= Z[n, x[1]][0] <= 1.8 for n, x in zip(ns, c)); return ("SEEN" if seen else "NO POWER" if pw < 3 else "RULED OUT BY THE DISCS" if min(z) >= 5 else "STRAINED" if min(z) >= 3 else "NOT DECIDED"), [round(x, 1) for x in z], [x[1] for x in c]
WD = {}
for f_, hs in (("AQUAL", HS), ("QUMOND", ["Q"])):
    for nm, ns in (("no reach limit", (0,)), ("reach of NWT26", (8, 10))): W_, z, c = word(ns, hs); WD[f_, nm] = W_; P(f"WORD {foot} | {f_} | {nm}: {W_}  (z {z}, kindest thickness {c}); with the likelihood error only: {word(ns, hs, 2)[0]}")
if mode == "mutate": r0 = [l for l in open(os.path.join(HERE, f"syn15_fit_real_{foot}.out")) if l.startswith(f"WORD {foot} | AQUAL | no reach")][0].split(": ")[1].split("  (")[0]; P(f"MUTATE: word {WD['AQUAL','no reach limit']}, real word {r0}: " + ("changed, exit 1" if WD["AQUAL", "no reach limit"] != r0 else "NOT CHANGED: the test is blind")); sys.exit(1 if WD["AQUAL", "no reach limit"] != r0 else 0)
P("SUBSETS AND CONTROLS, AQUAL form, h 0.1 (weakest forecast)"); h = 0.1
for n in (0, 8):
    k = ok[n]; F = fc(n, h)[0]; wi, ei = data("i"); a = lambda t, *x, **y: line(t, *x, **y)
    a("alone", w, e, n, h, k & (cnt == 1)); a("pairs to 4", w, e, n, h, k & (cnt > 1) & (cnt < 5)); a("groups of 5 or more", w, e, n, h, k & (cnt >= 5)); a("i band", wi, ei, n, h, k & N["ok_i"][I]); a("no close neighbour on the sky", w, e, n, h, k & ~close); a("top 1 per cent of forecasts out", w, e, n, h, k & (np.abs(F) < np.percentile(np.abs(F[k]), 99))); a("top 10 per cent out", w, e, n, h, k & (np.abs(F) < np.percentile(np.abs(F[k]), 90))); a("also the discs taken out", w, e, n, h, np.ones(len(w), bool)); a("q inside 0.3 to 10", w, e, n, h, k & (q > 0.3) & (q < 10))
    A, E, _ = a("forecast along the disc (must be none)", w, e, n, h, k, col=1); ck(abs(A / E) < 3, "turned by 90 degrees: no signal")
    F, s, _ = fc(n, h); hh = np.where(k)[0]; R = []
    for _ in range(40): qq = np.arange(len(w)); qq[hh] = rng.permutation(hh); R.append(fit(w, e, F[qq], s[qq], k)[:2])
    R = np.array(R); ck(abs(R[:, 0].mean()) < R[:, 0].std(), f"forecasts handed to the wrong disc, 40 times: A = {R[:,0].mean():+.4f}, scatter {R[:,0].std():.4f}, stated {np.median(R[:,1]):.4f}")
P(f"[{time.time()-t0:.0f} s]"); P("controls ALL PASS" if not BAD else f"{BAD} controls FAIL"); sys.exit(1 if BAD else 0)
