"""CLF1 step 2: SYN14's fit, unchanged, on parts B, C and D. python3 -B clf1_fit.py <mock|real|mutate|calib> <foot> <B|C|D> [row]. Rules FROZEN_CRITERIA.md. mock mode never prints the unflipped data against a forecast. Footings never pooled.
B: discs no halo covers, SYN15's pulls. C: a neighbour's clock stands to k R_3 (edges.npz). D: the family's bends (ring.npz), every clock standing."""
import sys, os, math, time
HERE = os.path.dirname(os.path.abspath(__file__)); SY = os.path.join(HERE, *[".."] * 2, "closure_2026_12_21", "SYN_joins_and_outside_equations"); L15 = SY + "/SYN15_law_alone_bends"; mode, foot, part = sys.argv[1:4]; row = sys.argv[4] if len(sys.argv) > 4 else ""; t0 = time.time()
src = open(L15 + "/syn15_fit.py").read().split('\nif mode == "mock":')[0].replace('open(os.path.join(HERE, f"syn15_fit_{mode}_{foot}.out"), "w")', 'open(os.devnull, "w")').replace("def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)", "def P(*a): pass"); sys.argv = ["x", "all", foot]; G = {"__name__": "g", "__file__": L15 + "/syn15_fit.py"}; exec(compile(src, "fit", "exec"), G)
np, fit, w, e, q, ob, BA, law3, A0, HS, cnt, close, dA, RUN, ok = (G[k] for k in ("np", "fit", "w", "e", "q", "ob", "BA", "law3", "A0", "HS", "cnt", "close", "dA", "RUN", "ok")); O = open(f"{HERE}/clf1_fit_{part}{row}_{mode}_{foot}.out", "w"); BAD = 0; rng = np.random.default_rng(22); n_ = len(w); IX = np.arange(n_); FI = ("canonical", "alt").index(foot); W0 = w.copy()
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok_, m):
    global BAD; P(("PASS " if ok_ else "FAIL ") + m); BAD += not ok_
def one(F, s, k, tag, flips=1000):
    A, er, ef, cen, _ = fit(w, e, F, s, k, flips, rng); E = max(er, ef); P(f"   {tag}: A = {A:+.4f} +- {E:.4f} (likelihood {er:.4f}, sign flips {ef:.4f}); A/error {A/E:+.1f}; 0.55/error {0.55/E:.1f}; (0.55 - A)/error {(0.55-A)/E:.1f}; {int(k.sum())} discs, {int((k & (F != 0)).sum())} with a forecast"); return A, E
W1 = lambda A, E: "SEEN" if A / E >= 5 and 0.55 <= A <= 1.8 else "NO POWER" if 0.55 / E < 3 else "RULED OUT" if (0.55 - A) / E >= 5 else "STRAINED" if (0.55 - A) / E >= 3 else "NOT DECIDED"
ORD = ["NO POWER", "NOT DECIDED", "STRAINED", "RULED OUT"]; weak = lambda a, b: "SEEN" if "SEEN" in (a, b) else min(a, b, key=ORD.index)
def mock(cases, NM=120 if part == "B" else 40):
    c0 = np.median(w)
    for tag, F, s, D, k in cases:
        for At in (0.0, 1.0):
            R = np.array([fit((w - c0) * rng.choice([-1, 1], n_) + At * D[IX, rng.integers(0, D.shape[1], n_)], e, F, s, k)[:2] for _ in range(NM)]); mA, sA, er = R[:, 0].mean(), R[:, 0].std(ddof=1), np.median(R[:, 1]); ck(abs(mA - At) < max(er, 3 * sA / NM ** 0.5), f"{tag}: A put in {At:.0f}: back {mA:+.3f}, scatter {sA:.4f}, stated error {er:.4f} (ratio {sA/er:.2f}); 0.55/error {0.55/er:.1f} [{time.time()-t0:.0f} s]")
    P("ALL PASS: the real fit may be opened" if not BAD else f"{BAD} FAIL"); sys.exit(BAD > 0)
def controls(F, s, F2, s2, k, tag):
    A, E = one(F2, s2, k, f"{tag}, forecast along the disc (must be none)", 0 if mode == "mock" else 400); ck(abs(A / E) < 3, "turned by 90 degrees: no signal"); hh = np.where(k)[0]; Q = []
    for _ in range(40): p = np.arange(n_); p[hh] = rng.permutation(hh); Q.append(fit(w, e, F[p], s[p], k)[:2])
    Q = np.array(Q); ck(abs(Q[:, 0].mean()) < 3 * np.median(Q[:, 1]), f"{tag}, forecasts handed to the wrong disc, 40 times: A = {Q[:,0].mean():+.4f}, scatter {Q[:,0].std():.4f}, stated {np.median(Q[:,1]):.4f}")
def words(name, new):
    f = f"{HERE}/clf1_fit_{part}{row}_real_{foot}.out"; old = [l.split(": ")[1].split("  ")[0].strip() for l in open(f) if l.startswith("WORD")]; ch = [a != b for a, b in zip(old, new)]; P(f"MUTATE: words {new}, real words {old}: " + ("changed, exit 1" if any(ch) else "NOT CHANGED: the test is blind")); sys.exit(1 if any(ch) else 0)
OUT = []
if part == "B":
    nc = np.load(SY + "/SYN16_edge_and_shield/pull.npz")["nc"][:, :, :3]; U = (nc == 0).all((1, 2)); cv = {n: (dA(RUN[n], n)[:, :, 0], dA(RUN[n], n)[:, :, 1]) for n in (0, 8, 10)}
    def fc(n, h, col=0): a = cv[n][col] * BA[h][:, None]; return a.mean(1), a.std(1), a
    P(f"CLF1 B, {mode}, {foot}: {int(U.sum())} of {n_} discs lie in no neighbour's standing halo in any draw or reading; of them pull above 0.2 of the law's own, taken out: " + ", ".join(f"reach {n if n else 'none'} {int((U & ~ok[n]).sum())}" for n in (0, 8, 10)) + f"; rms forecast over all discs' {np.sqrt(np.mean(fc(0,0.2)[0][U&ok[0]]**2)/np.mean(fc(0,0.2)[0][ok[0]]**2)):.2f}")
    if mode == "mock": mock([(f"reach {n if n else 'none'}", *fc(n, 0.2), U & ok[n]) for n in (0, 8, 10)])
    if mode == "mutate": D = fc(0, 0.2)[2]; w = w + D[IX, rng.integers(0, D.shape[1], n_)]; P("MUTATE: s = 1 (every clock stands, no reach limit) added to the measured warps")
    ks = []
    for n in (0, 8, 10):
        R = {h: one(*fc(h=h, n=n)[:2], U & ok[n], f"reach {n if n else 'none':>4} thickness {h}") for h in HS}; h = min(HS, key=lambda h: (0.55 - R[h][0]) / R[h][1]); A, E = R[h]; wd = "THE CLOCK STANDS" if A / E >= 5 and 0.55 <= A <= 1.8 else "NO POWER" if 0.55 / E < 3 else "THE CLOCK FALLS" if (0.55 - A) / E >= 5 and abs(A) / E < 3 else "NOT DECIDED"; ks.append(wd); P(f"   reach {n if n else 'none'}: {wd}; share held s = {A:+.3f} +- {E:.3f}, below {A+1.645*E:.3f} at 95 per cent ({(A+1.645*E)/0.55:.2f} with the factor 1.8 for masses and distances)")
    wd = ks[0] if len(set(ks)) == 1 else "NOT DECIDED"; P(f"WORD {foot} | B: {wd}  ({ks})")
    if mode == "mutate": words("B", [wd])
    k = U & ok[0]; F, s, _ = fc(0, 0.1); f_ = np.abs(F)
    for tag, k2 in (("lone discs", cnt == 1), ("pairs to 4", (cnt > 1) & (cnt < 5)), ("groups of 5 or more", cnt >= 5), ("strongest 10 per cent of the forecasts out", f_ < np.percentile(f_[k], 90)), ("no close neighbour on the sky", ~close)): one(F, s, k & k2, "no reach limit, h 0.1, " + tag)
    controls(F, s, *fc(0, 0.1, 1)[:2], k, "no reach limit, h 0.1")
if part == "C":
    Z = np.load(HERE + "/edges.npz"); KS = Z["KS"]; j = int(np.argmin(np.abs(KS - float(row)))); a = Z["dA"][:, :, j, FI].astype(float); c = Z["nc"][:, :, j] > 0; g = np.linalg.norm(a, axis=2); lim = 0.2 * law3; med = np.array([np.median(x[y]) if y.any() else 0 for x, y in zip(g, c)]); strong = g >= lim[:, None]; good = ~strong; ng = good.sum(1)
    CUT = {"i": (np.ones_like(good), med < lim), "ii": (good, ng >= 0.5 * g.shape[1])}
    def fc(cut, h, col=0):
        m, k = CUT[cut]; f = a[:, :, col] * BA[h][:, None]; n = np.maximum(m.sum(1), 1); av = (f * m).sum(1) / n; sd = np.sqrt((np.where(m, f - av[:, None], 0) ** 2).sum(1) / n); D = np.where(m, f, av[:, None]); return av, sd, D, k
    P(f"CLF1 C, {mode}, {foot}: a neighbour's clock stands to {KS[j]:g} R_3 ({52.7*KS[j]:.0f} kpc for 1e10 Msun). Discs covered in any draw {int(c.any(1).sum())}, in half or more {int((c.mean(1)>=0.5).sum())}. Taken out by cut (i) {int((~CUT['i'][1]).sum())}; by cut (ii) {int((~CUT['ii'][1]).sum())} discs and {strong[CUT['ii'][1]].mean():.4f} of the other draws")
    if mode == "mock": mock([(f"cut ({x})", *fc(x, 0.2)) for x in CUT])
    if mode == "calib":                                                                    # after the fits were seen: a signal of exactly 0.55 planted, how far below it do the data lie?
        c0 = np.median(w); P("CALIBRATION, written after the fits of part C were seen (DEPARTURES.md): does not vote")
        for x in CUT:
            for h in (0.1, 0.3):
                F, s, D, k = fc(x, h); A = fit(w, e, F, s, k)[0]; R = np.array([fit((w - c0) * rng.choice([-1, 1], n_) + 0.55 * D[IX, rng.integers(0, D.shape[1], n_)], e, F, s, k)[0] for _ in range(100)]); P(f"   cut ({x:2s}) thickness {h}: 0.55 put in, back {R.mean():.3f}, scatter {R.std(ddof=1):.4f}; measured {A:+.4f}, that is {(R.mean()-A)/R.std(ddof=1):.1f} scatters below; mocks at or below the measured value {int((R<=A).sum())} of 100, lowest {R.min():+.3f} [{time.time()-t0:.0f} s]")
        sys.exit(0)
    if mode == "mutate": D = a[:, :, 0] * BA[0.2][:, None]; w = w + D[IX, rng.integers(0, D.shape[1], n_)]; P("MUTATE: signal A = 1 added to the measured warps")
    ws = []
    for x in CUT:
        R = {h: one(*fc(x, h)[:2], fc(x, h)[3], f"cut ({x:2s}) thickness {h}") for h in HS}; h = min(HS, key=lambda h: (0.55 - R[h][0]) / R[h][1]); ws.append(W1(*R[h])); P(f"   cut ({x}): {ws[-1]}")
    P(f"WORD {foot} | C k {KS[j]:g}: {weak(*ws)}  ({ws})")
    if mode == "mutate": words("C", [weak(*ws)])
    F, s, _, k = fc("i", 0.1); f_ = np.abs(F); one(F, s, k & (f_ < np.sort(f_[k])[-39]), "cut (i), h 0.1, strongest 39 forecasts out"); wt = F ** 2 / (e ** 2 + s ** 2) * k; P(f"   discs that count (sum of weights squared over sum of squares) {wt.sum()**2/(wt**2).sum():.0f}; the ten that count most hold {np.sort(wt)[-10:].sum()/wt.sum():.2f}"); controls(F, s, *fc("i", 0.1, 1)[:2], k, "cut (i), h 0.1")
if part == "D":
    T = np.load(HERE + "/ring.npz"); from scipy.interpolate import CubicSpline; L = T["LAMS"]; l = float(row); il = int(np.argmin(np.abs(L - l))); lq = np.log(np.clip(q, T["QG"][0], T["QG"][-1])); bl = {h: -np.exp(CubicSpline(np.log(T["QG"]), np.log(-T["b"][il, ih]))(lq)) for ih, h in enumerate(T["HS"])}
    def fc(n, h, col=0): v = dA(RUN[n], n); g = np.linalg.norm(v, axis=2) / A0; f = v[:, :, col] / A0 * ((1 - l) + l * g / (1 + g)) * (bl[h] * ob)[:, None]; return f.mean(1), f.std(1), f
    r = np.sqrt(np.mean(fc(0, 0.2)[0][ok[0]] ** 2) / np.mean((dA(RUN[0], 0)[:, :, 0] * BA[0.2][:, None]).mean(1)[ok[0]] ** 2)); P(f"CLF1 D, {mode}, {foot}, lam {l:g}, every clock standing: rms bend over form B's equation {r:.3f}")
    if mode == "mock": mock([(f"lam {l:g} reach {n if n else 'none'}", *fc(n, 0.2), ok[n]) for n in (0, 8)])
    if mode == "mutate": D = fc(0, 0.2)[2]; w = w + D[IX, rng.integers(0, D.shape[1], n_)]; P("MUTATE: signal A = 1 (no reach limit) added to the measured warps")
    ws = []
    for nm, ns in (("no reach limit", (0,)), ("reach of NWT26", (8, 10))):
        zz = []
        for n in ns: R = {h: one(*fc(n, h)[:2], ok[n], f"reach {n if n else 'none':>4} thickness {h}") for h in HS}; h = min(HS, key=lambda h: (0.55 - R[h][0]) / R[h][1]); zz.append(W1(*R[h]))
        wd = zz[0] if len(zz) == 1 else weak(*zz); ws.append(wd); P(f"WORD {foot} | D lam {l:g} | {nm}: {wd}  ({zz})")
    if mode == "mutate": words("D", ws)
P(f"[{time.time()-t0:.0f} s] controls " + ("ALL PASS" if not BAD else f"{BAD} FAIL")); sys.exit(BAD > 0)
