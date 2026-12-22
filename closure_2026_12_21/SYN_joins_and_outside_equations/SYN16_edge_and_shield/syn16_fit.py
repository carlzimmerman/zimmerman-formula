"""SYN16 step 2: SYN14's fit on the pulls that end at R_3 (part A) and on shielded discs (part B). python3 -B syn16_fit.py mock|real|mutate <foot> <own|either|group> ; shield <foot> <0|8> ; word <foot>. Rules ../FROZEN_CRITERIA_SYN16_SYN17.md. mock mode never prints the unflipped data against a forecast. Footings never pooled."""
import sys, os, math, time
HERE = os.path.dirname(os.path.abspath(__file__)); L15 = os.path.join(os.path.dirname(HERE), "SYN15_law_alone_bends"); mode, foot = sys.argv[1], sys.argv[2]; rd = sys.argv[3] if len(sys.argv) > 3 else ""; t0 = time.time()
if mode == "word":
    import re; L = [l for r in ("own", "either", "group") for l in open(f"{HERE}/syn16_fit_real_{foot}_{r}.out") if l.startswith("WORD")]; w = [l.split(": ")[1].split("  ")[0] for l in L]; s = "RULED OUT INSIDE HALOS TOO" if all(x == "RULED OUT BY THE DISCS" for x in w) else "THE EDGE LEAVES ROOM" if all(x in ("NO POWER", "NOT DECIDED") for x in w) else "MIXED"; print("".join(L) + f"LANE WORD, part A, {foot}: {s}"); open(f"{HERE}/syn16_word_{foot}.out", "w").write("".join(L) + f"LANE WORD, part A, {foot}: {s}\n"); sys.exit()
src = open(L15 + "/syn15_fit.py").read().split('\nif mode == "mock":')[0].replace('open(os.path.join(HERE, f"syn15_fit_{mode}_{foot}.out"), "w")', 'open(os.devnull, "w")').replace("def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)", "def P(*a): pass"); sys.argv = ["x", "all", foot]; G = {"__name__": "g", "__file__": L15 + "/syn15_fit.py"}; exec(compile(src, "fit", "exec"), G)
np, fit, w, e, q, ob, BA, law3, A0, HS, cnt, close = (G[k] for k in ("np", "fit", "w", "e", "q", "ob", "BA", "law3", "A0", "HS", "cnt", "close")); O = open(f"{HERE}/syn16_fit_{mode}_{foot}_{rd}.out", "w"); BAD = 0; rng = np.random.default_rng(16); n_ = len(w)
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
def one(F, s, k, tag, w_=None, e_=None):
    A, er, ef, cen, _ = fit(w if w_ is None else w_, e if e_ is None else e_, F, s, k, 1000, rng); E = max(er, ef); P(f"   {tag}: A = {A:+.4f} +- {E:.4f} (likelihood {er:.4f}, sign flips {ef:.4f}); A/error {A/E:+.1f}; 0.55/error {0.55/E:.1f}; (0.55 - A)/error {(0.55-A)/E:.1f}; {int(k.sum())} discs, {int((k & (F != 0)).sum())} with a forecast"); return A, E
W1 = lambda A, E: "SEEN" if A / E >= 5 and 0.55 <= A <= 1.8 else "NO POWER" if 0.55 / E < 3 else "RULED OUT BY THE DISCS" if (0.55 - A) / E >= 5 else "STRAINED" if (0.55 - A) / E >= 3 else "NOT DECIDED"
if mode == "shield":
    n = int(rd); a = G["dA"](G["RUN"][n], n); g = np.linalg.norm(a, axis=2) / A0; Z = np.load(HERE + "/shield.npz"); lq, lr, T = np.log(Z["QG"]), np.log(Z["RS"]), Z["T"]; from scipy.interpolate import RegularGridInterpolator as RI
    f0, f1 = (RI((lq, lr), T[:, :, j], bounds_error=False, fill_value=None) for j in (0, 1)); x = np.clip(np.log(q), lq[0], lq[-1])[:, None] * np.ones_like(g); k = G["ok"][n]
    P(f"SYN16 B, {foot}, SYN15's pulls, reach {n if n else 'none'}, thickness 0.2. R_s = s sqrt(G M_b/g_out); law-field edge sqrt(G M_b a0)/g_out is s = sqrt(a0/g_out), median {np.median(1/np.sqrt(g[k])):.0f}")
    for s in (0.01, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 5):
        R = s * np.sqrt(q[:, None] / np.maximum(g, 1e-7)); y = np.clip(np.log(R), lr[0], lr[-1]); p = np.stack([x, y], -1)
        for un, u in (("u 1", 1.0), ("u g/(a0+g)", g / (1 + g))): D = a[:, :, 0] * (f0(p) + u * f1(p)) / A0 * ob[:, None]; F, sd = D.mean(1), D.std(1); r = F[k] / (G["fc"](n, 0.2)[0][k] + 1e-30); A, E = one(F, sd, k, f"s {s:5.2f} {un:10s} R_s median {np.median(R[k]):5.1f} disc lengths, rms bend over the unshielded one {np.sqrt(np.mean(F[k]**2)/np.mean(G['fc'](n,0.2)[0][k]**2)):.2f}"); P(f"      word {W1(A, E)}")
    P(f"[{time.time()-t0:.0f} s]"); sys.exit()
Z = np.load(HERE + "/pull.npz"); r_ = ("own", "either", "group").index(rd); dA = Z["dA"][:, :, r_, ("canonical", "alt").index(foot)].astype(float); g = np.median(np.linalg.norm(dA, axis=2), 1); ok = g < 0.2 * law3; cov = (Z["nc"][:, :, r_] > 0).mean(1)
def fc(h, col=0): a = dA[:, :, col] * BA[h][:, None]; return a.mean(1), a.std(1), a
P(f"SYN16 A, {mode}, {foot}, reading {rd}: covered in half the draws or more {np.sum(cov>=0.5)}, taken out (pull above 0.2 of the law's own at 3 R_d) {np.sum(~ok)}; rms forecast over SYN15's (no limit) {np.sqrt(np.mean(fc(0.2)[0][ok]**2)/np.mean(G['fc'](0,0.2)[0][ok]**2)):.2f}")
if mode == "mock":
    c0 = np.median(w); F, s, D = fc(0.2)
    for At in (0.0, 1.0):
        R = np.array([fit((w - c0) * rng.choice([-1, 1], n_) + At * D[np.arange(n_), rng.integers(0, D.shape[1], n_)], e, F, s, ok)[:2] for _ in range(160)]); mA, sA, er = R[:, 0].mean(), R[:, 0].std(ddof=1), np.median(R[:, 1]); ck(abs(mA - At) < max(er, 3 * sA / 160 ** 0.5), f"A put in {At:.0f}: back {mA:+.3f}, scatter {sA:.4f}, stated error {er:.4f} (ratio {sA/er:.2f}); 0.55/error {0.55/er:.1f} [{time.time()-t0:.0f} s]")
    P("ALL PASS: the real fit may be opened" if not BAD else f"{BAD} FAIL"); sys.exit(BAD > 0)
if mode == "mutate": D = fc(0.2)[2]; w = w + D[np.arange(n_), rng.integers(0, D.shape[1], n_)]; P("MUTATE: signal A = 1 (h 0.2) added to the measured warps")
R = {h: one(*fc(h)[:2], ok, f"thickness {h}") for h in HS}; hk = min(HS, key=lambda h: (0.55 - R[h][0]) / R[h][1]); word = W1(*R[hk]); P(f"WORD {foot} | {rd}: {word}  (kindest thickness {hk}, {(0.55-R[hk][0])/R[hk][1]:.1f} errors, 0.55/error {0.55/R[hk][1]:.1f})")
if mode == "mutate": r0 = [l for l in open(f"{HERE}/syn16_fit_real_{foot}_{rd}.out") if l.startswith("WORD")][0].split(": ")[1].split("  ")[0]; ch = word != r0; P(f"MUTATE: word {word}, real word {r0}: " + ("changed, exit 1" if ch else "NOT CHANGED")); sys.exit(1 if ch else 0)
F, s, _ = fc(0.1); one(F, s, ok & (np.abs(F) < np.percentile(np.abs(F[ok & (F != 0)]), 99)), "strongest 1 per cent of the forecasts out, h 0.1"); one(F, s, ok & (np.abs(F) < np.percentile(np.abs(F[ok & (F != 0)]), 90)), "strongest 10 per cent out"); one(F, s, ok & ~close, "no close neighbour on the sky"); one(F, s, ok & (cov >= 0.9), "covered in 9 draws of 10"); one(F, s, np.ones(n_, bool), "also the discs taken out")
wi, ei = G["data"]("i"); one(F, s, ok & G["N"]["ok_i"][G["I"]], "i band", wi, ei); F2, s2, _ = fc(0.1, 1); A, E = one(F2, s2, ok, "forecast along the disc (must be none)"); ck(abs(A / E) < 3, "turned by 90 degrees: no signal"); hh = np.where(ok)[0]; Q = []
for _ in range(40): p = np.arange(n_); p[hh] = rng.permutation(hh); Q.append(fit(w, e, F[p], s[p], ok)[:2])
Q = np.array(Q); ck(abs(Q[:, 0].mean()) < 3 * np.median(Q[:, 1]), f"forecasts handed to the wrong disc, 40 times: A = {Q[:,0].mean():+.4f}, scatter {Q[:,0].std():.4f}, stated {np.median(Q[:,1]):.4f}"); P(f"[{time.time()-t0:.0f} s] controls " + ("ALL PASS" if not BAD else f"{BAD} FAIL")); sys.exit(BAD > 0)
