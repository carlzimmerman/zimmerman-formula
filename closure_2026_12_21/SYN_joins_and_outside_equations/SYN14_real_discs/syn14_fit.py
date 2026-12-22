"""SYN14 step 5: measured warps against forecasts. python3 -B syn14_fit.py mock <foot> | real <foot> | mutate <foot>. Rules: ../FROZEN_CRITERIA_SYN14.md, sections 3 to 5. Information only; footings never pooled.
w1 = A F + b + noise; noise = Gaussian core (width free in four bins of angular size, plus measurement error, plus A^2 x spread of the draws) and wide outliers without signal. mock mode never prints the unflipped data against a forecast."""
import os, sys, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize
np.seterr(all="ignore"); HERE = os.path.dirname(os.path.abspath(__file__)); ED = os.path.join(HERE, *[".."] * 3, "_external_data", "syn14_warps"); mode, foot = sys.argv[1], sys.argv[2]; O = open(os.path.join(HERE, f"syn14_fit_{mode}_{foot}.out"), "w"); BAD = 0; t0 = time.time()
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
S = np.load(ED + "/sources.npz"); N = np.load(ED + "/measurement/measurement/new_w1.npz"); H = np.load(ED + "/catalogue/catalogue/warp_halos.npy"); I, own = S["rows"], S["own"]; Bn = np.load(ED + "/bend.npz"); FC = {r: np.load(ED + f"/fc_{r}.npz") for r in ("main", "bright", "far") if mode != "mock" or r == "main"}; cnt = S["cnt"][S["gid"][own]] if len(S["cnt"]) <= S["gid"].max() + 1 else S["cnt"][own]
CN = [("canonical", 8), ("alt", 8), ("canonical", 10), ("alt", 10)]; GEO = [(g, m) for g in (0.5, 1.0) for m in ("rigid", "live")]; th = Bn["th"]; bins = np.digitize(th, np.percentile(th, [25, 50, 75]))
def dA(run, n): z = FC[run]["dA"]; return z[:, :, CN.index((foot, n)) if run != "far" else ("canonical", "alt").index(foot)]            # [disc, draw, 3]
# what the halo can hold: largest mean pull of the cold halo on a round disc, times M_tot/M_cold
Rd = Bn["Rd"]; Mb = S["Mb"][own]; Vv, rs = 10 ** H[I, 9], 10 ** H[I, 11]; G_ = 4.30091e-6; M200 = Vv ** 3 / (10 * G_ * 0.07); R200 = G_ * M200 / Vv ** 2; x = np.geomspace(0.01, 20, 300); f = x ** -0.5 * (1 + x) ** -2.5 * x ** 3; m = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(np.log(x)))]) + f[0] / 2.5
top = np.array([np.max(np.interp(x * a, x * a, m) / np.interp(R, x * a, m) * Mh / ((x * a) ** 2 + (1.7 * d) ** 2)) for a, R, Mh, d in zip(rs, R200, M200, Rd)]) * G_ * 1e6 / 3.0857e19 * (1 + Mb / M200)                         # m/s^2
held = np.median(np.linalg.norm(dA("main", 8), axis=2), 1) < 0.5 * top
near = FC["main"]["near"]; close = near[:, 0] < np.maximum(60.0, 6 * th)
def data(band): return N[f"w1_mf_{band}"][I], N[f"w1_mf_err_{band}"][I]
LG = lambda r, v: -0.5 * (r * r / v + np.log(2 * np.pi * v))
def like(p, w, e2, F, s2, bn):
    A, b, fo, so = p[0], p[1] * 1e-4, 1 / (1 + math.exp(-p[2])), math.exp(p[3]); sg = np.exp(p[4:8])[bn]; r = w - b
    return np.logaddexp(math.log(1 - fo) + LG(r - A * F, sg ** 2 + e2 + A * A * s2), math.log(fo) + LG(r, so ** 2 + e2))
LO = [(-50, 50), (-20, 20), (-7, -0.7), (math.log(1.5e-3), math.log(0.1))] + [(math.log(1e-4), math.log(3e-3))] * 4
def fit(w, e, F, s, k=None, flips=0, rng=None):
    """A, error (likelihood), error (sign flips), centre of the flips, parameters"""
    k = np.ones(len(w), bool) if k is None else k; k = k & np.isfinite(w) & np.isfinite(e) & np.isfinite(F); w, e2, F, s2, bn = w[k], e[k] ** 2, F[k], s[k] ** 2, bins[k]; best = None
    for A0_ in (0.0, 1.0):                                       # two starts: the likelihood can have a second top at A near 1
        q = minimize(lambda p: -like(p, w, e2, F, s2, bn).sum(), np.array([A0_, 0, -2.5, math.log(4e-3)] + [math.log(7e-4)] * 4), method="L-BFGS-B", bounds=LO); best = q if best is None or q.fun < best.fun - 1e-6 else best
    p = best.x.copy(); g = lambda A: like(np.concatenate([[A], p[1:]]), w, e2, F, s2, bn); h = 0.02; L0 = g(p[0]).sum()
    for _ in range(12):                                           # step at which log L falls by about 1/2
        d = 2 * L0 - g(p[0] + h).sum() - g(p[0] - h).sum(); er = h / math.sqrt(max(d, 1e-9)); done = 0.6 < er / h < 1.6; h = min(max(er, 1e-5), 50)
        if done: break
    ef = cen = float("nan"); null = None
    if flips:
        U = np.linspace(-20, 20, 401) * er; Lp = np.array([g(a) for a in U]); Lm = np.array([like(np.concatenate([[a], p[1:]]), w, e2, -F, s2, bn) for a in U]); sg_ = rng.random((flips, len(w))) < 0.5; T = sg_ @ (Lp - Lm).T + Lm.sum(1)          # [flip, A]
        j = np.clip(np.argmax(T, 1), 1, len(U) - 2); r = np.arange(flips); a, b_, c = T[r, j - 1], T[r, j], T[r, j + 1]; null = U[j] + np.clip(np.nan_to_num(0.5 * (a - c) / (a - 2 * b_ + c)), -0.5, 0.5) * (U[1] - U[0]); ef, cen = float(null.std()), float(null.mean())
    return p[0], er, ef, cen, p
def fc(run, n, g, md, col=0): a = dA(run, n)[:, :, col] * Bn[f"{foot}|{g}|{md}"][:, None]; return a.mean(1), a.std(1), a
rng = np.random.default_rng(14); w, e = data("r")
P(f"SYN14 fit, {mode}, {foot}. {len(w)} discs; taken out because the halo could not hold them (median |dA| above half its largest pull): {np.sum(~held)}; close neighbour on the sky (inside 60 arcsec or 6 half-light radii): {close.sum()}; alone {np.sum(cnt==1)}, pairs to 4 {np.sum((cnt>1)&(cnt<5))}, groups of 5 or more {np.sum(cnt>=5)}")
P(f"largest pull of the cold halo on its disc (16, 50, 84) {np.percentile(top,[16,50,84])} m/s^2; |dA|, n 8, median over draws {np.percentile(np.median(np.linalg.norm(dA('main',8),axis=2),1),[16,50,84,99])}")
if mode == "mock":
    NM = 240; c0 = np.median(w)
    for n in (8, 10):
        for g, md in GEO:
            F, s, D = fc("main", n, g, md); P(f"n {n:2d} slope {g} {md:5s}: forecast w1 |F| (16, 50, 84, 99) {np.percentile(np.abs(F[held]),[16,50,84,99])}, spread of the draws {np.percentile(s[held],[16,50,84])}; part of the mean's variance that is only noise of 24 draws {np.mean(s[held]**2)/24/np.mean(F[held]**2):.3f}")
            for At in (0.0, 1.0):
                R = []
                for _ in range(NM):
                    y = (w - c0) * rng.choice([-1, 1], len(w)) + At * D[np.arange(len(w)), rng.integers(0, D.shape[1], len(w))]; R.append(fit(y, e, F, s, held)[:2])
                R = np.array(R); mA, sA, er = R[:, 0].mean(), R[:, 0].std(ddof=1), np.median(R[:, 1]); ck(abs(mA - At) < max(er, 3 * sA / NM ** 0.5) and 0.8 < sA / er < 1.2, f"   A put in {At:.0f}: back {mA:+.3f}, scatter {sA:.4f}, stated error {er:.4f} (ratio {sA/er:.2f}); 0.55/error {0.55/er:.1f} [{time.time()-t0:.0f} s]")
    P("ALL PASS: the real fit may be opened" if not BAD else f"{BAD} FAIL: mend before the real fit"); sys.exit(1 if BAD else 0)
if mode == "mutate": D = fc("main", 8, 0.5, "live")[2]; w = w + D[np.arange(len(w)), rng.integers(0, D.shape[1], len(w))]; P("MUTATE: signal A = 1 (n 8, slope 0.5, live) added to the measured warps")
Z, ZL = {}, {}
def line(tag, w_, e_, run, n, g, md, k, col=0, flips=1000):
    F, s, _ = fc(run, n, g, md, col); A, er, ef, cen, p = fit(w_, e_, F, s, k, flips, rng); E = max(er, ef) if flips else er
    P(f"   {tag:42s} n {n:2d} slope {g} {md:5s}: A = {A:+.4f} +- {E:.4f} (likelihood {er:.4f}, sign flips {ef:.4f} about {cen:+.4f}); A/error {A/E:+.1f}; (0.55 - A)/error {(0.55-A)/E:.1f}; {int((k & np.isfinite(w_)).sum())} discs"); 
    if tag == "all": ZL[n, g, md] = (A, er)
    return A, E, p
P("WORD FITS, r band, all held discs")
for n in (8, 10):
    for g, md in GEO: A, E, p = line("all", w, e, "main", n, g, md, held); Z[n, g, md] = (A, E)
P(f"   noise of the last fit: core widths by angular size {np.exp(p[4:8]).round(6)}, outliers {1/(1+math.exp(-p[2])):.3f} of width {math.exp(p[3]):.4f}, b {p[1]*1e-4:+.2e}")
def word(sub, Z_):
    Z = Z_; k = {n: min(sub, key=lambda q: (0.55 - Z[(n,) + q][0]) / Z[(n,) + q][1]) for n in (8, 10)}; z = [(0.55 - Z[(n,) + k[n]][0]) / Z[(n,) + k[n]][1] for n in (8, 10)]; pw = min(0.55 / Z[(n,) + k[n]][1] for n in (8, 10)); seen = all(Z[(n,) + k[n]][0] / Z[(n,) + k[n]][1] >= 5 and 0.55 <= Z[(n,) + k[n]][0] <= 1.8 for n in (8, 10))
    W_ = "SEEN" if seen else "NO POWER" if pw < 3 else "RULED OUT BY THE DISCS" if min(z) >= 5 else "STRAINED" if min(z) >= 3 else "NOT DECIDED"; return W_, k, z
W_, k, z = word(GEO, Z); Wr, Wl = word([q for q in GEO if q[1] == "rigid"], Z)[0], word([q for q in GEO if q[1] == "live"], Z)[0]
P(f"WORD {foot}: {W_}  (kindest case n 8 {k[8]}, n 10 {k[10]}; z {z[0]:.1f}, {z[1]:.1f}); rigid halo alone: {Wr}; live halo alone: {Wl}" + ("" if Wr == Wl else "  <- DEPENDS ON RIGID OR LIVE")); anyA = max(abs(a / b) for a, b in Z.values()); P(f"largest |A|/error in the eight fits {anyA:.1f}" + ("; something bends discs along the forecast" if anyA >= 3 else "; no sign of a bend along the forecast"))
P(f"the word if only the likelihood error counted (information): {word(GEO, ZL)[0]}"); g, md = k[8]; P(f"SUBSETS AND CONTROLS, kindest case for n 8 (slope {g}, {md}), then the rigid one")
for g_, m_ in dict.fromkeys([(g, md), (0.5, "rigid")]):
    a = lambda *q, **r: line(*q[:5], g_, m_, *q[5:], **r)
    a("alone", w, e, "main", 8, held & (cnt == 1)); a("pairs to 4", w, e, "main", 8, held & (cnt > 1) & (cnt < 5)); a("groups of 5 or more", w, e, "main", 8, held & (cnt >= 5))
    wi, ei = data("i"); oki = N["ok_i"][I]; a("i band", wi, ei, "main", 8, held & oki); a("no close neighbour on the sky", w, e, "main", 8, held & ~close); F = fc("main", 8, g_, m_)[0]; a("top 1 per cent of forecasts out", w, e, "main", 8, held & (np.abs(F) < np.percentile(np.abs(F[held]), 99))); a("also the discs not held", w, e, "main", 8, np.ones(len(w), bool))
    a("galaxies without a magnitude left out", w, e, "bright", 8, held); a("NO REACH LIMIT (no word)", w, e, "far", 0, held)
    A, E, _ = a("forecast along the disc (must be none)", w, e, "main", 8, held, col=1); ck(abs(A / E) < 3, "turned by 90 degrees: no signal")
    F, s, D = fc("main", 8, g_, m_); hh = np.where(held)[0]; R = []
    for _ in range(40): q = np.arange(len(w)); q[hh] = rng.permutation(hh); R.append(fit(w, e, F[q], s[q], held)[:2])
    R = np.array(R); ck(abs(R[:, 0].mean()) < 3 * R[:, 0].std() / 40 ** 0.5 + 1e-9 or abs(R[:, 0].mean()) < R[:, 0].std(), f"forecasts handed to the wrong disc, 40 times: A = {R[:,0].mean():+.4f}, scatter {R[:,0].std():.4f}, stated {np.median(R[:,1]):.4f}")
    # the same likelihood with the draws summed over one by one instead of a Gaussian spread (information)
    _, _, p = line("all, repeated for its noise", w, e, "main", 8, g_, m_, held, flips=0); ww, e2, DD, bn = w[held], e[held] ** 2, D[held], bins[held]; sg = np.exp(p[4:8])[bn]; fo, so, b = 1 / (1 + math.exp(-p[2])), math.exp(p[3]), p[1] * 1e-4; U = np.linspace(-1, 2, 601)
    LL = np.array([np.logaddexp(math.log(1 - fo) + np.logaddexp.reduce(LG((ww - b)[:, None] - u * DD, (sg ** 2 + e2)[:, None]), 1) - math.log(DD.shape[1]), math.log(fo) + LG(ww - b, so ** 2 + e2)).sum() for u in U]); j = int(np.argmax(LL)); up = U[LL > LL[j] - 0.5]; P(f"   draws summed one by one: A = {U[j]:+.3f} ({up.min():+.3f} to {up.max():+.3f}); log L(A = 0) - log L(0.55) = {LL[200]-LL[310]:+.1f}, - log L(1) = {LL[200]-LL[400]:+.1f}")
P(f"[{time.time()-t0:.0f} s]")
if mode == "mutate":
    rf = os.path.join(HERE, f"syn14_fit_real_{foot}.out"); w0 = [l for l in open(rf) if l.startswith("WORD " + foot)][0].split(": ")[1].split("  (")[0] if os.path.exists(rf) else "?"; P(f"MUTATE: word {W_}, real word {w0}: " + ("changed, exit 1" if W_ != w0 else "NOT CHANGED: the test is blind")); sys.exit(1 if W_ != w0 else 0)
P("controls ALL PASS" if not BAD else f"{BAD} controls FAIL"); sys.exit(1 if BAD else 0)
