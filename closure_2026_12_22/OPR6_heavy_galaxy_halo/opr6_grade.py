"""OPR6 step 4: python3 -B opr6_grade.py mocks | real | planted_wrong. Rules FROZEN_CRITERIA.md sections 4, 6, 7.
mocks: forecast and planted truths, no real profile read (its covariance is). real: the words. planted_wrong: the sabotage. -> opr6_mocks.out, opr6_grade.out / .json, opr6_planted_wrong.out"""
import os, sys, json, math
import numpy as np
from scipy.stats import chi2 as CHI2
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); B21 = os.path.join(REPO, "real_research", "data", "lensing_rar", "brouwer2021_rar"); MODE = sys.argv[1]; L = []
def P(s=""): print(s, flush=True); L.append(s)
Z = np.load(HERE + "/opr6_model.npz"); ESD, lm, GR = Z["ESD"], Z["lm"], Z["GRID"]; ARM = json.load(open(HERE + "/opr6_arms.json")); FT = ("canonical", "alt"); FLOOR = dict(canonical=2.28, alt=2.58); DG = np.round(np.arange(-0.6, 0.6001, 0.01), 2)
cv = np.loadtxt(B21 + "/Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt")
CC = (cv[:, 4] / cv[:, 6]).reshape(4, 4, 15, 15)[2:, 2:].transpose(0, 2, 1, 3).reshape(30, 30)                          # bins 3 and 4, 15 radii each
F3 = [np.loadtxt(f"{B21}/Fig-3_Lensing-rotation-curves_Massbin-{b}.txt") for b in (3, 4)]; assert np.allclose(np.sqrt(np.diag(CC)), np.concatenate([a[:, 3] / a[:, 4] for a in F3]), rtol=0.02)
PUB = (10.775, 10.953); DEFS = {"gate + 0.095": (10.868, 11.042), "gate + 0.095, early types + 0.15": (10.971, 11.161)}; I7 = np.concatenate([np.arange(7), 15 + np.arange(7)]); I9 = np.concatenate([np.arange(9), 15 + np.arange(9)])
def pred(i, mass, arm):
    """(mu_K, d, 30): ESD at log mass + d"""
    o = np.empty((len(GR), len(DG), 30))
    for b in (0, 1):
        w = (mass[b] + DG - lm[0]) / 0.01; n = np.clip(np.floor(w).astype(int), 0, len(lm) - 2); w = (w - n)[None, :, None]; o[:, :, 15 * b:15 * b + 15] = (1 - w) * ESD[i][:, n] + w * ESD[i][:, n + 1]
    if arm == "N": o += np.array([np.concatenate(ARM["N"][FT[i]][f"{m:g}"]) for m in GR])[:, None, :]
    if arm == "E": o += np.concatenate(ARM["E"][FT[i]])[None, None, :]
    return o
def lens(y, pr, ix, prior=0.2, scale=1.0):
    """chi2 and best d for each mu_K; y (..., 30)"""
    W = np.linalg.inv(np.linalg.cholesky(CC[np.ix_(ix, ix)])) / scale; m = pr[:, :, ix] @ W.T; q = np.asarray(y)[..., ix] @ W.T
    c = (q ** 2).sum(-1)[..., None, None] - 2 * np.tensordot(q, m, axes=(-1, -1)) + (m ** 2).sum(-1) + (DG / prior) ** 2; k = np.clip(np.argmin(c, -1), 1, len(DG) - 2)[..., None]; a, b, e = (np.take_along_axis(c, k + s, -1)[..., 0] for s in (-1, 0, 1)); h = np.clip(0.5 * (a - e) / (a - 2 * b + e), -1, 1)
    return b - 0.25 * (a - e) * h, DG[k[..., 0]] + 0.01 * h
S_ = json.load(open(HERE + "/opr6_sparc_s.json"))
def sp(f, src, key=None):
    """D_S for each mu_K from (A, s)"""
    o = [0.0]
    for m in GR[1:]: r = src[f][f"{m:g}"]; A, s = (r["out"][key] if key else (r.get("A", 0.0), r["s"])); o.append((1 - 2 * A) / s ** 2)
    return np.array(o)
FS = {f: np.array([0.0] + [1 / S_[f][f"{m:g}"]["s"] ** 2 for m in GR[1:]]) for f in FT}
zz = lambda T: np.sqrt(np.maximum(T - T.min(-1, keepdims=True), 0))
def word(f, T, Tf, p):
    """T and forecast Tf on the grid -> word, range"""
    V = GR >= FLOOR[f] - 1e-9; z, zf = zz(T), zz(Tf); tie = bool(np.any(np.abs(z[V] - 5) <= .05) or np.any(np.abs(z[V] - 3) <= .05)); lv = np.where(z >= 5.05, 2, np.where(z >= 3.05, 1, 0))
    if zf[V & (GR <= 6.3)].max() < 3: return "NO POWER", "", z, zf, tie
    if p is not None and p < 0.0027: return "CANNOT TELL", "best value fails the profile", z, zf, tie
    if (lv[V] == 2).all(): return "SHUT", "", z, zf, tie
    if (lv[V] >= 1).all(): return "STRAINED", "", z, zf, tie
    g, y, r = GR[V], z[V], []; fine = np.linspace(g[0], g[-1], 2000); ok = np.interp(fine, g, y) < 3; al = V & (lv == 0); r = f"{fine[ok].min():.2f} to {fine[ok].max():.2f}" + ("+" if ok[-1] else "") if ok.any() else "tie only"
    return "GAP LEFT" + (" [NO TEST THERE]" if (zf[al] < 3).all() else ""), r, z, zf, tie
if MODE == "mocks":
    rng = np.random.default_rng(20261222); LC = np.linalg.cholesky(CC)
    for i, f in enumerate(FT):
        pr = pred(i, PUB, "main"); y0 = pr[0, 60]; c, d = lens(y0, pr, I7); zf = zz(c + FS[f]); zl = zz(c); P(f"{f}: forecast if the truth is mu_K = 0, errors at which each value would be shut out, both data sets (lensing alone; SPARC alone); mass shift it hides behind")
        P("   " + "; ".join(f"{m:g}: {a:.1f} ({b:.1f}; {math.sqrt(e):.1f}) {q:+.2f}" for m, a, b, e, q in zip(GR[1:], zf[1:], zl[1:], FS[f][1:], d[1:])))
        for pl in (0.0, 2.5):
            j = int(np.argmin(abs(GR - pl))); dd = np.clip(rng.normal(0, .2, 400), -.6, .6); y = np.array([[np.interp(q, DG, pr[j, :, n]) for n in range(30)] for q in dd]) + rng.normal(size=(400, 30)) @ LC.T; T = lens(y, pr, I7)[0]; n = rng.normal(size=400); s = np.array([S_[f][f"{m:g}"]["s"] for m in GR[1:]]); jj = max(j - 1, 0); A = (s / s[jj] if pl else 0 * s)[None, :] + n[:, None] * s; T[:, 1:] += (1 - 2 * A) / s ** 2; z = zz(T); o = int(np.argmin(abs(GR - (2.5 if pl == 0 else 0)))); h = {v: np.mean(z[:, int(np.argmin(abs(GR - v)))] >= 3) for v in (3.5, 5, 6.3, 10)}
            own = np.mean(z[:, j] >= 3); P(f"   planted {pl:g}: puts {GR[o]:g} at 3 errors in {100*np.mean(z[:, o] >= 3):.1f} per cent, at 5 in {100*np.mean(z[:, o] >= 5):.1f}; the planted value itself at 3 in {100*own:.1f} ({'PASS' if own <= .02 else 'FAIL'}); at 3 or more: " + ", ".join(f"{v:g} in {100*x:.0f} per cent" for v, x in h.items()))
    open(HERE + "/opr6_mocks.out", "w").write("\n".join(L) + "\n"); sys.exit(0)
SR = json.load(open(HERE + "/opr6_sparc.json")); yR = np.concatenate([a[:, 1] / a[:, 4] for a in F3]); SAB = MODE == "planted_wrong"; RES = {}; AL = json.load(open(HERE + "/opr6_grade.json")) if SAB else None
for i, f in enumerate(FT):
    def run(ix=I7, prior=.2, mass=PUB, arm="main", src="LS", key=None, y=None, scale=1.0):
        pr = pred(i, mass, arm); c, d = lens(yR if y is None else y, pr, ix, prior, scale); cf, _ = lens(pr[0, 60], pr, ix, prior, scale); DS = sp(f, SR, key) if "S" in src else 0 * c; T = (c if "L" in src else 0) + DS; Tf = (cf if "L" in src else 0) + (FS[f] if "S" in src else 0); j = int(np.argmin(T)); p = float(CHI2.sf(c[j], len(ix))) if "L" in src else None
        return word(f, T, Tf, p) + (c, d, T, p, j)
    if SAB:
        pr = pred(i, PUB, "main"); pl = 9 if AL[f]["word"] == "SHUT" else 0; w = run(src="L", y=pr[pl, 60], scale=.1); P(f"{f}: planted profile of mu_K = {GR[pl]:g} with errors a tenth as large: {w[0]} {w[1]} (real: {AL[f]['word']}) {'CHANGED' if w[0] != AL[f]['word'] else 'NOT CHANGED'}; errors " + ", ".join(f"{m:g}: {q:.1f}" for m, q in zip(GR, w[2]))); RES[f] = w[0] != AL[f]["word"]; continue
    m = run(); arms = {a: run(arm=a) for a in "NE"}; kinds = {x[0].split(" [")[0] for x in (m, *arms.values())}; W = "CANNOT TELL" if {"SHUT", "GAP LEFT"} <= kinds else m[0]; P(f"=== {f}, floor {FLOOR[f]}"); P("mu_K | chi2 lensing (14 points) | p | mass shift d | T against mu_K = 0: lensing, SPARC, both | errors Z | forecast Zf")
    for j, g in enumerate(GR): P(f"  {g:5g} | {m[5][j]:6.2f} | {CHI2.sf(m[5][j], 14):.3g} | {m[6][j]:+.3f} | {m[5][j]-m[5][0]:+.2f}, {m[7][j]-m[5][j]:+.2f}, {m[7][j]-m[7][0]:+.2f} | {m[2][j]:.2f} | {m[3][j]:.2f}" + ("  V" if g >= FLOOR[f] - 1e-9 else ""))
    P(f"main arm: {m[0]} {m[1]}; best mu_K {GR[m[9]]:g}, p {m[8]:.3g}"); pr = pred(i, PUB, "main"); k0 = [np.array([np.interp(m[6][j], DG, pr[j, :, n]) for n in I7]) for j in (0, m[9])]
    P("  data over model at mu_K 0, own d | at the best: " + " | ".join(" ".join(f"{q:.2f}" for q in yR[I7] / k) for k in k0) + "   (errors, share of data: " + " ".join(f"{q:.2f}" for q in np.sqrt(np.diag(CC))[I7] / yR[I7]) + ")"); rows = {}
    for nm, kw in [("bin 3 alone", dict(ix=I7[:7])), ("bin 4 alone", dict(ix=I7[7:]))] + [(f"without bin {3+n//7} ring {n%7+1}", dict(ix=np.delete(I7, n))) for n in range(14)] + [(k, dict(mass=v)) for k, v in DEFS.items()] + [("mass prior 0.1 dex", dict(prior=.1)), ("arm N, neighbours", dict(arm="N")), ("arm E, layout outside", dict(arm="E")), ("lensing alone", dict(src="L")), ("SPARC alone", dict(src="S"))] + [(f"without {g[0]}", dict(key=g[0])) for g in SR[f]["6.3"]["each"]]: rows[nm] = run(**kw)
    info = {"INFO 9 rings": run(ix=I9), "INFO mass prior 0.3": run(prior=.3)}; bad = []; kk = lambda s: s.split(" [")[0]
    for nm, r in {**rows, **info}.items():
        ch = kk(r[0]) != kk(m[0]) and not nm.startswith("INFO"); bad += [nm] if ch else []
        if ch or not nm.startswith("without"): P(f"  {nm:34s} {r[0]} {r[1]} | best {GR[r[9]]:g}" + (f", p {r[8]:.2g}, d {r[6][r[9]]:+.2f}, d at 0 {r[6][0]:+.2f}" if r[8] is not None else "") + " | Z at 0, floor, 3.5, 6.3, 10: " + " ".join(f"{r[2][int(np.argmin(abs(GR-v)))]:.1f}" for v in (0, FLOOR[f], 3.5, 6.3, 10)) + " | forecast " + " ".join(f"{r[3][int(np.argmin(abs(GR-v)))]:.1f}" for v in (FLOOR[f], 3.5, 6.3, 10)) + ("   <- WORD CHANGES" if ch else ""))
    fr = bool(bad) or m[4]; P(f"WORD {f}: {W} {m[1]}" + (" [FRAGILE: " + ", ".join(bad + (["tie"] if m[4] else [])) + "]" if fr else "")); P(); RES[f] = dict(word=W, range=m[1], fragile=bad, tie=m[4], Z=m[2].tolist(), Zf=m[3].tolist(), chi2=m[5].tolist(), d=m[6].tolist(), T=m[7].tolist(), grid=GR.tolist())
if SAB: open(HERE + "/opr6_planted_wrong.out", "w").write("\n".join(L) + "\n"); sys.exit(1 if all(RES.values()) else 0)
json.dump(RES, open(HERE + "/opr6_grade.json", "w"), indent=0); open(HERE + "/opr6_grade.out", "w").write("\n".join(L) + "\n")
