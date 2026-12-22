"""SDA1 step 4: SYN14's fit, SYN15's cut and lines, on forecasts with the three checks put in one by one and all at once. python3 -B sda1_fit.py mock|real|mutate <canonical|alt|usual>. Rules FROZEN_CRITERIA.md. mock never prints the unflipped data against a forecast. Information only; footings never pooled; 'usual' (a0 1.2e-10) has no vote."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); S15 = os.path.join(ROOT, "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN15_law_alone_bends"); X1 = os.path.join(ROOT, "_external_data", "sda1"); mode, foot = sys.argv[1], sys.argv[2]; base = "alt" if foot == "usual" else foot
src = open(S15 + "/syn15_fit.py").read().split('\nif mode == "mock":')[0].replace('open(os.path.join(HERE, f"syn15_fit_{mode}_{foot}.out"), "w")', 'open(os.devnull, "w")').replace("def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)", "def P(*a): pass"); sys.argv = ["x", "all", base]; G = {"__name__": "g", "__file__": S15 + "/syn15_fit.py"}; exec(compile(src, "fit15", "exec"), G)
np, fit, dA, data, ob, Rd, Mb, cnt, close, N, I, CS, q, ok, law3, med = (G[k] for k in ("np", "fit", "dA", "data", "ob", "Rd", "Mb", "cnt", "close", "N", "I", "CubicSpline", "q", "ok", "law3", "med")); import math, time; t0 = time.time()
from sda1_moving import table, mode_table, follow, TT, GYR, KPC; from sda1_laws import A0
a0 = A0[foot]; O = open(os.path.join(HERE, f"sda1_fit_{mode}_{foot}.out"), "w"); BAD = 0; HS = (0.1, 0.2, 0.3); LAWS = ("simple", "standard", "rar")
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok_, m):
    global BAD; P(("PASS " if ok_ else "FAIL ") + m); BAD += not ok_
CP = dict(np.load(os.path.join(HERE, "curve_pull.npz"))); keepc = lambda l: 1.0 if abs(float(CP[f"{l}|{foot}"]) / float(CP[f"simple|{foot}"]) - 1) < 0.03 else float(CP[f"{l}|{foot}"]) / float(CP[f"simple|{foot}"])
far = dA("far", 0)[:, :, 0].copy(); k0 = ok[0].copy()
if foot == "usual": s_ = float(CP["simple|usual"]); far *= s_; q = q * A0["alt"] / a0; y3 = q * (1 - 4 * math.exp(-3)) / 9; k0 = med[0] * s_ < 0.2 * 0.5 * (y3 + np.sqrt(y3 ** 2 + 4 * y3)) * a0
def bend(law, h, q_=None): QG, T = table(law, h); return -np.exp(CS(np.log(QG), np.log(-T[:, 0]))(np.log(np.clip(q if q_ is None else q_, QG[0], QG[-1])))) / a0 * ob
# check 1: histories
Z = [np.load(X1 + f"/hist_{k}.npz") for k in range(4)]; o = np.argsort(np.concatenate([z["idx"] for z in Z])); HG = np.concatenate([z["G"] for z in Z])[o].astype(float); assert HG.shape[0] == len(q); kap = float((HG[:, 1, :, -1] * far).sum() / (HG[:, 1, :, -1] ** 2).sum()); cor = float(np.corrcoef(HG[k0, 1, :, -1].ravel(), far[k0].ravel())[0, 1]); MV = {}
def moving(law, h, j, flat):
    """(answer of the rings now) - (settled answer), as a pull along the axis [disc, draw], m/s^2; modes of the curve's own rings"""
    if (law, h, j, flat) not in MV:
        QG, w2, c = mode_table(law, h); lq = np.log(np.clip(q, QG[0], QG[-1])); n = w2.shape[1]; W2 = np.exp([np.interp(lq, np.log(QG), np.log(w2[:, k])) for k in range(n)]); CK = np.array([np.interp(lq, np.log(QG), c[:, k]) for k in range(n)]); CK /= CK.sum(0); u = np.sqrt(a0 / (Rd * KPC)) * GYR; g = HG[:, j]
        MV[law, h, j, flat] = kap * (sum(CK[k][:, None] * follow(g, TT[1] - TT[0], (np.sqrt(W2[k]) * u)[:, None], flat) for k in range(n)) - g[..., -1])
    return MV[law, h, j, flat]
# check 2: AQUAL over QUMOND along the axis, by fifth of the forecast's size
Z = [np.load(X1 + f"/pull_{k}.npz") for k in range(6)]; o = np.argsort(np.concatenate([z["idx"] for z in Z])); PA, PQ = (np.concatenate([z[k] for z in Z])[o] for k in ("A", "Q")); F0 = np.abs((far * bend("simple", 0.2)[:, None]).mean(1)); R5 = np.percentile(F0[k0], [20, 40, 60, 80]); b5 = np.digitize(F0, R5); rt = PA[:, 0, 0] / PQ[:, 0, 0]; RM = np.array([np.nanmedian(rt[k0 & (b5 == b)]) for b in range(5)]); RS = np.array([0.5 * np.diff(np.nanpercentile(rt[k0 & (b5 == b)], [16, 84]))[0] for b in range(5)])
def fc(law="simple", h=0.1, mv=None, aq=False, q_=None, pl=1.0):
    a = far * keepc(law) * pl
    if mv: a = a + pl * moving(law, h, *mv)
    a = a * bend(law, h, q_)[:, None]; sr = 0.0
    if aq: a = a * RM[b5][:, None]; sr = RS[b5] / RM[b5]
    F = a.mean(1); return F, np.sqrt(a.std(1) ** 2 + (sr * F) ** 2), a, sr
rng = np.random.default_rng(22); w, e = data("r"); n1 = lambda v: np.round(v, 3)
P(f"SDA1 fit, {mode}, {foot} (a0 {a0:.4e}). {len(w)} discs, {int(k0.sum())} kept"); P(f"check 1: algebraic history now against SYN14's pull along the axis: scale {kap:.3f}, correlation {cor:.3f}")
for j, sp_ in ((0, 0.5), (1, 1.0), (2, 2.0)):
    for fl in (False, True): s0 = far + 0; d = moving("simple", 0.1, j, fl); P(f"   speeds x {sp_}, start {'flat' if fl else 'settled'}: moving over settled forecast, slope {float(((s0+d)*s0)[k0].sum()/(s0[k0]**2).sum()):.3f}; scatter of the change over the rms pull {float(np.sqrt((d[k0]**2).mean()/(s0[k0]**2).mean())):.3f}; sign turned for {np.mean(np.sign((s0+d).mean(1))!=np.sign(s0.mean(1))):.3f} of the discs")
P(f"check 2: AQUAL over QUMOND along the axis by fifth of the forecast: median {n1(RM)}, half of 16 to 84 {n1(RS)}; whole vector, median {np.nanmedian(np.linalg.norm(PA[:,0],axis=1)/np.linalg.norm(PQ[:,0],axis=1)):.3f}, 16 to 84 {n1(np.nanpercentile(np.linalg.norm(PA[:,0],axis=1)/np.linalg.norm(PQ[:,0],axis=1),[16,84]))}; alt a0 on {int(np.isfinite(PA[:,1,0]).sum())} discs, its ratio over canonical's: median {np.nanmedian((np.linalg.norm(PA[:,1],axis=1)/np.linalg.norm(PQ[:,1],axis=1))/(np.linalg.norm(PA[:,0],axis=1)/np.linalg.norm(PQ[:,0],axis=1))):.4f}")
for l in LAWS: P(f"check 3: {l}: bend per pull over the simple curve's, h 0.1 (16, 50, 84) {n1(np.percentile(bend(l,0.1)/bend('simple',0.1),[16,50,84]))}; neighbours' pull {float(CP[f'{l}|{foot}'])/float(CP[f'simple|{foot}']):.4f} of the simple curve's, factor used {keepc(l):.3f}")
if mode == "mock":
    c0 = np.median(w); n_ = len(w)
    for nm, kw in (("moving, flat start", dict(mv=(1, True))), ("AQUAL pulls", dict(aq=True)), ("all at once, flat start", dict(mv=(1, True), aq=True))):
        F, s, D, sr = fc(**kw)
        for At in (0.0, 1.0):
            R = np.array([fit((w - c0) * rng.choice([-1, 1], n_) + At * D[np.arange(n_), rng.integers(0, D.shape[1], n_)] * (1 + sr * rng.normal(size=n_)), e, F, s, k0)[:2] for _ in range(100)]); mA, sA, er = R[:, 0].mean(), R[:, 0].std(ddof=1), np.median(R[:, 1]); ck(abs(mA - At) < max(er, 3 * sA / 10) and 0.8 < sA / er < 1.2, f"{nm}: A put in {At:.0f}: back {mA:+.3f}, scatter {sA:.4f}, stated {er:.4f} (ratio {sA/er:.2f}); 0.55/error {0.55/er:.1f} [{time.time()-t0:.0f} s]")
    P("ALL PASS: the real fit may be opened" if not BAD else f"{BAD} FAIL: mend before the real fit"); sys.exit(1 if BAD else 0)
if mode == "mutate": D = fc()[2]; w = w + D[np.arange(len(w)), rng.integers(0, D.shape[1], len(w))]; P("MUTATE: the settled bend of size 1 added to the measured shapes")
def line(tag, w_=None, e_=None, k=None, show=True, col=None, **kw):
    F, s, _, _ = fc(**kw); k = k0 if k is None else k; A, er, ef, cen, p = fit(w if w_ is None else w_, e if e_ is None else e_, F, s, k, 1000, rng); E = max(er, ef)
    if show: P(f"   {tag}: A = {A:+.4f} +- {E:.4f} (likelihood {er:.4f}, flips {ef:.4f}); 0.55/error {0.55/E:.1f}; (0.55 - A)/error {(0.55-A)/E:.1f}; {int((k & np.isfinite(w if w_ is None else w_)).sum())} discs")
    return A, E
def word(Z): A, E = min(Z, key=lambda t: (0.55 - t[0]) / t[1]); z = (0.55 - A) / E; return ("SEEN" if A / E >= 5 and 0.55 <= A <= 1.8 else "NO POWER" if 0.55 / E < 3 else "RULED OUT" if z >= 5 else "STRAINED" if z >= 3 else "NOT DECIDED"), z, A, E
P("WORD FITS, r band, every thickness; the kindest counts"); W_ = {}; mvs = ((1, False), (1, True))
W_["SYN15 again (settled, simple)"] = word([line(f"settled, simple, h {h}", h=h) for h in HS]); W_["check 1, moving"] = word([line(f"moving, start {'flat' if m[1] else 'settled'}, h {h}", h=h, mv=m) for h in HS for m in mvs]); W_["check 2, AQUAL pulls"] = word([line(f"AQUAL pulls, h {h}", h=h, aq=True) for h in HS])
for l in LAWS[1:]: W_[f"check 3, {l}"] = word([line(f"{l}, h {h}", law=l, h=h) for h in HS])
for l in LAWS: W_[f"ALL AT ONCE, {l}"] = word([line(f"all at once, {l}, start {'flat' if m[1] else 'settled'}, h {h}", law=l, h=h, mv=m, aq=True) for h in HS for m in mvs])
for k, v in W_.items(): P(f"WORD {foot} | {k}: {v[0]}  (z {v[1]:.1f}; A {v[2]:+.3f} +- {v[3]:.3f})")
r = [W_[f"ALL AT ONCE, {l}"] for l in LAWS]; n = sum(x[0] == "RULED OUT" for x in r); LW = "STANDS" if n == 3 else "STANDS FOR SOME CURVES" if n else "WEAKENED" if any(x[0] == "STRAINED" for x in r) else "FALLS"
if mode == "mutate": r0 = [l for l in open(os.path.join(HERE, f"sda1_fit_real_{foot}.out")) if l.startswith(f"LANE WORD {foot}")][0].split(": ")[1].split(" [")[0].strip(); P(f"MUTATE: word {LW} ({r[0][0]}), real word {r0}: " + ("changed, exit 1" if LW != r0 else "NOT CHANGED: the test is blind")); sys.exit(1 if LW != r0 else 0)
P("STRESS, all at once, h 0.1, flat start"); frag = []; wi, ei = data("i")
for l in LAWS:
    kw = dict(law=l, h=0.1, mv=(1, True), aq=True); F = fc(**kw)[0]
    for tag, x in (("strongest 1 per cent out", dict(k=k0 & (np.abs(F) < np.percentile(np.abs(F[k0]), 99)))), ("i band", dict(w_=wi, e_=ei, k=k0 & N["ok_i"][I])), ("speeds x 2", dict(mv=(2, True)))): v = word([line(f"{l}, {tag}", **{**kw, **x})]); frag.append(v[0] != W_[f"ALL AT ONCE, {l}"][0])
P(f"LANE WORD {foot}: {LW}" + (" [FRAGILE]" if any(frag) else "") + ("  (no vote)" if foot == "usual" else "")); P("REPORTED (simple curve, all at once, h 0.1, flat start)"); kw = dict(h=0.1, mv=(1, True), aq=True)
for tag, x in (("speeds x 0.5", dict(mv=(0, True))), ("alone", dict(k=k0 & (cnt == 1))), ("pairs to 4", dict(k=k0 & (cnt > 1) & (cnt < 5))), ("groups of 5 or more", dict(k=k0 & (cnt >= 5))), ("no close neighbour on the sky", dict(k=k0 & ~close)), ("strongest 10 per cent out", dict(k=k0 & (np.abs(fc(**kw)[0]) < np.percentile(np.abs(fc(**kw)[0][k0]), 90)))), ("discs 0.6 times as large", dict(q_=q / 0.36)), ("masses x 2, pulls as they are", dict(q_=q * 2)), ("size 0.6, mass 2 and pull 0.7 together", dict(q_=q * 2 / 0.36, pl=0.7)), ("pulls x 0.5", dict(pl=0.5))): line(tag, **{**kw, **x})
F, s, _, _ = fc(**kw); hh = np.where(k0)[0]; R = []
for _ in range(40): p = np.arange(len(w)); p[hh] = rng.permutation(hh); R.append(fit(w, e, F[p], s[p], k0)[:2])
R = np.array(R); ck(abs(R[:, 0].mean()) < R[:, 0].std(), f"forecasts handed to the wrong disc, 40 times: A = {R[:,0].mean():+.4f}, scatter {R[:,0].std():.4f}, stated {np.median(R[:,1]):.4f}")
P(f"[{time.time()-t0:.0f} s]"); P("controls ALL PASS" if not BAD else f"{BAD} controls FAIL"); sys.exit(1 if BAD else 0)
