"""SDA1 addendum: the fit of sda1_fit.py with R_d = TH50/k(h), k from sda1_size.out, the measurement's window 3 TH50 in the forecast, and chance errors in the word. python3 -B sda1_fit2.py mock|real|mutate <canonical|alt|usual>. Rules FROZEN_CRITERIA_ADDENDUM.md. mock never prints the unflipped data against a forecast. Information only; footings never pooled; 'usual' has no vote."""
import sys, os, re
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); S15 = os.path.join(ROOT, "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN15_law_alone_bends"); X1 = os.path.join(ROOT, "_external_data", "sda1"); mode, foot = sys.argv[1], sys.argv[2]; base = "alt" if foot == "usual" else foot
src = open(S15 + "/syn15_fit.py").read().split('\nif mode == "mock":')[0].replace('open(os.path.join(HERE, f"syn15_fit_{mode}_{foot}.out"), "w")', 'open(os.devnull, "w")').replace("def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)", "def P(*a): pass"); sys.argv = ["x", "all", base]; G = {"__name__": "g", "__file__": S15 + "/syn15_fit.py"}; exec(compile(src, "fit15", "exec"), G)
np, fit, dA, data, ob, Mb, cnt, close, N, I, CS, med, like, bins = (G[k] for k in ("np", "fit", "dA", "data", "ob", "Mb", "cnt", "close", "N", "I", "CubicSpline", "med", "like", "bins")); import math, time; from scipy.optimize import minimize; t0 = time.time()
from sda1_moving import table, modes, follow, TT, GYR, KPC; from sda1_laws import A0; from sda1_ring import r15
a0 = A0[foot]; O = open(os.path.join(HERE, f"sda1_fit2_{mode}_{foot}.out"), "w"); BAD = 0; HS = (0.1, 0.2, 0.3); LAWS = ("simple", "standard", "rar")
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok_, m):
    global BAD; P(("PASS " if ok_ else "FAIL ") + m); BAD += not ok_
KAP = {h: float(re.search(rf"blur sigma 0\.14, height {h}: half-light semi-major axis ([0-9.]+)", open(os.path.join(HERE, "sda1_size.out")).read()).group(1)) for h in HS}
CP = dict(np.load(os.path.join(HERE, "curve_pull.npz"))); keepc = lambda l: 1.0 if abs(float(CP[f"{l}|{foot}"]) / float(CP[f"simple|{foot}"]) - 1) < 0.03 else float(CP[f"{l}|{foot}"]) / float(CP[f"simple|{foot}"])
far = dA("far", 0)[:, :, 0].copy(); us = float(CP["simple|usual"]) if foot == "usual" else 1.0; far *= us
Re = G["Rd"] * 0.941; q1 = 6.6743e-11 * 1.98892e30 * Mb / (Re * KPC) ** 2 / a0                                  # TH50 in kpc; q if R_d were TH50
Q = lambda h, sz=1.0, ms=1.0: q1 * (KAP[h] / sz) ** 2 * ms
def keep(h): y3 = Q(h) * (1 - 4 * math.exp(-3)) / 9; return med[0] * us < 0.2 * 0.5 * (y3 + np.sqrt(y3 ** 2 + 4 * y3)) * a0
K0 = {h: keep(h) for h in HS}
def wv(k):
    """SYN15's projection and filter with the window 3 k R_d"""
    LX = 3 * k; xx = np.linspace(-LX, LX, 201); yy = np.linspace(-14, 14, 1401); R = np.sqrt(xx[:, None] ** 2 + yy ** 2); wl = np.exp(-R); Ix = wl.sum(1); wl /= Ix[:, None]; w_ = np.sqrt(Ix / Ix.max()); X_ = np.stack([np.ones_like(xx), xx, np.sqrt(np.abs(xx))], 1) * w_[:, None]; return 0.5 * LX ** -0.5 / 3.75 * ((np.linalg.pinv(X_)[2] * w_) @ np.einsum("jxy,xy->xj", r15.sd.basis(R), wl))
MT = {}
def tab(law, h, k):
    if (law, h, k) not in MT:
        QG, T = table(law, h); W = wv(k); R = [modes(t, W) for t in T]; n = min(len(r[0]) for r in R); MT[law, h, k] = (QG, np.array([r[2] for r in R]), np.array([r[0][:n] for r in R]), np.array([r[1][:n] / r[1][:n].sum() for r in R]))
    return MT[law, h, k]
def bend(law, h, sz=1.0, ms=1.0): QG, B, _, _ = tab(law, h, KAP[h] / sz); return -np.exp(CS(np.log(QG), np.log(-B))(np.log(np.clip(Q(h, sz, ms), QG[0], QG[-1])))) / a0 * ob
Z = [np.load(X1 + f"/hist_{k}.npz") for k in range(4)]; o = np.argsort(np.concatenate([z["idx"] for z in Z])); HG = np.concatenate([z["G"] for z in Z])[o].astype(float); assert HG.shape[0] == len(q1); kap = float((HG[:, 1, :, -1] * far).sum() / (HG[:, 1, :, -1] ** 2).sum()); MV = {}
def moving(law, h, j, flat, sz=1.0, ms=1.0):
    key = (law, h, j, flat, sz, ms)
    if key not in MV:
        QG, _, w2, c = tab(law, h, KAP[h] / sz); lq = np.log(np.clip(Q(h, sz, ms), QG[0], QG[-1])); n = w2.shape[1]; W2 = np.exp([np.interp(lq, np.log(QG), np.log(w2[:, k])) for k in range(n)]); CK = np.array([np.interp(lq, np.log(QG), c[:, k]) for k in range(n)]); CK /= CK.sum(0); u = np.sqrt(a0 / (Re / KAP[h] * sz * KPC)) * GYR; g = HG[:, j]
        MV[key] = kap * (sum(CK[k][:, None] * follow(g, TT[1] - TT[0], (np.sqrt(W2[k]) * u)[:, None], flat) for k in range(n)) - g[..., -1])
    return MV[key]
Z = [np.load(X1 + f"/pull_{k}.npz") for k in range(6)]; o = np.argsort(np.concatenate([z["idx"] for z in Z])); PA, PQ = (np.concatenate([z[k] for z in Z])[o] for k in ("A", "Q")); F0 = np.abs((far * bend("simple", 0.2)[:, None]).mean(1)); b5 = np.digitize(F0, np.percentile(F0[K0[0.2]], [20, 40, 60, 80])); rt = PA[:, 0, 0] / PQ[:, 0, 0]; RM = np.array([np.nanmedian(rt[K0[0.2] & (b5 == b)]) for b in range(5)]); RS = np.array([0.5 * np.diff(np.nanpercentile(rt[K0[0.2] & (b5 == b)], [16, 84]))[0] for b in range(5)])
def fc(law="simple", h=0.1, mv=None, aq=False, pl=1.0, sz=1.0, ms=1.0):
    a = far * keepc(law)
    if mv: a = a + moving(law, h, *mv, sz, ms)
    a = pl * a * bend(law, h, sz, ms)[:, None]; sr = 0.0
    if aq: a = a * RM[b5][:, None]; sr = RS[b5] / RM[b5]
    F = a.mean(1); return F, np.sqrt(a.std(1) ** 2 + (sr * F) ** 2), a, sr
bins = np.digitize(F0, np.percentile(F0[K0[0.2]], [75, 95, 99])); G["g"]["bins"] = bins                       # noise widths by strength of the forecast, not by angular size (addendum, item 6)
rng = np.random.default_rng(23); w, e = data("r"); n1 = lambda v: np.round(v, 3); pc = lambda v: np.percentile(v, [16, 50, 84]).round(2)
if __name__ in ("__main__", "run"):
    P(f"SDA1 corrected fit, {mode}, {foot} (a0 {a0:.4e}). {len(w)} discs; TH50 over R_d {KAP}; kept {[int(K0[h].sum()) for h in HS]} for heights {HS}")
    for h in HS: P(f"height {h}: R_d (16, 50, 84) {pc(Re / KAP[h])} kpc, q {pc(Q(h))}; corrected bend per pull over the first fit's {pc(bend('simple', h) / G['BA'][h] * a0 / A0[base])}")
    for h in HS:
        k0 = K0[h]; d = moving("simple", h, 1, True); P(f"moving over settled, start flat, h {h}: slope {float(((far+d)*far)[k0].sum()/(far[k0]**2).sum()):.3f}; sign turned for {np.mean(np.sign((far+d).mean(1))!=np.sign(far.mean(1))):.3f} of the discs")
    P(f"AQUAL over QUMOND along the axis by fifth of the forecast: median {n1(RM)}, half of 16 to 84 {n1(RS)}")
    for l in LAWS: P(f"{l}: bend per pull over the simple curve's, h 0.2 (16, 50, 84) {n1(np.percentile(bend(l,0.2)/bend('simple',0.2),[16,50,84]))}")
    if mode == "mock":
        c0 = np.median(w); n_ = len(w); F, s, D, sr = fc(h=0.2, mv=(1, True), aq=True); P(f"|forecast w1| (16, 50, 84, 99) {np.percentile(np.abs(F[K0[0.2]]),[16,50,84,99])}")
        for At in (0.0, 1.0):
            R = np.array([fit((w - c0) * rng.choice([-1, 1], n_) + At * D[np.arange(n_), rng.integers(0, D.shape[1], n_)] * (1 + sr * rng.normal(size=n_)), e, F, s, K0[0.2])[:2] for _ in range(100)]); mA, sA, er = R[:, 0].mean(), R[:, 0].std(ddof=1), np.median(R[:, 1]); ck(abs(mA - At) < max(er, 3 * sA / 10) and 0.8 < sA / er < 1.2, f"all at once, h 0.2, flat start: A put in {At:.0f}: back {mA:+.3f}, scatter {sA:.4f}, stated {er:.4f} (ratio {sA/er:.2f}); 0.55/error {0.55/er:.1f} [{time.time()-t0:.0f} s]")
        P("ALL PASS: the corrected real fit may be opened" if not BAD else f"{BAD} FAIL: mend before the real fit"); sys.exit(1 if BAD else 0)
    LAM = float(re.search(r"FACTOR ([0-9.]+)", open(os.path.join(HERE, "sda1_scatter2.out")).read()).group(1)); LOW = 0.55 * LAM
    if mode == "mutate": D = fc(h=0.2)[2]; w = w + D[np.arange(len(w)), rng.integers(0, D.shape[1], len(w))]; P("MUTATE: the settled bend of size 1 (h 0.2) added to the measured shapes")
    def line(tag, w_=None, e_=None, k=None, **kw):
        F, s, _, _ = fc(**kw); k = K0[kw.get("h", 0.1)] if k is None else k; A, er, ef, cen, p = fit(w if w_ is None else w_, e if e_ is None else e_, F, s, k, 1000, rng); E = max(er, ef); P(f"   {tag}: A = {A:+.4f} +- {E:.4f} (likelihood {er:.4f}, flips {ef:.4f}); (0.55 - A)/error {(0.55-A)/E:.1f}; ({LOW:.2f} - A)/error {(LOW-A)/E:.1f}; A below {A+5*E:.2f} at 5 errors; {int((k & np.isfinite(w if w_ is None else w_)).sum())} discs"); return A, E, kw
    def one(Z, T): A, E, kw = min(Z, key=lambda t: (T - t[0]) / t[1]); z = (T - A) / E; return ("SEEN" if A / E >= 5 and T <= A <= 1.8 else "NO POWER" if T / E < 3 else "RULED OUT" if z >= 5 else "STRAINED" if z >= 3 else "NOT DECIDED"), z, A, E, kw
    RANK = ["SEEN", "NOT DECIDED", "NO POWER", "STRAINED", "RULED OUT"]; W_ = {}; mvs = ((1, False), (1, True)); nm = lambda m: "flat" if m[1] else "settled"
    P(f"FITS, r band, every height; the kindest counts. Least allowed value 0.55, and {LOW:.3f} with chance errors (factor {LAM})")
    def grade(tag, Z): W_[tag] = a, b = one(Z, 0.55), one(Z, LOW); P(f"WORD {foot} | {tag}: {a[0]} (z {a[1]:.1f}; A {a[2]:+.3f} +- {a[3]:.3f}); with chance errors {b[0]} (z {b[1]:.1f}; below {max(t[0]+5*t[1] for t in Z):.2f} at 5 errors)")
    grade("settled, borrowed pull, simple", [line(f"settled, simple, h {h}", h=h) for h in HS])
    if mode == "real": grade("neighbours move, simple", [line(f"moving, start {nm(m)}, h {h}", h=h, mv=m) for h in HS for m in mvs]); grade("AQUAL pulls, simple", [line(f"AQUAL pulls, h {h}", h=h, aq=True) for h in HS])
    for l in LAWS: grade(f"ALL AT ONCE, {l}", [line(f"all at once, {l}, start {nm(m)}, h {h}", law=l, h=h, mv=m, aq=True) for h in HS for m in mvs])
    r = [min(W_[f"ALL AT ONCE, {l}"][j][0] for j in (0, 1)) if False else min((W_[f"ALL AT ONCE, {l}"][j][0] for j in (0, 1)), key=RANK.index) for l in LAWS]; n = r.count("RULED OUT"); LW = "STANDS" if n == 3 else "STANDS FOR SOME CURVES" if n else "WEAKENED" if "STRAINED" in r else "FALLS"
    if mode == "mutate": r0 = [l for l in open(os.path.join(HERE, f"sda1_fit2_real_{foot}.out")) if l.startswith(f"LANE WORD {foot}")][0].split(": ")[1].split(" [")[0].strip(); P(f"MUTATE: word {LW} ({r[0]}), real word {r0}: " + ("changed, exit 1" if LW != r0 else "NOT CHANGED: the test is blind")); sys.exit(1 if LW != r0 else 0)
    best = W_["ALL AT ONCE, simple"][1][4]; hb, mb = best["h"], best["mv"]; kb = K0[hb]; P(f"STRESS, all at once, at the simple curve's kindest case: h {hb}, start {nm(mb)}"); frag = []; wi, ei = data("i")
    for l in LAWS:
        kw = dict(law=l, h=hb, mv=mb, aq=True); F = fc(**kw)[0]
        for tag, x in (("strongest 1 per cent out", dict(k=kb & (np.abs(F) < np.percentile(np.abs(F[kb]), 99)))), ("i band", dict(w_=wi, e_=ei, k=kb & N["ok_i"][I])), ("speeds x 2", dict(mv=(2, mb[1])))): z = [line(f"{l}, {tag}", **{**kw, **x})]; frag.append(min(one(z, 0.55)[0], one(z, LOW)[0], key=RANK.index) != r[LAWS.index(l)])
    P(f"LANE WORD {foot}: {LW}" + (" [FRAGILE]" if any(frag) else "") + ("  (no vote)" if foot == "usual" else "")); P("REPORTED (simple curve, all at once, same case)"); kw = dict(h=hb, mv=mb, aq=True); F, s, _, _ = fc(**kw)
    for tag, x in (("alone", dict(k=kb & (cnt == 1))), ("pairs to 4", dict(k=kb & (cnt > 1) & (cnt < 5))), ("groups of 5 or more", dict(k=kb & (cnt >= 5))), ("no close neighbour on the sky", dict(k=kb & ~close)), ("strongest 10 per cent out", dict(k=kb & (np.abs(F) < np.percentile(np.abs(F[kb]), 90)))), ("discs 0.8 times as large again", dict(sz=0.8)), ("own mass x 2", dict(ms=2.0)), ("pulls x 0.7", dict(pl=0.7)), ("pulls x 0.5", dict(pl=0.5)), ("size 0.8, own mass 2 and pull 0.7 together", dict(sz=0.8, ms=2.0, pl=0.7))): line(tag, **{**kw, **x})
    A, er, ef, cen, p = fit(w, e, F, s, kb); k = kb & np.isfinite(w) & np.isfinite(e); a_ = (w[k], e[k] ** 2, F[k], s[k] ** 2, bins[k]); g_ = lambda A: like(np.concatenate([[A], p[1:]]), *a_); d = 2 * g_(A) - g_(A + er) - g_(A - er); o = np.argsort(-np.abs(F[k])); cs = np.cumsum(d[o]) / d.sum(); P(f"weight carried by the strongest tenth of the forecasts {cs[len(cs)//10]:.2f}, by the strongest half {cs[len(cs)//2]:.2f}; weighted medians: q {np.interp(0.5, *(lambda o2: (np.cumsum(d[o2])/d.sum(), Q(hb)[k][o2]))(np.argsort(Q(hb)[k]))):.2f}, R_d {np.interp(0.5, *(lambda o2: (np.cumsum(d[o2])/d.sum(), (Re/KAP[hb])[k][o2]))(np.argsort(Re[k]))):.1f} kpc")
    LO = G["g"]["LO"]
    def blind(A): f = lambda p_: -(np.logaddexp(like(np.concatenate([[A], p_]), *a_), like(np.concatenate([[-A], p_]), *a_)) - math.log(2)).sum(); return min(minimize(f, p[1:], method="L-BFGS-B", bounds=LO[1:]).fun, minimize(f, np.array([0, -2.5, math.log(4e-3)] + [math.log(7e-4)] * 4), method="L-BFGS-B", bounds=LO[1:]).fun)
    b0 = blind(0.0); P("no signs used (every disc may bend either way): 2 dlnL against A = 0: " + ", ".join(f"at {A:.2f} {2*(blind(A)-b0):.1f}" for A in (LOW, 0.55, 1.0)))
    hh = np.where(kb)[0]; R = []
    for _ in range(40): pm = np.arange(len(w)); pm[hh] = rng.permutation(hh); R.append(fit(w, e, F[pm], s[pm], kb)[:2])
    R = np.array(R); ck(abs(R[:, 0].mean()) < R[:, 0].std(), f"forecasts handed to the wrong disc, 40 times: A = {R[:,0].mean():+.4f}, scatter {R[:,0].std():.4f}, stated {np.median(R[:,1]):.4f}"); P(f"[{time.time()-t0:.0f} s]"); P("controls ALL PASS" if not BAD else f"{BAD} controls FAIL"); sys.exit(1 if BAD else 0)
