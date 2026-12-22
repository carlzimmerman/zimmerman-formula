#!/usr/bin/env python3
"""GAP1 grading (FROZEN_CRITERIA.md, 525055b1b5; DEPARTURES.md). python3 -B gap1_grade.py [wide] [controls] -> gap1[_wide].json / .out ; with 'controls' only the known answers and twins are run and no lens signal is printed.
Adopts nothing. kappa = 1/2 FITTED. Footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; os.environ["OPENBLAS_NUM_THREADS"] = "2"
import numpy as np
from scipy.stats import chi2 as C2
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, HERE); from gap1_lib import *
CONLY = "controls" in sys.argv; FIL = "filled" in sys.argv; WIDE = "wide" in sys.argv or FIL; TG = "_filled" if FIL else "_wide" if WIDE else ""; Z = np.load(os.path.join(REPO, "_external_data", "gap1", f"gap1_sums{TG}.npz")); O, Or, NR = Z["O"], Z["Or"], int(Z["NR"]); mid, mD, mK, red, alone, app, patch, ur, z = (Z[k] for k in ("mid", "mD", "mK", "red", "alone", "app", "patch", "ur", "z")); NP = 40; OUT, RES = [], {}
def P(s): print(s, flush=True); OUT.append(s)
ww = O[:, 2]; wr = Or[:, 2]; RS = (O[:, 4].sum(0) / ww.sum(0)) * 1e3; LN = np.arange(-2, 2.501, 0.01); TAB = {(f, c): table(RS[:9], A0[f], c) for f in A0 for c in (1000., 3000.)}
def pp(x, sel, w): return np.array([np.bincount(patch[sel], x[sel, k] * w[sel], NP) for k in range(x.shape[1])]).T          # [patch, ring sub-bin]
def loo(a): return np.r_[a.sum(0)[None], a.sum(0)[None] - a]                                                             # row 0 all, rows 1.. leave one patch out
def rings(a, R=RINGS): return np.array([a[:, i:j].sum(1) for i, j in R]).T
class Samp:
    def __init__(s, sel, w=None, mass=None, sig=0, plant=None, R=RINGS):
        w = np.ones(len(mid)) if w is None else w; m = mid if mass is None else mass; s.n = int(sel.sum()); s.R = R; W = loo(pp(ww, sel, w)); Wr = loo(pp(wr, sel, w)); s.B = rings(W, R) / (rings(Wr, R) / NR)
        if plant is None: d = s.B * rings(loo(pp(O[:, sig], sel, w)), R) / rings(W, R) - rings(loo(pp(Or[:, sig], sel, w)), R) / rings(Wr, R)
        else: d = rings(loo(pp(O[:, 5 + plant[0]] + plant[1] * O[:, 1], sel, w)), R) / rings(W, R)
        s.d = d; j = d[1:]; s.C = (NP - 1) / NP * (j - j.mean(0)).T @ (j - j.mean(0)); s.sel, s.w, s.m = sel, w, m; s.mb = None
    def model(s, ft, cut=1000.):
        q = np.clip(((s.m[s.sel] - 9.5) / 0.02).astype(int), 0, 199); T = TAB[ft, cut]; g = 9.51 + 0.02 * np.arange(200); H = np.zeros((NP + 1, 9, 200)); p = patch[s.sel]
        for k in range(9): a = np.zeros((NP, 200)); np.add.at(a, (p, q), ww[s.sel, k] * s.w[s.sel]); H[:, k] = loo(a)
        X = np.array([[np.interp(g + l, LMG, T[:, k]) for k in range(9)] for l in LN])                                      # [N, sub, mass]
        M = np.einsum("pkm,nkm->pnk", H, X); return np.array([M[:, :, i:j].sum(2) / H[:, i:j].sum((1, 2))[:, None] for i, j in RINGS]).transpose(1, 2, 0)      # [jack, N, ring]
    def fit(s, ft, cut=1000.):
        M = s.model(ft, cut); Ci = np.linalg.inv(s.C) * (NP - 5) / (NP - 1); r = s.d[:, None, :] - M; c = np.einsum("pni,ij,pnj->pn", r, Ci, r); b = c.argmin(1); k = np.flatnonzero(c[0] <= c[0].min() + 4); lb = LN[b]
        return dict(logN=float(lb[0]), se=float(np.sqrt((NP - 1) / NP * np.sum((lb[1:] - lb[1:].mean()) ** 2))), lo=float(LN[k[0]]) - np.log10(1.1), hi=float(LN[k[-1]]) + np.log10(1.1), chi2=float(c[0].min()), jack=lb[1:], edge=bool(k[0] == 0 or k[-1] == len(LN) - 1))
L4 = np.log10(4)
def word(f): return "OFF THE LAW" if f["lo"] > L4 else "BELOW THE LAW" if f["hi"] < 0 else "ON THE LAW" if f["hi"] <= L4 else "CANNOT TELL"
vL = lambda lm, ft: (Gk * 10 ** lm * A0[ft] / KMS2) ** .25
bins = [(mid >= a) & (mid < b) for a, b in zip(MB[:-1], MB[1:])]
def part1(ft, plant=None):
    F = [Samp(b, plant=plant).fit(ft) if b.sum() >= 40 else None for b in bins]; w = [word(f) if f else "CANNOT TELL" for f in F]; dec = [i for i, x in enumerate(w) if x in ("ON THE LAW", "OFF THE LAW")]; on = [i for i in dec if w[i][:2] == "ON"]; off = [i for i in dec if w[i][:3] == "OFF"]
    if not dec: W = "NO VERDICT"
    elif not off: W = "NO FLIP IN REACH"
    elif 0 in off: W = "OFF ALREADY AT THE BOTTOM"
    elif on and dec[0] in on and max(on) < min(off): W = "FLIP SEEN"
    else: W = "NO VERDICT"
    rng = [vL(np.median(mid[bins[max(on)]]), ft), vL(np.median(mid[bins[min(off)]]) + L4, ft)] if W == "FLIP SEEN" else None; shape = "NOT READ"
    fi = [i for i, f in enumerate(F) if f and not f["edge"] and f["hi"] - f["lo"] < 1]
    if len(fi) >= 2:
        t = F[fi[-1]]["logN"] - F[fi[0]]["logN"]; se = np.hypot(F[fi[-1]]["se"], F[fi[0]]["se"]); st = np.diff([F[i]["logN"] for i in fi]) / t if t else np.zeros(1); shape = "NOT READ (rise below 3 sigma)" if t < 3 * se else "SHARP" if st.max() >= .7 else "GRADUAL" if st.max() < .5 else "BETWEEN"
    return F, w, W, rng, shape
def matched(a, b):
    e = np.arange(MB[0], MB[-1] + .05, .05); q = np.digitize(mid, e); ha, hb = (np.bincount(q[s], minlength=len(e) + 1).astype(float) for s in (a, b)); h = np.minimum(ha, hb); wa, wb = (np.where(x > 0, h / np.maximum(x, 1), 0.)[q] for x in (ha, hb)); return wa, wb
LOW, HIGH = mid < MB[3], mid >= MB[3]; br = app < (18.7 if WIDE else 18.2); PAIRS = [("red / blue, log M* 10.6 to 11.3", red & LOW, ~red & LOW), ("red / blue, above 11.3", red & HIGH, ~red & HIGH), ("company / alone, 10.6 to 11.3", ~alone & LOW & br, alone & LOW & br), ("company / alone, above 11.3", ~alone & HIGH & br, alone & HIGH & br)]
def part2(ft, plant=None):
    R = []
    for nm, a, b in PAIRS:
        if min(a.sum(), b.sum()) < 40: R.append(dict(pair=nm, n=[int(a.sum()), int(b.sum())], ratio=None)); continue
        wa, wb = matched(a, b); fa, fb = Samp(a, wa, plant=plant).fit(ft), Samp(b, wb, plant=plant).fit(ft); d = fa["logN"] - fb["logN"]; j = fa["jack"] - fb["jack"]; se = float(np.sqrt((NP - 1) / NP * np.sum((j - j.mean()) ** 2))); R.append(dict(pair=nm, n=[int(a.sum()), int(b.sum())], N=[10 ** fa["logN"], 10 ** fb["logN"]], ranges=[[10 ** f["lo"], 10 ** f["hi"]] for f in (fa, fb)], logratio=d, se=se, edge=fa["edge"] or fb["edge"], ratio=10 ** d))
    hit = [r["pair"] for r in R if r["ratio"] and abs(r["logratio"]) > 3 * r["se"] and abs(r["logratio"]) > np.log10(1.5)]; W = "NOT SPEED ALONE" if hit else "SPEED IS ENOUGH" if all(r["ratio"] and abs(r["logratio"]) + 2 * r["se"] <= np.log10(2) for r in R) else "CANNOT TELL"; return R, W, hit
# ---- known answers and twins
K1 = json.load(open(os.path.join(HERE, f"gap1_stage{TG}.json")))["KA1"]; ok = dict(KA1=K1["pass_"]); allm = np.ones(len(mid), bool); ka2 = []
for i, n in ((0, 1.), (1, 6.)):
    for b in bins[:4] + [allm]:
        s = Samp(b, plant=(i, 0.)); M = s.model("canonical")[0]; r = np.mean((s.d[0] - M) ** 2, 1); ka2.append(10 ** LN[r.argmin()] / n - 1)
ok["KA2"] = bool(np.max(np.abs(ka2)) <= .05); P(f"KA2 planted N = 1 and 6 come back within {np.max(np.abs(ka2)):.3f} (line 0.05): {ok['KA2']}")
v2 = np.sqrt(Gk * 1e6 * A0["canonical"] / KMS2); R_ = np.array([60., 100, 250]); k3 = np.max(np.abs(dsig_law(1e6, R_, A0["canonical"], 1e5, True, 6000) / (v2 / (4 * Gk * R_) / 1e6) - 1)); ok["KA3"] = bool(k3 <= .02); P(f"KA3 projection against v^2 / (4 G R): {k3:.4f} (line 0.02): {ok['KA3']}")
px = []
for b in bins:
    if b.sum() >= 40: s = Samp(b, sig=1); px.append(float(C2.sf(s.d[0] @ np.linalg.inv(s.C) @ s.d[0] * (NP - 5) / (NP - 1), 3)))
ok["KA4"] = bool(min(px) > .001); P(f"KA4 cross shear p per bin {np.round(px, 3)}: {ok['KA4']}")
F, w, W, rg, sh = part1("canonical", plant=(2, 1.)); ok["twin1"] = W == "FLIP SEEN" and sh == "SHARP"; P(f"twin 1 (N 1 below, 12 above 11.3, with the real noise): {W}, {sh}; N {[round(10 ** f['logN'], 2) if f else None for f in F]} -> {ok['twin1']}")
R, W, hit = part2("canonical", plant=(3, 1.)); ok["twin2"] = W == "NOT SPEED ALONE"; P(f"twin 2 (red 12, blue 1): {W} by {hit} -> {ok['twin2']}")
for i, b in enumerate(bins[:5]): s = Samp(b); P(f"  bin {MB[i]}-{MB[i + 1]}: lenses {s.n}, boost per ring {np.round(s.B[0], 3)}, error per ring {np.round(np.sqrt(np.diag(s.C)), 1)} Msun/pc^2, law at N 1 / 4 {np.round(s.model('canonical')[0][[200, 260]], 1).tolist()}")
P(f"checks {ok}"); RES["checks"] = ok
if CONLY: sys.exit(0)
if not all(ok.values()): P("a known answer or twin fails: NO VERDICT"); 
LN_ = np.load(os.path.join(REPO, "real_research", "data", "lensing_rar", "lr_lenses.npz")); KS = np.load(os.path.join(REPO, "real_research", "data", "lensing_rar", "ksy1_perlens_R.npz"))
for ft in A0:
    F, w, W, rg, sh = part1(ft); E = RES[ft] = dict(bins=[], part1=W, range=rg, shape=sh); P(f"\n[{ft}] PART 1: {W}{'' if not rg else f', between {rg[0]:.0f} and {rg[1]:.0f} km/s'}; shape {sh}")
    for i, f in enumerate(F):
        if not f: P(f"  log M* {MB[i]}-{MB[i + 1]}: {int(bins[i].sum())} lenses, CANNOT TELL"); E["bins"].append(None); continue
        b = bins[i]; alt = {("mass -0.15" if WIDE else "KiDS mass"): Samp(b, mass=mK).fit(ft), ("mass +0.15" if WIDE else "DESI mass"): Samp(b, mass=mD).fit(ft), "mid x 1.7": Samp(b, mass=mid + np.log10(1.7)).fit(ft), "3 Mpc cut": Samp(b).fit(ft, 3000.)}; fr = {k: word(v) for k, v in alt.items() if word(v) != w[i]}; m = np.median(mid[b])
        E["bins"].append(dict(M=[MB[i], MB[i + 1]], n=int(b.sum()), v_stars=vL(m, ft), v_at_4=vL(m + L4, ft), N=10 ** f["logN"], range=[10 ** f["lo"], 10 ** f["hi"]], se=f["se"], chi2=f["chi2"], word=w[i], fragile=fr, brackets={k: [10 ** v["logN"], 10 ** v["lo"], 10 ** v["hi"]] for k, v in alt.items()}))
        P(f"  log M* {MB[i]}-{MB[i + 1]} (n {b.sum()}, law speed {vL(m, ft):.0f} on stars, {vL(m + L4, ft):.0f} at N 4): N {10 ** f['logN']:.2f} [{10 ** f['lo']:.2f}, {10 ** f['hi']:.2f}] chi2 {f['chi2']:.1f}/2 -> {w[i]}{' [FRAGILE ' + str(fr) + ']' if fr else ''} | " + "; ".join(f"{k} {10 ** v['logN']:.2f}" for k, v in alt.items()))
    R, W2, hit = part2(ft); E["part2"] = W2; E["pairs"] = R; P(f"[{ft}] PART 2: {W2} {hit}")
    for r in R: P(f"  {r['pair']}: n {r['n']} " + ("too few" if r["ratio"] is None else f"N {r['N'][0]:.2f} [{r['ranges'][0][0]:.2f}, {r['ranges'][0][1]:.2f}] against {r['N'][1]:.2f} [{r['ranges'][1][0]:.2f}, {r['ranges'][1][1]:.2f}], ratio {r['ratio']:.2f}, {abs(r['logratio']) / r['se']:.1f} sigma{' (at grid edge)' if r['edge'] else ''}"))
    q = (LN_["logM"] >= 10.6) & (LN_["dec"] > -15); T = table(np.sqrt(KS["R_edges"][2:7] * KS["R_edges"][3:8]) * 1e3, A0[ft]); W_ = KS["WW"][q][:, 2:7]; d = KS["WGt"][q][:, 2:7].sum(0) / W_.sum(0) * float(KS["KG2SUN"]) - KS["RWGt"][q][:, 2:7].sum(0) / KS["RWW"][q][:, 2:7].sum(0) * float(KS["KG2SUN"]); lm = LN_["logM"][q]
    mod = np.array([[np.average([np.interp(x + l, LMG, T[:, k]) for x in np.arange(10.61, 11, .02)], weights=np.histogram(lm, np.arange(10.6, 11.01, .02))[0]) for k in range(5)] for l in LN]); r = np.sum(W_.sum(0) * (d - mod) ** 2, 1); P(f"[{ft}] KA5 KSY1's isolated lenses, log M* 10.6 to 11 (KiDS mass, n {q.sum()}): N {10 ** LN[r.argmin()]:.2f}"); E["KA5"] = 10 ** LN[r.argmin()]
json.dump(RES, open(os.path.join(HERE, f"gap1{TG}.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)); open(os.path.join(HERE, f"gap1{TG}.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED. Footings never pooled.\n")
