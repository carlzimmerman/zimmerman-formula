#!/usr/bin/env python3
"""RBS1 known answers and twins; no real speed is read. nice -n 10 python3 -B rbs1_controls.py part (0..5) -> part files outside git; rbs1_controls.py join -> rbs1_controls.out
Mock floors: shares 0.10, 0.25, 0.40, 0.50 in the four rings, both colours. Planted s = the law's speed at N with the gamma the mock itself has."""
import json, glob; from rbs1_core import *
FT = np.array([.10, .25, .40, .50])
def mock(S, NX, rng):
    rk = np.clip(np.searchsorted(S["rg"], S["R"], side="right") - 1, 0, 3); red = S["red"][S["i"]]; V = Vh(S["lm"][S["i"]], "canonical"); s = np.zeros(len(rk)); nh = np.bincount(S["i"], minlength=len(S["ok"])); cw = cellw(S)[S["i"]] / nh[S["i"]]; tr = []
    gs = []
    for c, N in ((red, NX[0]), (~red, NX[1])): gs.append(float(gamma((np.bincount(rk[c], cw[c], 4) * (1 - FT))[None], S["rg"])[0]))
    for c, N, g in ((red, NX[0], gs[0]), (~red, NX[1], gs[1])): t = slaw_table(S["R"][c], S["lm"][S["i"]][c], cw[c] * (1 - FT[rk[c]]), "canonical"); s0 = float(np.exp(np.interp(np.log(N), np.log(NG), np.log([np.interp(g, GT, t[k]) for k in range(len(NG))])))); s[c] = s0; tr.append(s0)
    dv = rng.uniform(-S["W"], S["W"], len(rk)); sig = rng.random(len(rk)) > FT[rk]; v = rng.normal(0, 1, len(rk)) * s * V; bad = np.abs(v) >= S["W"]
    while bad.any(): v[bad] = rng.normal(0, 1, bad.sum()) * (s * V)[bad]; bad = np.abs(v) >= S["W"]
    return np.where(sig, v, dv), tr, gs
if sys.argv[1] != "join":
    pt = int(sys.argv[1]); c, p = load(), table(); S = sample(c, p); rng = np.random.default_rng(100 + pt); R = []
    for k in range(50):
        NX = (1.5, 1.5) if pt < 4 else (4.95, 1.5); dv, tr, gs = mock(S, NX, rng); m = measure(S, 100, rng, dv=dv); Nr, Nb, X, same = grade(m, "canonical"); R.append(dict(NX=NX, tr=tr, gs=gs, s=[float(m[q]["s"][0]) for q in ("red", "blue")], e=[float(m[q]["s"][1:].std()) for q in ("red", "blue")], g=[float(m[q]["g"][0]) for q in ("red", "blue")], N=[float(Nr[0]), float(Nb[0])], X=float(X[0]), eX=float(np.log(X[1:]).std()), word=word(X), same=same))
    json.dump(R, open(os.path.join(W_, f"ctl_{pt}.json"), "w")); sys.exit()
L = []; P = lambda s: (print(s), L.append(s)); R = sum((json.load(open(os.path.join(W_, f"ctl_{k}.json"))) for k in range(6)), []); T = [r for r in R if r["NX"][0] == r["NX"][1]]; Gt = [r for r in R if r["NX"][0] != r["NX"][1]]; ok = {}
P("RBS1 controls (no real speed read). kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); a = np.array([r["s"] for r in T]) / np.array([r["tr"] for r in T]); z = (np.array([r["s"] for r in T]) - np.array([r["tr"] for r in T])) / np.array([r["e"] for r in T]); cov = (np.abs(z) < 1).mean(0)
ok["KA1"] = bool(np.all(np.abs(a.mean(0) - 1) < .01) and np.all((cov > .6) & (cov < .76))); P(f"KA1 {len(T)} mocks: s found over planted, red / blue {a.mean(0).round(4).tolist()} (scatter {a.std(0).round(3).tolist()}); 1-sigma coverage {cov.round(2).tolist()} -> {'PASS' if ok['KA1'] else 'FAIL'}")
x = [np.abs(np.sqrt(Ftab(g, 0., True)[5:35]) * np.sqrt(g) - 1).max() for g in (1.8, 2., 2.5, 3.)]; ok["KA2"] = max(x) < .005; P(f"KA2 flat speed: V / sqrt(gamma) within {max(x):.1e} -> {'PASS' if ok['KA2'] else 'FAIL'}")
c, p, p2 = load(), table(), table(True); S = sample(c, p2, pb=p); rng = np.random.default_rng(5); M = draws(S, 200, rng); nh = np.bincount(S["i"], minlength=len(S["ok"])); rk = np.clip(np.searchsorted(S["rg"], S["R"], side="right") - 1, 0, 3); ok["KA3"] = True
for nm, q in (("red", S["red"][S["i"]]), ("blue", ~S["red"][S["i"]])):
    i = S["i"][q]; V = Vh(S["lm"][i], "canonical"); w = M[:, i] / nh[i]; f = profile(ratios(S["dv"][q] / V, V, S["W"], np.array([.7])), w, rk[q], 4)[1][:, 0]; t = (w[:, :, None] * (rk[q][None, :, None] == np.arange(4))).sum(1); g = ((1 - f) * t).sum(1) / t.sum(1); r = g[0] <= 3 * g[1:].std() + 1e-3; ok["KA3"] &= bool(r); P(f"KA3 hosts moved by +6000 km/s, {nm}: {len(i)} pairs, Gaussian share {g[0]:.3f} +- {g[1:].std():.3f} -> {'PASS' if r else 'FAIL'}")
for nm, Q, want in (("T (X = 1)", T, "NO SUCH GAP"), ("G (X = 3.3)", Gt, "GAP CONFIRMED")):
    sh = np.mean([r["word"].startswith(want) for r in Q]); ok["twin " + nm[0]] = bool(sh >= .8); P(f"twin {nm}: X found {np.median([r['X'] for r in Q]):.2f}, spread in log {np.std(np.log([r['X'] for r in Q])):.2f}, stated error {np.mean([r['eX'] for r in Q]):.2f}; reads {want} in {100 * sh:.0f} per cent -> {'bites' if sh >= .8 else 'WEAK TEST'}; one common gamma in {100 * np.mean([r['same'] for r in Q]):.0f} per cent")
P(f"checks {ok}"); open(os.path.join(HERE, "rbs1_controls.out"), "w").write("\n".join(L) + "\n"); json.dump({k: bool(v) for k, v in ok.items()}, open(os.path.join(HERE, "rbs1_checks.json"), "w"))
