"""SDA1, added after the word: how far do random errors in the forecast pull A toward zero by themselves? The tables are taken as the truth (one draw of the depths); a made-up observer sees them with errors, averages the other 7 draws, and A is the slope of the true bend on the observer's forecast. 400 discs (seed 2), QUMOND pulls, canonical, thickness 0.1. python3 -B sda1_scatter.py <part> <parts> ; join <parts>. Reads no measured warp."""
from sda1_neigh import *; import time
OUT = os.path.join(ROOT, "_external_data", "sda1"); pick = np.sort(np.random.default_rng(2).choice(len(own), 400, replace=False)); SM, SO, SR, MISS = 0.3, 0.2, 0.1, 0.3
if sys.argv[1] == "join":
    from sda1_moving import table; from scipy.interpolate import CubicSpline; n = int(sys.argv[2]); Z = [np.load(OUT + f"/scatter_{k}.npz") for k in range(n)]; I = np.concatenate([z["idx"] for z in Z]); D = np.concatenate([z["D"] for z in Z]); O = open(os.path.join(HERE, "sda1_scatter.out"), "w")
    def P(*a): print(*a); print(*a, file=O)
    B_ = np.load(ED + "/bend.npz"); a0 = 9.3603e-11; Rd = B_["Rd"][I]; M = np.concatenate([z["M"] for z in Z]); q = 6.6743e-11 * 1.98892e30 * M / (a0 * (Rd * 3.0856775814913673e19) ** 2); QG, T = table("simple", 0.1); cs = CubicSpline(np.log(QG), np.log(-T[:, 0])); b = lambda q: np.exp(cs(np.log(np.clip(q, QG[0], QG[-1])))); ob = B_["ob"][I]
    tr = np.load(ED + "/fc_far.npz")["dA"][I][:, :, 0, 0]; rng = np.random.default_rng(9); f1, f2 = 10 ** (SO * rng.normal(size=len(I))), 10 ** (SR * rng.normal(size=len(I))); y3 = q * (1 - 4 * np.exp(-3)) / 9; ok = np.median(np.linalg.norm(np.load(ED + "/fc_far.npz")["dA"][I][:, :, 0], axis=2), 1) < 0.2 * 0.5 * (y3 + np.sqrt(y3 ** 2 + 4 * y3)) * a0; P(f"{ok.sum()} of {len(I)} discs pass the fit's cut. Errors put in: neighbours' masses {SM} dex each, the disc's own mass {SO} dex, its size {SR} dex, {MISS:.0%} of the neighbours missing")
    def lam(obs, bo):
        t, f = [], []
        for d in range(ND): t.append(tr[:, d] * b(q) * ob); f.append(np.delete(obs, d, 1).mean(1) * bo * ob)
        t, f = np.array(t)[:, ok], np.array(f)[:, ok]; s = (t * f).sum() / (f * f).sum(); bs = [(lambda j: (t[:, j] * f[:, j]).sum() / (f[:, j] ** 2).sum())(rng.integers(0, t.shape[1], t.shape[1])) for _ in range(500)]; return s, np.std(bs)
    R = {}
    for nm, o, bo in (("depths alone (the draws)", tr, b(q)), ("+ neighbours' masses", D[:, 0], b(q)), ("+ missing galaxies", D[:, 1], b(q)), ("+ own mass and size: all together", D[:, 1], b(q * f1 / f2 ** 2))): R[nm] = lam(o, bo); P(f"{nm}: a true A of 1 is found as {R[nm][0]:.2f} +- {R[nm][1]:.2f}")
    L = R["+ own mass and size: all together"][0]
    for foot in ("canonical", "alt"):
        for l in ("simple", "standard", "rar"): w = [x for x in open(os.path.join(HERE, f"sda1_fit_real_{foot}.out")) if x.startswith(f"WORD {foot} | ALL AT ONCE, {l}")][0]; A, E = [float(x) for x in w.split("A ")[-1].rstrip(")\n").split(" +- ")]; P(f"{foot}, {l}: least allowed value 0.55 x {L:.2f} = {0.55*L:.2f}; errors from it {(0.55*L-A)/E:.1f}")
        w = [x for x in open(os.path.join(HERE, f"sda1_fit_real_{foot}.out")) if "size 0.6, mass 2 and pull 0.7 together" in x][0]; A, E = float(w.split("A = ")[1].split()[0]), float(w.split("+- ")[1].split()[0]); P(f"{foot}, pile-up of size 0.6, mass 2, pull 0.7: errors from {0.55*L:.2f}: {(0.55*L-A)/E:.1f}")
    sys.exit(0)
if sys.argv[1] == "join2":
    # corrected sizes (addendum): the same made-up observers, R_d = TH50/k(h)
    n = int(sys.argv[2]); Z = [np.load(OUT + f"/scatter_{k}.npz") for k in range(n)]; I = np.concatenate([z["idx"] for z in Z]); D = np.concatenate([z["D"] for z in Z]); sys.argv = ["x", "mock", "canonical"]; ns = {"__name__": "lib", "__file__": os.path.join(HERE, "sda1_fit2.py")}; tx = open(ns["__file__"]).read().replace('open(os.path.join(HERE, f"sda1_fit2_{mode}_{foot}.out"), "w")', 'open(os.devnull, "w")'); exec(compile(tx, "fit2", "exec"), ns); O = open(os.path.join(HERE, "sda1_scatter2.out"), "w"); lo = []
    def P(*a): print(*a); print(*a, file=O)
    P(f"Errors put in: neighbours' masses {SM} dex each, the disc's own mass {SO} dex, its size {SR} dex, {MISS:.0%} of the neighbours missing; {len(I)} discs; corrected sizes")
    for h in (0.1, 0.2, 0.3):
        ok = ns["K0"][h][I]; b0 = ns["bend"]("simple", h)[I]; tr = ns["far"][I]; QG, B, _, _ = ns["tab"]("simple", h, ns["KAP"][h]); cs = ns["CS"](np.log(QG), np.log(-B)); ob = ns["ob"][I]; q = ns["Q"](h)[I]; rng = np.random.default_rng(9); bo = [-np.exp(cs(np.log(np.clip(q * 10 ** (SO * rng.normal(size=len(I)) - 2 * SR * rng.normal(size=len(I))), QG[0], QG[-1])))) / ns["a0"] * ob for _ in range(20)]
        def lam(obs, bl):
            r = []
            for b_ in bl: t = np.concatenate([tr[:, d] * b0 for d in range(ND)]).reshape(ND, -1)[:, ok]; f = np.array([np.delete(obs, d, 1).mean(1) * b_ for d in range(ND)])[:, ok]; r.append(((t * f).sum(0), (f * f).sum(0)))
            a, b = np.sum([x[0] for x in r], 0), np.sum([x[1] for x in r], 0); j = np.random.default_rng(3).integers(0, len(a), (500, len(a))); return a.sum() / b.sum(), np.std(a[j].sum(1) / b[j].sum(1))
        v = {nm: lam(o, bl) for nm, o, bl in (("depths alone", tr, [b0]), ("+ neighbours' masses", D[:, 0], [b0]), ("+ missing galaxies", D[:, 1], [b0]), ("+ own mass and size", D[:, 1], bo))}; lo.append(v["+ own mass and size"][0]); P(f"height {h}, {ok.sum()} discs: a true A of 1 is found as " + "; ".join(f"{nm} {x[0]:.2f} +- {x[1]:.2f}" for nm, x in v.items()))
    P(f"FACTOR {min(lo):.2f} (the smallest of the three heights; all errors together)"); sys.exit(0)
k_, K_ = int(sys.argv[1]), int(sys.argv[2]); idx = pick[k_::K_]; D = np.zeros((len(idx), 2, ND)); MM = np.zeros(len(idx)); t0 = time.time()
for a, i in enumerate(idx):
    M1, X, m, bg, rot, *_ = draws(i); MM[a] = M1; rng = np.random.default_rng([77, int(i)])
    if len(m) == 0: continue
    fm = 10 ** (SM * rng.normal(size=len(m))); see = rng.random(len(m)) >= MISS
    for d in range(ND):
        r = np.linalg.norm(X[d], axis=1) < RMAX; D[a, 0, d] = sp.pull(M1, X[d][r], (m * fm)[r], [("canonical", 0)], rmax=2 * RMAX, rot=rot[d], bg=bg * 10 ** (SM ** 2 * np.log(10) / 2))[0][0]; r &= see; D[a, 1, d] = sp.pull(M1, X[d][r], (m * fm)[r], [("canonical", 0)], rmax=2 * RMAX, rot=rot[d], bg=bg * (1 - MISS) * 10 ** (SM ** 2 * np.log(10) / 2))[0][0] if r.any() else 0
np.savez(OUT + f"/scatter_{k_}.npz", idx=idx, D=D, M=MM); print(f"part {k_} done {time.time()-t0:.0f} s")
