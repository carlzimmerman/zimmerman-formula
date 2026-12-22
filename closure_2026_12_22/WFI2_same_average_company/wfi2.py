"""WFI2: stages  checks (simulation, and the sky with shuffled colours), real (the main test), rows (rows that can make the word fragile).
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import json, sys, os, time, pickle, multiprocessing as mp
import wfi2_lib as L
import numpy as np
from scipy.stats import chi2 as CH
SM, FT, NB, NR = L.SM, L.FT, L.NB, L.NR; ST = np.arange(10) / 10.; NW = 5; W = {(w[0], w[1], w[2]): i for i, w in enumerate(L.WORLDS)}; IN = 0; CLS = [(s, i) for s in SM for i in range(NB)]; OUT = []; WK = int(os.environ.get("WFI_WORKERS", 5))
def say(*a): t = " ".join(str(x) for x in a); print(t, flush=True); OUT.append(t)
POOL = None
def par(f, J): return POOL.map(f, J, 1)
def init(stage):
    """each worker (started fresh, not forked) prepares its own copies"""
    global SKY, SIM, KEEP, KP, SH, TS, MOCK
    np.seterr(all="ignore"); T = L.cached("data", L.data); SKY = {s: L.prep(T, s, L.BASE) for s in SM}; SH = {s: share(SKY[s]) for s in SM}
    if stage == "real": KP = {s: L.table([SKY[s]], [SKY[s]["blue"]], ones([SKY[s]]), [0])["g"] for s in SM}; return
    MOCK = L.cached("mock", L.mock); TS = T
    if stage == "rows": return
    SIM = {s: simprep(s, L.BASE) for s in SM}; KEEP = {s: L.table(SIM[s], [L.colours(P, .5, 1, SH[s]) for P in SIM[s]], ones(SIM[s]), [0])["g"] for s in SM}; MOCK = None
def share(P): return np.array([P["blue"][P["ir"] == i].mean() for i in range(NR)])
def ones(PS): return [np.ones(P["N"]) for P in PS]
def lines(R):
    """quadratic in ln company ratio through the recipes: worlds x classes x 3"""
    q = np.array([r["q"] for r in R]); y = np.array([r["y"] for r in R]); return np.array([[np.polyfit(q[:, c], y[:, w, c], 2) for c in range(NB)] for w in range(y.shape[1])])
def ev(l, q): return (l[:, :, 0] * q + l[:, :, 1]) * q + l[:, :, 2]
def simprep(s, o): MK, sc = MOCK; return [L.prep(m, s, o, sc) for m in MK]
def simlines(s, o, sh, draws=4, nw=NW, own=False, PS=None):
    PS = PS or simprep(s, o); ws = list(range(nw))
    if own: r = L.table(PS, [L.colours(P, None, 0, sh) for P in PS], ones(PS), ws, o["mix"]); return r
    return lines([L.table(PS, [L.colours(P, x, 1000 * d + int(10 * x) + 7 * a, sh) for a, P in enumerate(PS)], ones(PS), ws, o["mix"]) for x in ST for d in range(draws)])
def skyboot(P, n, seed, keep):
    out = []
    for i in range(n): r = L.table([P], [P["blue"]], [np.random.default_rng([seed, i]).poisson(1., P["N"]).astype(float)], [0], 0., keep); out.append((r["y"][0], r["q"]))
    return out
def fitx(y, q, l, bt, sd, foot, N, use):
    """y = LAW + x (IN - LAW) on the lines at the sky's own company ratio; covariance = sky draws with their own ratio + simulation draws. All arrays: samples x classes"""
    k = W[("LAW", foot, N)]; pred = lambda LL, Q, x: np.concatenate([(1 - x) * ev(LL[j], Q[j])[k] + x * ev(LL[j], Q[j])[IN] for j in range(len(SM))]); Y = np.concatenate(y); u = np.flatnonzero(use); x = .5
    A_, B_ = pred(l, q, 0.), pred(l, q, 1.)
    for _ in range(6):
        D = np.array([np.concatenate([b[0] for b in bb]) - pred(l, [b[1] for b in bb], x) for bb in bt]); C = np.zeros((9, 9)); D = D[np.isfinite(D).all(1)]
        for j in range(3): C[3 * j:3 * j + 3, 3 * j:3 * j + 3] = np.cov(D[:, 3 * j:3 * j + 3].T)
        if sd is not None: S = np.array([pred(m, q, x) for m in sd]); C += np.cov(S.T)
        Ci = np.linalg.inv(C[np.ix_(u, u)]); d = (B_ - A_)[u]; r = (Y - A_)[u]; e = 1 / np.sqrt(d @ Ci @ d); x = float(d @ Ci @ r * e * e)
    c = float((r - x * d) @ Ci @ (r - x * d)); return x, float(e), c, len(u) - 1, C, A_, B_
def word(x, e, x1, e1, c, n):
    lo, hi = x - 2 * e, x + 2 * e
    if x1 + 2 * e1 < 0: w = "LESS THAN THE LAW"
    elif lo > 1: w = "MORE THAN WHAT FELL IN"
    elif lo <= 0 and hi >= 1: w = "CANNOT TELL"
    elif lo > 0 and hi >= 1: w = "FOLLOWS WHAT FELL IN"
    elif lo > 0 and hi < 1: w = "BETWEEN THE TWO"
    else: w = "FOLLOWS THE KIND"
    return w + (" (LINES DO NOT FIT)" if CH.sf(c, n) < .01 else "")
def verdict(y, q, l, bt, sd, foot, use=np.ones(9, bool)):
    a, b = (fitx(y, q, l, bt, sd, foot, N, use) for N in (2., 1.15)); return word(a[0], a[1], b[0], b[1], a[2], a[3]), a, b
# ------------------------------------------------------------------ checks
def j_recipe(a):
    s, x, d = a; PS = SIM[s]; r = L.table(PS, [L.colours(P, x, 1000 * d + int(10 * x) + 7 * k, SH[s]) for k, P in enumerate(PS)], ones(PS), list(range(len(L.WORLDS)))); return dict(y=r["y"], q=r["q"])
def j_draw(a):
    s, i = a; sh = SH[s]; PS = SIM[s]; r = np.random.default_rng([77, i]); n = max(int(P["host"].max()) for s_ in SM for P in SIM[s_]) + 1; m = r.poisson(1., n).astype(float); ms = [m[P["host"]] for P in PS]
    return lines([L.table(PS, [L.colours(P, x, 5000 + 97 * i + int(10 * x) + 7 * a_, sh) for a_, P in enumerate(PS)], ms, list(range(NW)), 0., KEEP[s]) for x in ST[::2]])
def j_twin(a):
    s, nn, w, i = a; sh = SH[s]; PS = SIM[s]; r = np.random.default_rng([99, w, i, SM.index(s)]); bl = [L.colours(P, .5, 9000 + i + 1000 * k, sh) for k, P in enumerate(PS)]; have = np.array([[sum(((P["ir"] == j) & (b == c)).sum() for P, b in zip(PS, bl)) for j in range(NR)] for c in (False, True)]); lam = nn / np.maximum(have, 1)
    return L.table(PS, bl, [r.poisson(lam[b.astype(int), P["ir"]]).astype(float) for P, b in zip(PS, bl)], [w], 0., KEEP[s])
def j_shuf(a):
    s, i = a; P = SKY[s]; r = np.random.default_rng([55, i, SM.index(s)]); g = np.floor((P["lm"] - 10.3) / .05).astype(int); b = np.zeros(P["N"], bool)
    for j in np.unique(g): m = np.flatnonzero(g == j); b[m] = P["blue"][m][r.permutation(len(m))]
    return L.table([P], [b], ones([P]), [0])["y"][0]
def j_null(a):
    """i < 0: the whole simulation with random colours; else a simulated sky of the real size with random colours"""
    s, nn, i = a; PS = SIM[s]; r = np.random.default_rng([31, i + 100, SM.index(s)]); bl = [r.random(P["N"]) < SH[s][P["ir"]] for P in PS]
    if i < 0: return L.table(PS, bl, ones(PS), [0], 0., KEEP[s])["y"][0]
    have = np.array([sum((P["ir"] == j).sum() for P in PS) for j in range(NR)]); lam = nn.sum(0) / have; return L.table(PS, bl, [r.poisson(lam[P["ir"]]).astype(float) for P in PS], [0], 0., KEEP[s])["y"][0]
def checks():
    t0 = time.time(); init("real"); NN = {s: np.array([[((SKY[s]["ir"] == j) & (SKY[s]["blue"] == c)).sum() for j in range(NR)] for c in (False, True)]) for s in SM}
    R = par(j_recipe, [(s, x, d) for s in SM for x in ST for d in range(4)]); n = len(R) // 3; l = [lines(R[n * j:n * j + n]) for j in range(3)]; dr = par(j_draw, [(s, i) for i in range(40) for s in SM]); sd = [[dr[3 * i + j] for j in range(3)] for i in range(40)]; pickle.dump(dict(l=l, sd=sd, raw=R), open(os.path.join(L.CACHE, "wfi2_lines.pkl"), "wb")); say(f"lines and simulation draws done, {time.time() - t0:.0f} s"); ok = True
    for j, s in enumerate(SM): say(f"  {s}: ln company blue / red by strength 0, .3, .6, .9: " + "; ".join(" ".join(f"{np.mean([r['q'][c] for r in R[n * j + 4 * k:n * j + 4 * k + 4]]):+.2f}" for k in (0, 3, 6, 9)) for c in range(NB)))
    for foot in FT:
        for nm, w in (("IN", 0), ("KIND, N 2.0", W[("LAW", foot, 2.)])):
            R = par(j_twin, [(s, NN[s], w, i) for i in range(160) for s in SM]); R = [[(R[3 * i + j]["y"][0], R[3 * i + j]["q"]) for j in range(3)] for i in range(160)]; bt = R[40:]; ws = []; xs = []
            for i in range(40): v, a, b = verdict([z[0] for z in R[i]], [z[1] for z in R[i]], l, bt, None, foot); ws.append(v); xs.append(a[0])
            want, opp = ("FOLLOWS WHAT FELL IN", "FOLLOWS THE KIND") if w == 0 else ("FOLLOWS THE KIND", "FOLLOWS WHAT FELL IN"); hit = sum(v.startswith(want) for v in ws); bad = sum(v.startswith(opp) for v in ws); g = hit >= 32 and bad <= 2; ok &= g; from collections import Counter; say(f"check 1 {foot} twins {nm}: x {np.mean(xs):+.2f} +- {np.std(xs):.2f} (error quoted {a[1]:.2f}); words {dict(Counter(ws))}: {'PASS' if g else 'FAIL'}")
    Y = np.array(par(j_shuf, [(s, i) for i in range(40) for s in SM])).reshape(40, 9); w = 1 / Y.std(0) ** 2; m = (Y * w).sum(1) / w.sum(); mu, e = m.mean(), m.std(ddof=1) / np.sqrt(40); say(f"check 2 as frozen, shuffled colours on the sky: weighted mean offset {mu:+.4f} +- {e:.4f} (one draw {m.std(ddof=1):.3f}); by class " + " ".join(f"{v:+.3f}" for v in Y.mean(0)) + f": {'PASS' if abs(mu) < 3 * e else 'FAIL (amendment A1)'}")
    Z0 = np.array(par(j_null, [(s, NN[s], -1 - i) for i in range(12) for s in SM])).reshape(12, 9).mean(0); Z = np.array(par(j_null, [(s, NN[s], i) for i in range(200) for s in SM])).reshape(200, 9); z = (Z * w).sum(1) / w.sum(); g = abs(mu - np.nanmean(z)) < 2 * np.nanstd(z); ok &= bool(g); say(f"check 2 corrected (A1), 200 simulated skies with random colours: mean {np.nanmean(z):+.4f}, scatter {np.nanstd(z):.4f}; the sky lies {(mu - np.nanmean(z)) / np.nanstd(z):+.2f} scatters away: {'PASS' if g else 'FAIL'}"); say("  the simulation's own offsets with random colours by class " + " ".join(f"{v:+.3f}" for v in Z0))
    json.dump(dict(ok=bool(ok), sky=Y.mean(0).tolist(), sim=Z0.tolist()), open("wfi2_checks.json", "w")); say(f"checks 1 and 2: {'PASS' if ok else 'FAIL'}; {time.time() - t0:.0f} s"); open("wfi2_checks.out", "w").write("\n".join(OUT) + "\n")
# ------------------------------------------------------------------ the sky
def j_boot(a): s, k = a; return skyboot(SKY[s], 30, 300 + k, KP[s])
def show(foot, v, a, b): return f"{foot}: {v}; x {a[0]:+.2f} +- {a[1]:.2f} (N 2.0), x' {b[0]:+.2f} +- {b[1]:.2f} (N 1.15), chi-square {a[2]:.1f} for {a[3]} (chance {CH.sf(a[2], a[3]):.2f})"
def real():
    t0 = time.time(); assert json.load(open("wfi2_checks.json"))["ok"]; init("real"); Z = pickle.load(open(os.path.join(L.CACHE, "wfi2_lines.pkl"), "rb")); l, sd = Z["l"], Z["sd"]; R = {s: L.table([SKY[s]], [SKY[s]["blue"]], ones([SKY[s]]), [0]) for s in SM}; J = {}
    B = par(j_boot, [(s, k) for s in SM for k in range(10)]); bb = {s: sum(B[10 * j:10 * j + 10], []) for j, s in enumerate(SM)}; bt = [[bb[s][i] for s in SM] for i in range(300)]; y, q = [R[s]["y"][0] for s in SM], [np.array(R[s]["q"]) for s in SM]; J = dict(y=[list(v) for v in y], q=[list(v) for v in q])
    for j, s in enumerate(SM):
        r = R[s]; pr = np.polyval(r["p"], np.log(np.maximum(r["Kr"], 1e-3))); say(f"\n{s} red classes (from {L.RED[0]}): hosts " + " ".join(f"{int(v)}" for v in r["nr"])); say("   company " + " ".join(f"{v:.3f}" for v in r["Kr"]) + "; floor " + " ".join(f"{v:.3f}" for v in r["fr"])); say("   speed km/s " + " ".join(f"{v:.0f}" for v in r["sr"]) + "; off the curve " + " ".join(f"{np.log(v) - p:+.3f}" for v, p in zip(r["sr"], pr)))
        E = ev(l[j], q[j]); e = np.std([b[j][0] for b in bt], axis=0)
        for i in range(NB): say(f"   blue {L.BLUE[i]:.1f} to {L.BLUE[i + 1]:.1f}: {int(r['nbl'][i])} hosts, company {r['Kb'][i]:.3f} (red of the same mass {r['Kx'][i]:.3f}), {int(r['pb'][i])} pairs, speed {r['sb'][0, i]:.0f}, red at the same company {np.exp(np.polyval(r['p'], np.log(r['Kb'][i]))):.0f}; offset {y[j][i]:+.3f} +- {e[i]:.3f}; IN {E[0, i]:+.3f} | KIND canonical N 2.0 {E[1, i]:+.3f}, 1.15 {E[2, i]:+.3f} | alt {E[3, i]:+.3f}, {E[4, i]:+.3f}")
    say(""); 
    for foot in FT: v, a, b = verdict(y, q, l, bt, sd, foot); say(show(foot, v, a, b)); J[foot] = dict(word=v, x=a[:4], x1=b[:4], cov=a[4].tolist(), law=a[5].tolist(), IN=a[6].tolist())
    a_ = verdict(y, q, l, bt, sd, "canonical")[1]; Y = np.concatenate(y); C = a_[4]; say(f"plain mean offset (no line used): {float(np.linalg.solve(C, np.ones(9)) @ Y / np.linalg.solve(C, np.ones(9)).sum()):+.3f} +- {np.linalg.solve(C, np.ones(9)).sum() ** -.5:.3f}")
    for nm, u in [("without " + s, [c[0] != s for c in CLS]) for s in SM] + [("only " + s, [c[0] == s for c in CLS]) for s in SM] + [("without the class above 11.2", [c[1] < 2 for c in CLS]), ("only the class above 11.2", [c[1] == 2 for c in CLS])]:
        for foot in FT: v, a, b = verdict(y, q, l, bt, sd, foot, np.array(u)); say(f"  {nm}, " + show(foot, v, a, b)); J.setdefault("sub", {})[f"{nm} | {foot}"] = [v, a[0], a[1], b[0], b[1]]
    K = json.load(open("wfi2_checks.json")); ys = [np.array(v) - np.array(K["sky"][3 * j:3 * j + 3]) for j, v in enumerate(y)]; sh = lambda P: [np.concatenate([p[:, :, :2], p[:, :, 2:] - np.array(K["sim"][3 * j:3 * j + 3])[None, :, None]], 2) for j, p in enumerate(P)]
    for foot in FT: v, a, b = verdict(ys, q, sh(l), [[(z[0] - np.array(K["sky"][3 * j:3 * j + 3]), z[1]) for j, z in enumerate(bb_)] for bb_ in bt], [sh(m) for m in sd], foot); say("  null taken out (A1), " + show(foot, v, a, b)); J["sub"][f"null taken out | {foot}"] = [v, a[0], a[1], b[0], b[1]]
    for foot in FT:
        for N in (2., 1.15): k = 5 + 2 * FT.index(foot) + (0 if N == 2. else 1); p = np.concatenate([ev(l[j], q[j])[k] for j in range(3)]); p0 = np.concatenate([ev(l[j], q[j])[0] for j in range(3)]); C = np.array(J[foot]["cov"]); r = Y - p; r0 = Y - p0; say(f"  stronger pull wins, {foot}, N {N}: chi-square {r @ np.linalg.solve(C, r):.1f} for 9 (IN {r0 @ np.linalg.solve(C, r0):.1f}); its lines minus IN at most {np.abs(p - p0).max():.3f}")
    json.dump(J, open("wfi2.json", "w"), indent=0); say(f"{time.time() - t0:.0f} s"); open("wfi2.out", "w").write("\n".join(OUT) + "\n")
ROWS = [("own colours of the simulation", {}, True), ("margin 0", dict(iso=0.), False), ("margin .3", dict(iso=.3), False), ("pairs to 200 kpc", dict(rs=200.), False), ("pairs to 500 kpc", dict(rs=500.), False), ("window 1000 km/s", dict(W=1000.), False), ("purer colours", dict(pure=True), False), ("blue star masses +.1", dict(shift=.1), False), ("blue star masses -.1", dict(shift=-.1), False), ("flag 0 only", dict(flag0=True), False), ("companions .2 dex heavier", dict(dlc=.2), False), ("20 per cent of the blue are red", dict(mix=.2), False)]
def j_row(a):
    i, s = a; nm, d, own = ROWS[i]; o = dict(L.BASE, **d); P = L.prep(TS, s, o); r = L.table([P], [P["blue"]], ones([P]), [0]); sh = share(P); l = simlines(s, o, sh, 2, NW, own); l = np.stack([np.zeros_like(l["y"]), np.zeros_like(l["y"]), l["y"]], 2) if own else l
    return r["y"][0], r["q"], l, skyboot(P, 150, 700 + i, r["g"]), r["Kb"], r["pb"]
def rows():
    t0 = time.time(); sd = pickle.load(open(os.path.join(L.CACHE, "wfi2_lines.pkl"), "rb"))["sd"]; R = par(j_row, [(i, s) for i in range(len(ROWS)) for s in SM]); J = {}
    for i, (nm, _, _) in enumerate(ROWS):
        r = R[3 * i:3 * i + 3]; bt = [[r[j][3][k] for j in range(3)] for k in range(150)]; say(f"{nm}: offsets " + " ".join(f"{v:+.3f}" for x in r for v in x[0]))
        for foot in FT: v, a, b = verdict([x[0] for x in r], [x[1] for x in r], [x[2] for x in r], bt, sd, foot); say("   " + show(foot, v, a, b)); J[f"{nm} | {foot}"] = [v, a[0], a[1], b[0], b[1], a[2]]
    while not os.path.exists("wfi2.json"): time.sleep(3)
    M = json.load(open("wfi2.json")); op = {"FOLLOWS WHAT FELL IN": "FOLLOWS THE KIND", "FOLLOWS THE KIND": "FOLLOWS WHAT FELL IN"}; J2 = {**J, **M["sub"]}
    for foot in FT: w = M[foot]["word"]; t = op.get(w.split(" (")[0]); f = [k for k, v in J2.items() if k.endswith("| " + foot) and not k.startswith("only") and t and v[0].startswith(t)]; say(f"{foot}: main word {w}; rows with the opposite word: {f if f else 'none'}{' -> FRAGILE' if f else ''}"); J["fragile " + foot] = f
    json.dump(J, open("wfi2_rows.json", "w"), indent=0); say(f"{time.time() - t0:.0f} s"); open("wfi2_rows.out", "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__":
    os.chdir(L.HERE); L.cached("data", L.data); L.cached("mock", L.mock); st = sys.argv[1]
    with mp.get_context("spawn").Pool(WK, init, (st,)) as POOL: dict(checks=checks, real=real, rows=rows)[st]()
