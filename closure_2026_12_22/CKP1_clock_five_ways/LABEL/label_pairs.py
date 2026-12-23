"""CKP1 LABEL P3: WGH1's score of lone pairs (its draws, rows, weight, functions, unchanged) when the push between the two halos is multiplied by s = n1 . n2, for a clock of stiffness 0 (the kindest to the law in a galaxy).
Cases: one number for all pairs (1 aligned, .5, .25, 0, -.5, -1 opposed), or drawn once per pair: sign (N = 1), circle (N = 2), sphere (N = 3), swing (N = 2, let go from a random angle at rest; time average of a pendulum whose rest is 'opposed').
Extra scatter from s enters through the widths only.
python3 -B label_pairs.py [case ...] -> parts/label_pairs_<case>.json; python3 -B label_pairs.py grade -> label_pairs.out. Control: case 1 must give WGH1's published mu_K 0 (else exit 2); by itself it must be RULED OUT."""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); UP = os.path.join(REPO, "closure_2026_12_22")
os.environ.setdefault("MGP1_SCRATCH", os.path.join(REPO, "_external_data", "ktp1", "sc")); os.environ.setdefault("WGH1_TREE", os.path.join(REPO, "_external_data", "kwh1", "tree", "closure_2026_12_22", "MGP1_many_galaxy_pairs"))
args = sys.argv[1:]; sys.argv = ["x"]; sys.dont_write_bytecode = True; sys.path[:0] = [os.path.join(UP, "WGH1_weighed_pairs"), os.environ["WGH1_TREE"]]
import numpy as np, mgp1_lib as ML, wgh1_score as WS
from scipy.special import ellipk, ellipe
FT = list(ML.FT); FR = WS.FR; T8 = 3.8; AL, ER = .876, .127; CASES = ("1", "0.5", "0.25", "0", "-0.5", "-1", "sign", "circle", "sphere", "swing"); PT = HERE + "/parts"; os.makedirs(PT, exist_ok=True)
def draw(c, n, seed=11):
    g = np.random.default_rng(seed)
    if c == "sign": return g.choice([-1., 1.], n)
    if c == "circle": return np.cos(g.uniform(0, 2 * np.pi, n))
    if c == "sphere": return g.uniform(-1, 1, n)
    if c == "swing": a = g.uniform(0, np.pi, n); k = np.sin(a / 2) ** 2; return -(2 * ellipe(k) / ellipk(k) - 1)
    return np.full(n, float(c))
def start(al): T = ML.truepairs(); return dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3))
def one(c, f, nm, al):
    T = start(al); o = dict(FR[nm]); b = o.pop("back", False); T = ML.run(T, T8, dt=.004, back=True) if b else T; q = ML.run(T, T8, mu=0., foot=f, dt=.004, sign=draw(c, len(T["l1"])), **o)
    return [ML.widths(ML.project(q, seed=5 if k == 0 else 4 + k))[0][0].tolist() for k in WS.SD], q
if args and args[0] != "grade":
    ref = [ML.widths(ML.project(ML.run(start(AL), T8, dt=.004), seed=5 if k == 0 else 4 + k))[0][0].tolist() for k in WS.SD]
    for c in args:
        o = dict(ref=ref); s = draw(c, len(ML.truepairs()["l1"])); o["s"] = [float(s.mean()), float(s.std())]
        for f in FT:
            for nm in FR: o[f"{f}|{nm}"], q = one(c, f, nm, 1.)
            o[f"{f}|alpha"], _ = one(c, f, "main", AL)
        json.dump(o, open(f"{PT}/label_pairs_{c}.json", "w")); print("done", c, flush=True)
    sys.exit()
L = []
def P(s): print(s); L.append(s)
z = np.load(os.path.join(REPO, "_external_data", "wgh1", "score.npz")); D, p0 = z["D"], np.log(z["p"]); a, sg = .5 * math.log(AL), .5 * ER / AL; bad = 0; pub = json.load(open(os.path.join(UP, "WGH1_weighed_pairs", "wgh1_score_main.json")))
N = [WS.score(D[0, k, 0], D[0, k, 1], np.zeros(4), a, sg) for k in WS.SD]; P(f"no push between the halos at all (ordinary halos): main row {N[0]:.2f}, other draws {np.mean(N[1:]):.2f}")
P("speed over speed without push, rings 50-100-200-350-500 kpc | score, main row and weakest row (milder of published draw and mean of twelve) | word")
for f in FT:
    i = FT.index(f)
    for c in CASES:
        o = json.load(open(f"{PT}/label_pairs_{c}.json")); X = []
        for k in WS.SD:
            lp = {n: np.log(o[f"{f}|{n}"][k]) - p0[i, r, 0, k] for r, n in enumerate(FR)}; la = np.log(o[f"{f}|alpha"][k]) - np.log(o["ref"][k])
            X.append([WS.score(D[r, k, 0], D[r, k, 1], lp["main"], a, sg) for r in range(len(WS.DR))] + [WS.score(D[0, k, 0], D[0, k, 1], lp[n], a, sg) for n in list(FR)[1:]] + [WS.score(D[0, k, 0], D[0, k, 1], la, a, sg)])
        X = np.array(X); w = X.min(1); m = min(X[0, 0], X[1:, 0].mean()); s = min(w[0], w[1:].mean()); r = np.exp(np.mean([np.log(o[f"{f}|main"][k]) - p0[i, 0, 0, k] for k in WS.SD], 0))
        P(f"{f} {c:>7s} (mean s {o['s'][0]:+.2f}, spread {o['s'][1]:.2f}): " + " ".join(f"{x:.2f}" for x in r) + f" | {m:.2f}, {s:.2f} | {ML.word(m)} / {ML.word(s)}")
        if c == "1": q = pub[f"{f}|0"]; d = max(abs(w[0] - q["pub"]), abs(w[1:].mean() - q["mean"])); bad += d > .02 or s < 5; P(f"   control: WGH1 published {q['pub']:.2f} and {q['mean']:.2f}, here {w[0]:.2f} and {w[1:].mean():.2f}: {'PASS' if d <= .02 and s >= 5 else 'FAIL'}")
P("Termination line: CKP1 LABEL; information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); open(HERE + "/label_pairs.out", "w").write("\n".join(L) + "\n"); sys.exit(2 if bad else 0)
