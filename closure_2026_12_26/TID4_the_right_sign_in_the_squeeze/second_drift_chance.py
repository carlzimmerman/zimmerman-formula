"""TID4, no vote: how much does the strength F of the second drift program move with WHICH made-up clusters happened to be computed? Asked because the set with the whole squeeze gives F = 1.41 and the first set 1.30, though the squeeze differs by 3 per cent only.
Every draw of the main part is made again (80 a real cluster, new random numbers) and keeps the number of the made-up cluster it came from. Then nine of the 126 are left out in turn (20 ways of grouping), and halves are set against halves.
python3 -B second_drift_chance.py <first | whole> <part 0 to 3> -> _external_data/tidn_squeeze/chance/   (first: the set as first read; whole: the one of runs/second_drift.sh)
python3 -B second_drift_chance.py sum -> second_drift_chance.out        kappa = 1/2 and 5.41 are fitted; no a0 enters here"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); L = os.path.join("closure_2026_12_26", "TID1_does_the_tide_move_small_star_clusters", "BLIND"); Q = os.path.join(ROOT, "_external_data", "tidn_squeeze"); OUT = os.path.join(Q, "chance")
TOPS = dict(first=ROOT, whole=os.path.join(Q, "mirror_second")); what = sys.argv[1]; B = os.path.join(TOPS["whole" if what == "sum" else what], L); os.chdir(B); sys.path.insert(0, B); sys.dont_write_bytecode = True
from core import *
cl, _, _ = places(); os.makedirs(OUT, exist_ok=True)
if what != "sum":
    part = int(sys.argv[2]); lib = Lib("lib1"); c = cl[cl.main].iloc[part::4]; g = np.cumsum(np.r_[0, lib.t[1:, 2] <= lib.t[:-1, 2]]); rng = np.random.default_rng(31 + part); out = []      # a new made-up cluster begins where the age falls back
    for j in c.itertuples():
        rJ = j.rJpc; p = lib.weights(j.r50Jpc / rJ, j.MassJ, 10**(j.logAge50 - 6)); Rm = axes(j.l, j.b, j.distance_50 / 1e3); rc, el, eb = basis(j.l, j.b); sv = np.sqrt(G * j.MassJ / rJ**3); T = np.array([el, eb, rc]) @ Rm.T
        for k in rng.choice(len(p), 80, p=p):
            y = lib.S[k]; y = np.r_[y, y * [1, 1, -1, 1, 1, -1]]; q = y[:, :3] @ T.T * rJ; v = y[:, 3:] @ T.T * rJ * sv; o = (np.hypot(q[:, 0], q[:, 1]) < rJ) & (abs(q[:, 2]) < 3. * rJ); out.append([j.id, g[k], *slope(q[o, :2], v[o, :2], it=8)[0]])
    np.save(os.path.join(OUT, "%s_%d.npy" % (what, part)), np.array(out)); print(what, part, len(out), "draws from", g.max() + 1, "made-up clusters"); sys.exit()
z = np.load(EXT + "/real.npz"); Y, C = z["base_Y"], z["base_C"]; o = np.where(cl.main.values)[0]; ids = cl.id.values[o]; where = {v: k for k, v in enumerate(ids)}; T_, F0, SE, DR = [], {}, {}, {}; say = lambda s: (print(s, flush=True), T_.append(s))
for w in ("first", "whole"):
    E = os.path.join(TOPS[w], "_external_data", "tid1_blind"); q = [np.load(os.path.join(E, "ask_all_%d.npz" % k)) for k in range(4)]; A0, H = (np.array([{i: x for r in q for i, x in zip(r["id"], r[n])}[i] for i in ids]) for n in "AH")
    d = np.concatenate([np.load(os.path.join(OUT, "%s_%d.npy" % (w, k))) for k in range(4)]); row = np.array([where[i] for i in d[:, 0].astype(int)]); g = d[:, 1].astype(int); n = g.max() + 1
    def mean(keep): c = np.bincount(row[keep], minlength=len(o)); return np.stack([np.bincount(row[keep], d[keep, 2 + j], minlength=len(o)) / np.maximum(c, 1) for j in range(4)], 1), c
    fit = lambda A, **k: FH(Y[o], C[o], A, H, **k); r0 = fit(A0); A, _ = mean(np.ones(len(d), bool)); one = lambda keep: (lambda a, c: fit(np.where(c[:, None] > 3, a, A), tau=r0[3])[0][0])(*mean(keep)); F0[w] = r0[0][0]; F1 = fit(A, tau=r0[3])[0][0]; res, half = [], []
    for rep in range(20): lab = np.random.default_rng(rep).permutation(n) % 14; J = np.array([one(lab[g] != m) for m in range(14)]); res.append(np.sqrt(13 / 14 * ((J - J.mean())**2).sum()))
    for rep in range(40): lab = np.random.default_rng(100 + rep).permutation(n) % 2; half.append((one(lab[g] == 0) - one(lab[g] == 1)) / 2)
    SE[w], DR[w] = np.mean(res), abs(F0[w] - F1) / np.sqrt(2)
    say("%-5s set, %d made-up clusters: F %.3f; with other draws from the same set %.3f; nine left out in turn: +- %.3f (%.3f to %.3f); half against half, halved: %.3f" % (w, n, F0[w], F1, SE[w], min(res), max(res), np.sqrt(np.mean(np.square(half)))))
s = np.sqrt(sum(SE[w]**2 + np.mean([x**2 for x in DR.values()]) for w in SE)); say("two sets differ in F by about %.2f by chance alone (which clusters, and which draws); these two differ by %.2f" % (s, F0["whole"] - F0["first"]))
open(os.path.join(HERE, "second_drift_chance.out"), "w").write("\n".join(T_) + "\n")
