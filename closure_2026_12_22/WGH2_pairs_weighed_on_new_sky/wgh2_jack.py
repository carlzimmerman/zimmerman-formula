"""WGH2, after the reading, for information: how the error of alpha depends on the way the sky is cut (the frozen rule: 20 strips, or pairs drawn at random, whichever is larger). python3 -W ignore -B wgh2_jack.py -> wgh2_jack.out"""
import sys, os; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.argv = ["x", "none"]; s = open(HERE + "/wgh2_grade.py").read(); exec(compile(s.split('if mode == "kids":')[0], "wgh2_grade", "exec")); from scipy.cluster.vq import kmeans2
ps = parts({}); one = [np.ones(p["n"]) for p in ps]; a = alpha(ps, one); ra = [N.con(c[g + "_ra"][:, 0]) for g in G3]; de = [c[g + "_de"][:, 0] for g in G3]
def jk(lab): k = max(l.max() for l in lab) + 1; j = np.array([alpha(ps, [(l != t).astype(float) for l in lab]) for t in range(k)]); return math.sqrt((k - 1) / k * ((j - j.mean()) ** 2).sum())
P(f"alpha {a:.3f}; 20 strips as frozen {jk([p['pt'] for p in ps]):.3f}"); q = np.concatenate(ra)
for k in (10, 20, 40, 80, 160): e = np.quantile(q, np.linspace(0, 1, k + 1)); e[0] -= 1; e[-1] += 1; P(f"{k} strips in right ascension: {jk([np.clip(np.searchsorted(e, r, 'right') - 1, 0, k - 1) for r in ra]):.3f}")
rng = np.random.default_rng(1); e = [jk([rng.integers(0, 20, p["n"]) for p in ps]) for _ in range(20)]; P(f"20 random groups of pairs: {np.mean(e):.3f} +- {np.std(e):.3f}"); uv = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]; u = np.concatenate([uv(r, d) for r, d in zip(ra, de)]); n = np.cumsum([0] + [len(r) for r in ra])
for k in (20, 40, 60, 100):
    o = []
    for s in range(5): l = np.unique(kmeans2(u, k, minit="++", seed=s)[1], return_inverse=True)[1]; o.append(jk([l[n[i]:n[i + 1]] for i in range(3)]))
    P(f"{k} round regions of sky, five cuts: " + " ".join(f"{x:.3f}" for x in o))
done("jack")
