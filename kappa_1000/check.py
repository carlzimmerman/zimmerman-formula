"""kappa_1000: reads ideas/*.jsonl, works out every formula, finds look-alikes, and asks what luck gives.
python3 -B check.py numbers|alike|pairs   (numbers -> numbers.out, numbers.json; alike -> alike.json, each row's nearest rows by wording; pairs -> pairs.txt, the closest pairs of the list by wording and by topic, for the reader who looks for repeats)"""
import csv, glob, json, math, os, re, sys
import numpy as np
from scipy.special import zeta, gamma
HERE = os.path.dirname(os.path.abspath(__file__)); F8 = math.sqrt(8 * math.pi / 3)
FIELDS = dict(QINF="Quantum information and measurement", FOUND="Foundations", SOFT="Soft matter", ELAST="Elasticity, defects, fracture", FLUID="Fluids, waves, plasma", NONEQ="Statistical physics out of equilibrium", CRIT="Critical phenomena", QMAT="Quantum matter", CHANCE="Probability and random structures", GEOM="Geometry, analysis, topology", GAUGE="Gauge fields and nonlinear electrodynamics", GRAV="Theories of gravity", QGRAV="Quantum gravity", PART="Particle physics and field theory", COSMO="Cosmology as a process", GLOBAL="Global conditions", OPT="Optimisation, control, inference", SELF="Self-organisation of galaxies and stars", OWN="The theory's own pieces", MATH="Discrete and algebraic structures")
WRAP = dict(cH=lambda q: q * F8, Lam=lambda q: q * math.sqrt(8 * math.pi), En=lambda q: q ** -.5 if q > 0 else float("nan"), K=lambda q: q)   # kappa from a0 = q c H_L; a0 = q c^2 sqrt(Lambda); rho c^2 = q a0^2/G; kappa itself
ENV = dict(pi=math.pi, sqrt=math.sqrt, log=math.log, exp=math.exp, sin=math.sin, cos=math.cos, tan=math.tan, gamma=lambda z: float(gamma(z)), zeta=lambda z: float(zeta(z)), e=math.e, **WRAP)
WIN = (.29, .83)
def load():
    R = []
    for f in FIELDS:
        for p in sorted(glob.glob(os.path.join(HERE, "ideas", f + "*.jsonl"))):
            for l in open(p, encoding="utf-8"):
                if l.strip(): d = json.loads(l); d["f"] = f; d["n"] = sum(r["f"] == f for r in R) + 1; d["id"] = f"{f}-{d['n']:03d}"; R.append(d)
    return R
def value(x):
    if not x or not x.strip(): return None
    if not re.fullmatch(r"[\w\s+\-*/().,]*", x): return float("nan")
    try: return float(eval(x.replace("^", "**"), {"__builtins__": {}}, ENV))
    except Exception: return float("nan")
def split(x):
    m = re.fullmatch(r"\s*(cH|Lam|En|K)\((.*)\)\s*", x or "", re.S); return (m.group(1), value(f"K({m.group(2)})")) if m else (None, None)
inside = lambda k: k is not None and k == k and WIN[0] <= k <= WIN[1]
def luck(rows, n=10000, seed=1):
    P = [split(r["x"]) for r in rows]; P = [p for p in P if p[0] and p[1] == p[1] and p[1] > 0]; w = np.array([p[0] for p in P]); q = np.array([p[1] for p in P]); rng = np.random.default_rng(seed); T = {k: np.array([inside(f(v)) for v in q]) for k, f in WRAP.items()}
    real = sum(T[a][i] for i, a in enumerate(w)); M = np.stack([T[k] for k in WRAP]); idx = np.array([list(WRAP).index(a) for a in w]); return int(real), len(P), np.array([M[rng.permutation(idx), np.arange(len(q))].sum() for _ in range(n)])
if __name__ == "__main__":
    what = sys.argv[1]; R = load(); OUT = []
    def say(*a): s = " ".join(map(str, a)); print(s); OUT.append(s)
    if what == "numbers":
        say(f"{len(R)} rows in {len(set(r['f'] for r in R))} fields:", ", ".join(f"{f} {sum(r['f'] == f for r in R)}" for f in FIELDS)); V = [(r["id"], r["t"], r["x"], value(r["x"])) for r in R if r["x"].strip()]; bad = [v for v in V if v[3] != v[3]]; say(f"with a formula {len(V)}, unreadable {len(bad)}", bad[:5]); a, n, L = luck(R); say(f"in the window {WIN}: {a} of {n}; luck (ways of tying dealt out again, {len(L)} times): {L.mean():.1f} +- {L.std():.1f}, as many or more in {np.mean(L >= a):.2f} of the tries"); near = [v for v in V if v[3] == v[3] and abs(v[3] - .5) < .025]; say(f"within 5 per cent of 1/2: {len(near)}")
        for v in sorted([v for v in V if inside(v[3])], key=lambda v: v[3]): say(f"  {v[3]:.4f}  {v[0]}  {v[1]}   {v[2]}")
        json.dump({v[0]: v[3] for v in V}, open(os.path.join(HERE, "numbers.json"), "w"), indent=0); open(os.path.join(HERE, "numbers.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
    if what == "alike":
        from sklearn.feature_extraction.text import TfidfVectorizer
        txt = [f"{r['t']} {r['t']} {r['p']} {r['c']}" for r in R]; old = [l.strip() for l in open(os.path.join(HERE, "RECORD_SHORT.txt")) if re.match(r"[KIJ]", l)]; T = TfidfVectorizer(sublinear_tf=True, stop_words="english", ngram_range=(1, 2), max_df=.15).fit(txt + old); A, B = T.transform(txt), T.transform(old); S = (A @ A.T).toarray(); np.fill_diagonal(S, 0); O = (A @ B.T).toarray(); res = {}
        for i, r in enumerate(R): j = np.argsort(-S[i])[:3]; k = np.argsort(-O[i])[:3]; res[r["id"]] = dict(own=[(R[a]["id"], round(float(S[i, a]), 2)) for a in j], old=[(old[a][:150], round(float(O[i, a]), 2)) for a in k])
        json.dump(res, open(os.path.join(HERE, "alike.json"), "w"), indent=0); m = S.max(1); print("closest pair of its own, share above .5 .4 .3:", [(m > c).mean().round(3) for c in (.5, .4, .3)]); P = sorted([(S[i, j], R[i]["id"], R[j]["id"], R[i]["t"], R[j]["t"]) for i in range(len(R)) for j in range(i) if S[i, j] > .3], reverse=True)
        for p in P[:60]: print("%.2f %s %s | %s | %s" % p)
    if what == "pairs":
        from sklearn.feature_extraction.text import TfidfVectorizer
        from sklearn.decomposition import TruncatedSVD
        from sklearn.preprocessing import normalize
        A = TfidfVectorizer(sublinear_tf=True, stop_words="english", ngram_range=(1, 2), max_df=.12, min_df=2).fit_transform([f"{r['t']} {r['t']} {r['p']} {r['p']}" for r in R]); B = TfidfVectorizer(sublinear_tf=True, stop_words="english", ngram_range=(1, 1), max_df=.12, min_df=2).fit_transform([f"{r['t']} {r['p']} {r['c']}" for r in R]); L = normalize(TruncatedSVD(150, random_state=1).fit_transform(B)); S1 = (A @ A.T).toarray(); np.seterr(all="ignore"); S2 = L @ L.T; iu = np.triu_indices(len(R), 1); par = lambda r: set(re.findall(r"[A-Z]+-\d{3}", r["c"].split(")")[0])) if r["n"] > 65 else set(); pick = {}
        for S, n in ((S1, int(sys.argv[2]) if len(sys.argv) > 2 else 300), (S2, int(sys.argv[2]) if len(sys.argv) > 2 else 300)):
            for k in np.argsort(-S[iu])[:3 * n]:
                i, j = iu[0][k], iu[1][k]
                if R[i]["id"] in par(R[j]) or R[j]["id"] in par(R[i]) or (i, j) in pick: continue
                pick[(i, j)] = (S1[i, j], S2[i, j]); n -= 1
                if not n: break
        used = sorted({i for p in pick for i in p}); T = ["PAIRS, closest first (by wording, by topic)"] + [f"{R[i]['id']} {R[j]['id']} {a:.2f} {b:.2f}" for (i, j), (a, b) in sorted(pick.items(), key=lambda t: -max(t[1][0] * 1.6, t[1][1]))] + ["", "ROWS"] + [f"{R[i]['id']} {R[i]['t']} | {R[i]['p']} | {R[i]['c'][:230]}" for i in used]; open(os.path.join(HERE, "pairs.txt"), "w").write("\n".join(T)); print(len(pick), "pairs,", len(used), "rows,", sum(map(len, T)), "characters")
