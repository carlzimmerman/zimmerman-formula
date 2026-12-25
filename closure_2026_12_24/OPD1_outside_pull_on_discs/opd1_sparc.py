"""OPD1: our outside pull against the one published for 109 SPARC galaxies (Chae and others 2021, table 3). No speed is read. -> opd1_sparc.out"""
from opd1_lib import *; import csv
TOP_ = os.path.join(HERE, "..", ".."); P = json.load(open(TOP_ + "/real_research/data/sparc_positions_merged.json")); env = {r["galaxy"]: r for r in csv.DictReader(open(TOP_ + "/real_research/reviews/directional_efe_2026/laneB_data/chae21_env.csv"))}; D = {}
for l in open(TOP_ + "/real_research/data/SPARC_Lelli2016c.mrt"):
    q = l.split()
    if len(q) > 15:
        try: D[q[0]] = float(q[2])
        except ValueError: pass
def pos(v): return (v["ra"], v["dec"]) if isinstance(v, dict) else (v[0], v[1])
n = [g for g in env if g in P and g in D and env[g]["log_eN_maxclu"]]; ra, de = np.array([pos(P[g]) for g in n], float).T; d = np.array([D[g] for g in n]); c1 = np.array([float(env[g]["log_eN_maxclu"]) for g in n]); c0 = np.array([float(env[g]["log_eN_noclu"]) for g in n]); u = B.unit(ra, de); say(len(n), "galaxies; distance", np.round(np.quantile(d, [.1, .5, .9]), 1), "Mpc")
from scipy.stats import spearmanr
for s in (.7, 2., 4.): e = np.linalg.norm(pull(u, d, None, s) , axis=1); say(f"softened {s} Mpc/h: our actual pull, middle {np.median(e):.4f}; ordinary matter's part {FB * np.median(e):.5f}, as actual pull of the 2021 rule {np.median(toA(FB * e)):.4f} (theirs: max {np.median(toA(10 ** c1)):.4f}, none {np.median(toA(10 ** c0)):.4f}); ranks with theirs r {spearmanr(e, c1)[0]:+.2f}; spread of logs ours {np.log10(e).std():.2f}, theirs {c1.std():.2f}")
far = d > 15; e = np.linalg.norm(pull(u, d), axis=1); say("beyond 15 Mpc:", far.sum(), "ranks r %+.2f" % spearmanr(e[far], c1[far])[0]); save("opd1_sparc.out")
