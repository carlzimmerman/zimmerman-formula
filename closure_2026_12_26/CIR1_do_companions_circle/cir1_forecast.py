"""CIR1 forecast tables from the simulated skies. python3 -B cir1_forecast.py -> cir1_forecast.json, cir1_forecast.out"""
from cir1_lib import *; import json; J = {}
BA = ((0, 8), (0, 15), (15, 30), (30, 60), (60, 120), (120, 150), (150, 180)); BB = ((0, 90), (0, 40), (40, 90), (60, 120), (90, 180), (140, 180)); ang = lambda a, b: (a >= b[0]) & (a < b[1])
def load(w, nm): v = [np.load(os.path.join(S, "sky_%s_%d.npz" % (w, a)))[nm] for a in range(3)]; T = np.vstack(v); T[:, 0] += 1e8 * np.repeat(range(3), [len(q) for q in v]); return T
def line(T, k, hit, B, D=None):
    q = {"%d-%d" % b: share(T[:, 0], None, hit, k & ang(T[:, 1], b), nb=150) for b in B}
    if D: q["D"] = share(T[:, 0], None, hit, k & ang(T[:, 1], D[0]), nb=150, minus=k & ang(T[:, 1], D[1]))
    return q
show = lambda q: " ".join("%s %.3f+-%.3f" % (a, v[0], v[1]) for a, v in q.items())
print("CLAIM A. Share of pairs moving AGAINST each other, by angle away from straight opposite; D = share at 0-15 less share at 60-120")
for nm in CUT:
    for w in ("um", "tng", "tng100"):
        T = load(w, nm); ok = T[:, 6] == 0; hit = T[:, 2] < 0; rows = [("all", ok), ("hosts below 11.0", ok & (T[:, 3] < 11)), ("hosts above 11.0", ok & (T[:, 3] >= 11))] + ([("companions above 9.6", ok & (T[:, 4] > 9.6)), ("no lost galaxies", ok & (T[:, 5] == 0))] if w == "um" else [])
        for r, k in rows: J["%s %s %s" % (nm, w, r)] = q = line(T, k, hit, BA, ((0, 15), (60, 120))); print("%-5s %-6s %-21s" % (nm, w, r), show(q), "(%d within 8)" % q["0-8"][2], flush=True)
    T = load("um", nm); u = np.unique(T[:, 0]); r = np.random.default_rng(3).uniform(size=len(u)); x = r[np.searchsorted(u, T[:, 0])]
    for p in (.05, .1, .25, .5, 1): k = np.where(x < p, T[:, 6] == 1, T[:, 6] == 0); J["%s planted %g" % (nm, p)] = q = line(T, k, T[:, 2] < 0, BA, ((0, 15), (60, 120))); print("%-5s a turning disc of companions round %3d%% of hosts" % (nm, 100 * p), show(q), flush=True)
print("\nCLAIM B. Share of the two heaviest companions moving the SAME way")
for n in list(VB) + ["one in five unseen"]:
    for w in ("um", "tng", "tng2"): T = load(w, "B_" + n); J["B %s %s" % (n, w)] = q = line(T, T[:, 0] > -1, T[:, 2] * T[:, 3] > 0, BB); print("%-32s %-5s" % (n, w), show(q), "(%d pairs in three views)" % len(T), flush=True)
json.dump(J, open("cir1_forecast.json", "w")); print("\n" + END)
