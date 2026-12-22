"""Step 2: counts only. Measured share of targets against distance from the host; floor share per ring from offset windows."""
from b_common import *
from scipy.spatial import cKDTree
out = []
def P(s): print(s, flush=True); out.append(s)
d = np.load(os.path.join(CACHE, "b1.npz")); c = read_desi(); u = unit(c["RA"], c["DEC"]); H = d["H"]; da = dang(d["z"])
ok = np.isfinite(d["wv"]) & d["red"] & d["lone"] & (d["lm"] >= 10.3) & (d["lm"] < 11.8); h = np.flatnonzero(ok); T = cKDTree(u)
RG = np.array([15, 30, 50, 75, 130, 200, 300, 500.]); P("measured share of targets 1 mag or more fainter than the host, by distance (kpc) " + " ".join(f"{a:.0f}-{b:.0f}" for a, b in zip(RG[:-1], RG[1:])))
for zl, zh in ((.02, .06), (.06, .1), (.1, .16)):
    g = h[(d["z"][h] > zl) & (d["z"][h] < zh)]; N = np.zeros(len(RG) - 1); M = N.copy()
    for a in range(0, len(g), 3000):
        gg = g[a:a + 3000]; nb = T.query_ball_point(u[H[gg]], .5 / da[gg]); i = np.repeat(gg, [len(x) for x in nb]); j = np.concatenate([np.asarray(x, int) for x in nb]); k = (j != H[i]) & (c["APP_MAG_R"][j] >= d["ap"][i] + 1); i, j = i[k], j[k]; R = np.sqrt(((u[j] - u[H[i]]) ** 2).sum(1)) * da[i] * 1e3; N += np.histogram(R, RG)[0]; M += np.histogram(R[c["meas"][j]], RG)[0]
    P(f"  z {zl}-{zh}: " + " ".join(f"{m/n:.3f}" for m, n in zip(M, N)) + "   targets " + " ".join(f"{x:.0f}" for x in N))
RI = np.array([30, 75, 130, 200, 300.]); i, dv, R = d["PI"], np.abs(d["PD"]), d["PR"]; fa = d["pap"] >= d["ap"][i] + 1; dvs = d["PD"]
P("pairs 30-300 kpc within 2000 km/s, and share of floor per ring from windows centred on -6000 and +6000 km/s (counts only)")
for b in range(NB):
    m = ok[i] & (d["lm"][i] >= EDGES[b]) & (d["lm"][i] < EDGES[b + 1]) & fa; n0 = np.histogram(R[m & (dv < 2000)], RI)[0]; n1 = np.histogram(R[m & (np.abs(dvs - 6000) < 2000)], RI)[0]; n2 = np.histogram(R[m & (np.abs(dvs + 6000) < 2000)], RI)[0]
    P(f"  bin {EDGES[b]}-{EDGES[b+1]}: hosts with a pair {len(np.unique(i[m & (dv < 2000) & (R > 30) & (R < 300)]))}, pairs {n0.sum()} per ring {n0}, floor share {np.round(.5*(n1+n2)/n0,3)}; near {np.round(n2/n0,3)} far {np.round(n1/n0,3)}")
open(os.path.join(CACHE, "b2_counts.txt"), "w").write("\n".join(out) + "\n")
