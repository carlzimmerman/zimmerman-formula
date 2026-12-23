"""CNL1 blind, step 1: hosts, depth, rungs, pairs of both arms. Prints numbers of hosts and pairs only, never a speed.
python3 -W ignore -B blind_pairs.py -> _external_data/cnl1/blind/pairs.npz, blind_pairs.out"""
from blind_lib import *; import wfi7_lib as w
OUT = []
def P(s): print(s, flush=True); OUT.append(s)
def near(a, b, r=3.):
    """which of a lie within r arcsec of one of b (unit vectors)"""
    return np.isfinite(cKDTree(b).query(a, distance_upper_bound=2 * np.sin(np.radians(r / 3600) / 2))[0])
c = w.cat(); ms = (c["fl"] == 0) | (c["fl"] == -1); p, zz, L = depth_fit(c); P("depth: star mass where half are brighter than r 19.5 at z " + " ".join(f"{z:.2f}:{l:.2f}/{depth(p, z):.2f}" for z, l in list(zip(zz, L))[::2]))
h = dict(np.load(os.path.join(EXT, "cnl1", "hosts_all.npz"))); k = (h["z"] > .03) & (h["z"] < .17) & (h["lm"] >= 10.9) & (h["lm"] < 11.7); h = {a: b[k] for a, b in h.items()}; cl = np.where(h["lm"] >= 11.2, 2, 1)
d = np.load(os.path.join(EXT, "lgx1", "hosts.npz")); q = np.isin(d["cl"], (0, 1, 2)); bad = near(vec(h["ra"], h["de"]), vec(d["ra"][q], d["dec"][q])); P(f"hosts class 1, 2 at z 0.03 to 0.17: {(cl == 1).sum():,}, {(cl == 2).sum():,}; LDR3's hosts dropped: {(bad & (cl == 1)).sum():,}, {(bad & (cl == 2)).sum():,}")
h = {a: b[~bad] for a, b in h.items()}; cl = cl[~bad]; nh = len(cl); U = vec(h["ra"], h["de"]); lim = depth(p, h["z"]); far = (h["z"] > .16) | (lim > h["lm"] - 1.)
RMAX = 500.
def pairs(tU, tz, zlo, zhi):
    """all (host, target) within 500 kpc and 7600 km/s"""
    T = cKDTree(tU); I, J, RR, V = [], [], [], []; th = RMAX / 1e3 / da(h["z"])
    for a in range(0, nh, 4000):
        s = slice(a, a + 4000); nb = T.query_ball_point(U[s], 2 * np.sin(th[s] / 2)); n = np.array([len(x) for x in nb]); i = np.repeat(np.arange(len(n)), n) + a; j = np.concatenate([np.array(x, int) for x in nb]); v = C * (tz[j] - h["z"][i]) / (1 + h["z"][i]); g = np.abs(v) < 7600; i, j, v = i[g], j[g], v[g]; R = 2 * np.arcsin(np.linalg.norm(U[i] - tU[j], axis=1) / 2) * da(h["z"][i]) * 1e3; g = R > 30; I.append(i[g]); J.append(j[g]); RR.append(R[g]); V.append(v[g])
    return np.concatenate(I), np.concatenate(J), np.concatenate(RR), np.concatenate(V)
# ---- catalogue
s = np.flatnonzero(ms & (c["z"] > .001) & (c["z"] < .21)); i, j, R, v = pairs(vec(c["ra"][s], c["de"][s]), c["z"][s], 0, 1); j = s[j]; g = (j != h["k"][i]) & (c["lm"][j] > lim[i]) & (c["lm"][j] <= h["lm"][i] - .15); heavy = (c["lm"][j] > h["lm"][i] - .15) & (j != h["k"][i]) & (np.abs(v) < 1500); P(f"catalogue galaxies too heavy to be a companion within 500 kpc and 1500 km/s of a host (the lone rule says none): {heavy.sum()}")
i, j, R, v = i[g], j[g], R[g], v[g]; cnt = (R < 300) & (np.abs(v) < 1000); N = np.bincount(i[cnt], minlength=nh); others = N[i] - cnt
u = np.flatnonzero(~ms); Tu = cKDTree(vec(c["ra"][u], c["de"][u])); nun = np.array([len(x) for x in Tu.query_ball_point(U, 2 * np.sin(.3 / da(h["z"]) / 2))]); Ta = cKDTree(vec(c["ra"], c["de"])); nal = np.array([len(x) for x in Ta.query_ball_point(U, 2 * np.sin(.3 / da(h["z"]) / 2))]); P(f"share of catalogue galaxies within 300 kpc on the sky that have a measured redshift: {1 - nun.sum() / (nal - 1).sum():.3f}")
cat_ = dict(i=i, j=j, R=R, v=v, rg=rung(others), lm=c["lm"][j]); ok0 = lambda r, i: (r > 0) | far[i]
# ---- fresh
f = np.load(os.path.join(EXT, "cnl1", "zpix.npz")); fU = vec(f["ra"], f["de"]); dup = near(fU, vec(c["ra"], c["de"])); T = cKDTree(fU); pr = T.query_pairs(2 * np.sin(np.radians(3 / 3600) / 2), output_type="ndarray"); keep = np.ones(len(fU), bool); keep[np.maximum(pr[:, 0], pr[:, 1])] = False; P(f"fresh redshifts {len(fU):,}; within 3 arcsec of a catalogue galaxy {dup.sum():,}; repeats of one another {(~keep).sum():,}"); keep &= ~dup; ft = np.flatnonzero(keep)
i, j, R, v = pairs(fU[ft], f["z"][ft], 0, 1); fr = dict(i=i, j=ft[j], R=R, v=v, rg=rung(N[i])); hr = rung(N)
for nm, X in (("fresh", fr), ("catalogue", cat_)):
    for q in (2, 1): m = (cl[X["i"]] == q) & (X["R"] < 300) & (np.abs(X["v"]) < 1500) & ok0(X["rg"], X["i"]); P(f"{nm} class {q}: pairs at 30 to 300 kpc within 1500 km/s by rung " + " ".join(str(x) for x in np.bincount(X["rg"][m], minlength=NR)))
for q in (2, 1): m = (cl == q) & ok0(hr, np.arange(nh)); P(f"class {q}: hosts by rung " + " ".join(f"{RUNG[a]}: {((hr == a) & m).sum()} (z {np.median(h['z'][m & (hr == a)]):.3f}, lm {h['lm'][m & (hr == a)].mean():.3f}, red {h['red'][m & (hr == a)].mean():.2f})" for a in range(NR)))
np.savez(os.path.join(TMP, "pairs.npz"), nh=nh, cl=cl, far=far, N=N, lim=lim, p=p, **{"h_" + a: b for a, b in h.items()}, **{"f_" + a: b for a, b in fr.items()}, **{"c_" + a: b for a, b in cat_.items()}); open(os.path.join(HERE, "blind_pairs.out"), "w").write("\n".join(OUT) + "\n")
