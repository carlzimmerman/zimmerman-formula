"""SYN14 step 4: the extra pull on each real disc, with sign, along its axis v = N sin(phi) - E cos(phi) and along the disc. python3 -B syn14_forecast.py <run> <part> <parts> ; python3 -B syn14_forecast.py <run> join. Reads no measured warp.
run: main (n = 8, 10; 24 draws of the depths), far (no reach limit; 8 draws, neighbours to 25 Mpc), bright (main without the galaxies of unknown magnitude, 8 draws)."""
from syn14_pull import *
import time
ED = os.path.join(HERE, *[".."] * 3, "_external_data", "syn14_warps"); run, part = sys.argv[1], sys.argv[2]
CASES = {"main": [("canonical", 8), ("alt", 8), ("canonical", 10), ("alt", 10)], "bright": [("canonical", 8), ("alt", 8)], "far": [("canonical", 0), ("alt", 0)]}[run]; ND = {"main": 24, "bright": 8, "far": 8}[run]; RMAX = 25.0 if run == "far" else 6.0
if part == "join":
    import glob
    Z = [np.load(ED + f"/fc_{run}_{k}.npz") for k in range(int(sys.argv[3]))]; o = np.argsort(np.concatenate([z["idx"] for z in Z])); out = {k: np.concatenate([z[k] for z in Z])[o] for k in Z[0].files}
    assert (out["idx"] == np.arange(len(o))).all(); np.savez(ED + f"/fc_{run}.npz", **out); q = lambda v: np.percentile(v, [16, 50, 84]); L = [f"SYN14 forecast, run {run}: {len(o)} discs, {ND} draws; neighbours used per draw {q(out['nn'])}"]
    for k, (f, n) in enumerate(CASES): a = out["dA"][:, :, k]; m = a.mean(1); L.append(f"{f:9s} n {n:2d}: |dA| (16, 50, 84) {q(np.linalg.norm(a,axis=2).ravel())} m/s^2; along the axis, mean over draws, |.| {q(np.abs(m[:,0]))}; spread of the draws {q(a[:,:,0].std(1))}")
    print("\n".join(L)); open(os.path.join(HERE, f"syn14_forecast_{run}.out"), "w").write("\n".join(L) + "\n"); sys.exit()
from astropy.io import fits; from scipy.spatial import cKDTree
C, H0 = 299792.458, 70.0; S = np.load(ED + "/sources.npz"); keep = S["known"] | np.isin(np.arange(len(S["z"])), S["own"]) if run == "bright" else np.ones(len(S["z"]), bool)
N = np.load(ED + "/measurement/measurement/new_w1.npz"); c = fits.open(ED + "/catalogue/catalogue/warp_match.fits")[1].data[N["warp_match_row"][S["rows"]]]; PHI = np.radians(np.asarray(c["SERSIC_PHI"], float)); ra, de, z, Mb, gid, cnt = (S[k] for k in ("ra", "dec", "z", "Mb", "gid", "cnt")); gz, sv = S["gz"], S["sv"]; own = S["own"]; dD = S["dD"]
V = np.stack([np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))], -1); tr = cKDTree(V)
o_ = np.lexsort((-Mb, gid)); first = np.concatenate([[True], gid[o_][1:] != gid[o_][:-1]]); head = np.empty(gid.max() + 1, int); head[gid[o_][first]] = o_[first]           # heaviest galaxy of each group
sg = np.arange(-30, 30.001, 0.05)
def depth(rng, R, dv, sig, nd):
    """line-of-sight offsets [k, nd] in Mpc: (1 + xi(r)) times a Gaussian in dv - H0 s; xi = (r/7.1 Mpc)^-1.8"""
    r2 = np.maximum(R, 0.02)[:, None] ** 2 + sg ** 2; p = (1 + (r2 / 7.1 ** 2) ** -0.9) * np.exp(-0.5 * ((dv[:, None] - H0 * sg) / sig[:, None]) ** 2) + 1e-300; cp = np.cumsum(p, 1); u = rng.random((len(R), nd)) * cp[:, -1:]
    j = np.array([np.searchsorted(a, b) for a, b in zip(cp, u)]); return sg[np.minimum(j, len(sg) - 1)] + (rng.random(j.shape) - 0.5) * 0.05
Dz = C * gz[gid] / H0; mid = np.arange(5, 306, 10.); sel = (de > 0) & (de < 60) & (ra > 130) & (ra < 235); om = math.radians(105) * math.sin(math.radians(60)); rb = np.histogram(Dz[sel], np.arange(0, 311, 10.), weights=Mb[sel])[0] / (om / 3 * np.diff(np.arange(0, 311, 10.) ** 3)); BG = lambda D: float(np.interp(D, mid, rb))
k_, K_ = int(part), int(sys.argv[3]); idx = np.arange(len(own))[k_::K_]; out = np.zeros((len(idx), ND, len(CASES), 3)); nn = np.zeros(len(idx)); near = np.zeros((len(idx), 3)); t0 = time.time()
for a, i in enumerate(idx):
    rng = np.random.default_rng(1000 + i); me = own[i]; D = dD[i]; u = V[me]; E_ = np.array([-math.sin(math.radians(ra[me])), math.cos(math.radians(ra[me])), 0]); N_ = np.cross(u, E_); v = N_ * math.sin(PHI[i]) - E_ * math.cos(PHI[i]); m = N_ * math.cos(PHI[i]) + E_ * math.sin(PHI[i]); B = np.stack([v, m, u])
    rad = (22.0 if run == "far" else 5.8) / D; J = np.array(tr.query_ball_point(u, min(rad, 1.0))); J = J[keep[J]]; dv = C * (gz[gid[J]] - gz[gid[me]]); J = J[(np.abs(dv) < (2200 if run == "far" else 1500)) | (gid[J] == gid[me])]; J = J[J != me]
    if run == "far":                                             # groups further than 5 Mpc on the sky count as one lump at their heaviest member
        sepj = np.linalg.norm(V[J] - u, axis=1) * D; ng = J[sepj < 5]; far = np.unique(gid[J[sepj >= 5]]); hj = head[far]; hj = hj[~np.isin(far, gid[ng]) & (hj != me)]; J = np.concatenate([ng, hj]); mass = np.concatenate([Mb[ng], S["gM"][gid[hj]]])
    else: mass = Mb[J]
    if len(J) == 0: continue
    P2 = (V[J] - u) @ np.stack([v, m], 1) * D; h0 = head[gid[me]]; ph = (V[h0] - u) @ np.stack([v, m], 1) * D
    gs, gi = np.unique(gid[J], return_inverse=True); hs = head[gs]; pg = (V[hs] - u) @ np.stack([v, m], 1) * D; Rg_ = np.linalg.norm(pg - ph, axis=1); dg = C * (gz[gs] - gz[gid[me]])
    sG = depth(rng, Rg_, dg, np.sqrt(283.0 ** 2 + np.where(cnt[gs] > 2, sv[gs], 0) ** 2 / np.maximum(cnt[gs], 1) + 0 * dg), ND); sG[gs == gid[me]] = 0                                  # heads of the groups, against the head of the disc's group
    Rm = np.linalg.norm(P2 - pg[gi], axis=1); sM = depth(rng, Rm, C * (z[J] - gz[gid[J]]), np.sqrt(283.0 ** 2 + (1.5 * sv[gid[J]]) ** 2), ND); sM[J == hs[gi]] = 0
    s0 = np.zeros(ND) if h0 == me else depth(rng, np.array([np.linalg.norm(ph)]), np.array([C * (z[me] - gz[gid[me]])]), np.array([math.hypot(283.0, 1.5 * sv[gid[me]])]), ND)[0]
    for d in range(ND):
        X = np.column_stack([P2, sG[gi, d] + sM[:, d] - s0[d]]); r = np.linalg.norm(X, axis=1); q = r < RMAX; nn[a] += q.sum() / ND
        if q.any(): out[a, d] = pull(Mb[me], X[q], mass[q], CASES, rmax=RMAX * (1 if run != "far" else 2), rot=randrot(rng), bg=BG(D) if run == "far" else 0.0)
    r2 = np.linalg.norm(P2, axis=1); j = int(np.argmin(r2)); near[a] = r2[j] / D * 206265, r2[j] * 1e3, mass[j] / Mb[me]
np.savez(ED + f"/fc_{run}_{k_}.npz", idx=idx, dA=out, nn=nn, near=near); print(f"{run} part {k_}: {len(idx)} discs, {time.time()-t0:.0f} s", flush=True)
