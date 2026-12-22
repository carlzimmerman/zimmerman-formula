"""SDA1 shared: SYN14's `far` draws of the real neighbours, rebuilt with its own seeds (positions, masses, rotation, background), plus random velocities for check 1. Reads no measured warp.
The lines that draw the depths follow syn14_forecast.py; the known answer is that its stored pulls come back."""
from sda1_laws import *
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); S14 = os.path.join(ROOT, "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN14_real_discs"); ED = os.path.join(ROOT, "_external_data", "syn14_warps"); sys.path.insert(0, S14)
import syn14_pull as sp
from astropy.io import fits; from scipy.spatial import cKDTree
np.seterr(all="ignore"); C, H0, RMAX, ND = 299792.458, 70.0, 25.0, 8
S = np.load(ED + "/sources.npz"); N = np.load(ED + "/measurement/measurement/new_w1.npz"); c_ = fits.open(ED + "/catalogue/catalogue/warp_match.fits")[1].data[N["warp_match_row"][S["rows"]]]; PHI = np.radians(np.asarray(c_["SERSIC_PHI"], float)); ra, de, z, Mb, gid, cnt = (S[k] for k in ("ra", "dec", "z", "Mb", "gid", "cnt")); gz, sv, own, dD = S["gz"], S["sv"], S["own"], S["dD"]
V = np.stack([np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))], -1); tr = cKDTree(V)
o_ = np.lexsort((-Mb, gid)); first = np.concatenate([[True], gid[o_][1:] != gid[o_][:-1]]); head = np.empty(gid.max() + 1, int); head[gid[o_][first]] = o_[first]; sg = np.arange(-30, 30.001, 0.05)
def depth(rng, R, dv, sig, nd):
    r2 = np.maximum(R, 0.02)[:, None] ** 2 + sg ** 2; p = (1 + (r2 / 7.1 ** 2) ** -0.9) * np.exp(-0.5 * ((dv[:, None] - H0 * sg) / sig[:, None]) ** 2) + 1e-300; cp = np.cumsum(p, 1); u = rng.random((len(R), nd)) * cp[:, -1:]
    j = np.array([np.searchsorted(a, b) for a, b in zip(cp, u)]); return sg[np.minimum(j, len(sg) - 1)] + (rng.random(j.shape) - 0.5) * 0.05
Dz = C * gz[gid] / H0; mid = np.arange(5, 306, 10.); sel = (de > 0) & (de < 60) & (ra > 130) & (ra < 235); om = math.radians(105) * math.sin(math.radians(60)); rb = np.histogram(Dz[sel], np.arange(0, 311, 10.), weights=Mb[sel])[0] / (om / 3 * np.diff(np.arange(0, 311, 10.) ** 3)); BG = lambda D: float(np.interp(D, mid, rb))
def draws(i, nd=ND):
    """own mass; positions [nd, j, 3] Mpc (axis, along the disc, depth); masses; background; rotations; group number of each neighbour, own group's number, and each neighbour's group spread"""
    rng = np.random.default_rng(1000 + i); me = own[i]; D = dD[i]; u = V[me]; E_ = np.array([-math.sin(math.radians(ra[me])), math.cos(math.radians(ra[me])), 0]); N_ = np.cross(u, E_); v = N_ * math.sin(PHI[i]) - E_ * math.cos(PHI[i]); m = N_ * math.cos(PHI[i]) + E_ * math.sin(PHI[i])
    J = np.array(tr.query_ball_point(u, min(22.0 / D, 1.0))); dv = C * (gz[gid[J]] - gz[gid[me]]); J = J[(np.abs(dv) < 2200) | (gid[J] == gid[me])]; J = J[J != me]
    sepj = np.linalg.norm(V[J] - u, axis=1) * D; ng = J[sepj < 5]; far = np.unique(gid[J[sepj >= 5]]); hj = head[far]; hj = hj[~np.isin(far, gid[ng]) & (hj != me)]; J = np.concatenate([ng, hj]); mass = np.concatenate([Mb[ng], S["gM"][gid[hj]]]); lump = np.concatenate([np.zeros(len(ng), bool), np.ones(len(hj), bool)])
    if len(J) == 0: return Mb[me], np.zeros((nd, 0, 3)), mass, BG(D), [None] * nd, gid[J], gid[me], sv[gid[J]], lump
    P2 = (V[J] - u) @ np.stack([v, m], 1) * D; h0 = head[gid[me]]; ph = (V[h0] - u) @ np.stack([v, m], 1) * D
    gs, gi = np.unique(gid[J], return_inverse=True); hs = head[gs]; pg = (V[hs] - u) @ np.stack([v, m], 1) * D; Rg_ = np.linalg.norm(pg - ph, axis=1); dg = C * (gz[gs] - gz[gid[me]])
    sG = depth(rng, Rg_, dg, np.sqrt(283.0 ** 2 + np.where(cnt[gs] > 2, sv[gs], 0) ** 2 / np.maximum(cnt[gs], 1) + 0 * dg), ND); sG[gs == gid[me]] = 0
    Rm = np.linalg.norm(P2 - pg[gi], axis=1); sM = depth(rng, Rm, C * (z[J] - gz[gid[J]]), np.sqrt(283.0 ** 2 + (1.5 * sv[gid[J]]) ** 2), ND); sM[J == hs[gi]] = 0
    s0 = np.zeros(ND) if h0 == me else depth(rng, np.array([np.linalg.norm(ph)]), np.array([C * (z[me] - gz[gid[me]])]), np.array([math.hypot(283.0, 1.5 * sv[gid[me]])]), ND)[0]
    X = np.stack([np.column_stack([P2, sG[gi, d] + sM[:, d] - s0[d]]) for d in range(ND)]); rot = []
    for d in range(ND): rot.append(sp.randrot(rng) if (np.linalg.norm(X[d], axis=1) < RMAX).any() else None)
    return Mb[me], X[:nd], mass, BG(D), rot[:nd], gid[J], gid[me], sv[gid[J]], lump
