"""CLF5: how many of the light's sources lie behind both the lone galaxies and WGH1's pairs (section 5)? Positions only. python3 -B clf5_common.py -> clf5_common.out"""
from clf5_lib import *; sys.path.insert(0, os.path.join(UP, "FSK1_crowding_on_fresh_sky")); from fsk1_shear import DC, W as WF; from scipy.spatial import cKDTree
x = np.load(os.path.join(WF, "legacy_north.npy"), mmap_mode="r")[:, ::40]; x = np.array(x[:6]); x = x[:, x[4] > 0]; uv = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]; T_ = cKDTree(uv(x[0], x[1])); L = np.load(OUTD + "/lenses.npz"); p = np.load(os.path.join(EXT, "wgh1", "pairs.npz")); N = {}
for nm, ra, de, z in (("lone", L["ra"], L["de"], L["z"]), ("pairs", *(np.concatenate([p[f"{g}_{k}"].ravel() if k != "z" else np.repeat(p[f"{g}_z"], 2) for g in ("near", "mid", "far")]) for k in ("ra", "de", "z")))):
    n = np.zeros(x.shape[1]); DA = DC(z) / (1 + z)
    for a in range(0, len(z), 2000):
        for q, v in zip(range(a, a + 2000), T_.query_ball_point(uv(ra[a:a + 2000], de[a:a + 2000]), .63 / DA[a:a + 2000])): v = np.array(v, int); n[v[x[5, v] > z[q] + .2]] += 1
    N[nm] = n
both = (N["lone"] > 0) & (N["pairs"] > 0); s = f"one source in 40, {x.shape[1]:,}: behind a lone galaxy within 630 kpc {np.mean(N['lone'] > 0):.3f}, behind a member of a pair {np.mean(N['pairs'] > 0):.3f}; of the lone galaxies' source uses {N['lone'][both].sum() / N['lone'].sum():.3f} are sources that a pair uses too, of the pairs' {N['pairs'][both].sum() / N['pairs'].sum():.3f}"
k = cKDTree(uv(L["ra"], L["de"])).query(uv(np.concatenate([p[g + "_ra"].ravel() for g in ("near", "mid", "far")]), np.concatenate([p[g + "_de"].ravel() for g in ("near", "mid", "far")])))[0]; s += f"\nlone galaxies that are also members of a pair: {(k < 1e-7).sum()}"; print(s); open(HERE + "/clf5_common.out", "w").write(s + "\n")
