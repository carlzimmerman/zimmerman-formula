#!/usr/bin/env python3
"""CNL1 step 2: faint companions that are not in the group catalogue (DESI DR1 zpix, fetched for LDR3) round every lone galaxy of log star mass 10.6 to 11.7, z 0.03 to 0.175. LDR3's rules: not a catalogue galaxy, 3 arcsec, 30 to 450 kpc. Speeds are written to disk and not looked at; only counts are printed. python3 -W ignore -B cnl1_fresh.py -> _external_data/cnl1/fresh.npz (outside git), cnl1_fresh.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
from cnl1_lib import *; import glob; from astropy.io import fits; from wfi7_lib import lone; O = []
def P(s): print(s, flush=True); O.append(s)
def slices(d):
    o = []
    for f in sorted(glob.glob(os.path.join(d, "zpix_ra*.csv"))): r = np.loadtxt(f, delimiter=",", skiprows=1, usecols=(0,), dtype=np.int64, ndmin=1); x = np.loadtxt(f, delimiter=",", skiprows=1, usecols=(1, 2, 3), ndmin=2); o.append((r, x))
    return np.concatenate([a for a, _ in o]), *np.concatenate([b for _, b in o]).T
if __name__ == "__main__":
    c = cat(); lim = depth(c, 50); ms = (c["fl"] == 0) | (c["fl"] == -1); f = os.path.join(XC, "hosts_all.npz")
    if not os.path.exists(f): h = np.flatnonzero(ms & (c["z"] > .03) & (c["z"] < .20) & (c["lm"] >= EB[0]) & (c["lm"] < EB[-1])); h = h[lone(c, h)]; np.savez(f, k=h, ra=c["ra"][h], de=c["de"][h], z=c["z"][h], lm=c["lm"][h], red=c["q"][h] > 0)
    H = dict(np.load(f)); n = len(H["z"]); I, J, R, V = realpairs(c, H, lim); N, B = count(I, R, V, n); kl = np.searchsorted(EB, H["lm"], side="right") - 1
    g = os.path.join(XC, "zpix.npz")
    if not os.path.exists(g): t, ra, de, z = slices(os.path.join(EXT, "ldr3_zpix_2026_12_22", "raw")); D = fits.open(os.environ["WFI7_CAT"], memmap=True)[1].data; k = ~np.isin(t, np.array(D["TARGETID"])) & (z > .012); np.savez(g, ra=ra[k], de=de[k], z=z[k], tid=t[k])
    Q = np.load(g); U = uv(Q["ra"], Q["de"]); zq = Q["z"]; k = cKDTree(uv(c["ra"], c["de"])).query(U)[0] > np.radians(3 / 3600); n0 = (~k).sum(); U, zq = U[k], zq[k]; b = cKDTree(U).query_pairs(np.radians(3 / 3600), output_type="ndarray"); k = np.ones(len(zq), bool); k[b[:, 1]] = False; U, zq = U[k], zq[k]; P(f"redshifts not in the group catalogue: {len(zq):,} (dropped {n0:,} within 3 arcsec of a catalogue galaxy, {(~k).sum():,} second redshifts)")
    use = np.flatnonzero(H["z"] < .17); T = cKDTree(U); u = uv(H["ra"], H["de"])[use]; DA = DC(H["z"][use]) / (1 + H["z"][use]); L = T.query_ball_point(u, .45 / DA, workers=3); a = np.repeat(np.arange(len(use)), [len(x) for x in L]); j = np.concatenate([np.array(x, int) for x in L]); r = np.sqrt(((U[j] - u[a]) ** 2).sum(1)) * DA[a] * 1e3; v = C * (zq[j] - H["z"][use][a]) / (1 + H["z"][use][a]); o = {}
    for tag, sh in (("", 0.), ("_up", 6000.), ("_dn", -6000.)): k = (np.abs(v - sh) < 2000) & (r > 30) & (r < 450); o.update({"i" + tag: use[a[k]].astype("i4"), "R" + tag: r[k].astype("f4"), "dv" + tag: (v[k] - sh).astype("f4")})
    np.savez(os.path.join(XC, "fresh.npz"), N=N, B=B, kl=kl, **o); P(f"lone hosts nearer than z 0.17: {len(use):,}")
    for c_ in range(NC): P(f"class {c_}: hosts by catalogue companions 0 / 1 / 2 / 3-4 / 5-7 / 8+: " + " / ".join(f"{int(((kl == c_) & (H['z'] < .17) & (N >= p) & (N <= q)).sum()):,}" for p, q in ((0, 0), (1, 1), (2, 2), (3, 4), (5, 7), (8, 99))) + "; fresh pairs 30 to 300 kpc within 1000 km/s (moved by 6000 km/s, mean of two): " + " / ".join(f"{int((s0 := (kl[o['i']] == c_) & (N[o['i']] >= p) & (N[o['i']] <= q) & (o['R'] < 300) & (np.abs(o['dv']) < 1000)).sum()):,} ({sum(((kl[o['i' + t]] == c_) & (N[o['i' + t]] >= p) & (N[o['i' + t]] <= q) & (o['R' + t] < 300) & (np.abs(o['dv' + t]) < 1000)).sum() for t in ('_up', '_dn')) / 2:.0f})" for p, q in ((0, 0), (1, 1), (2, 2), (3, 4), (5, 7), (8, 99))))
    open(os.path.join(HC, "cnl1_fresh.out"), "w").write("\n".join(O) + "\n")
