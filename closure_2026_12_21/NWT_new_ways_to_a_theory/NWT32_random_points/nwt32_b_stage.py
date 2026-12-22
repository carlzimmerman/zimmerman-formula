#!/usr/bin/env python3
"""NWT32 part B, stage: sums around the random points, by patch, for every split. python3 nwt32_b_stage.py CAT SET PART NPARTS
 CAT D or L (Legacy); SET P (points kept by P1), G (points that follow the bright sample), E (everywhere).
Ring density for P2 is counted with the DR4.1 catalogue. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from nwt32_lib import *
import time
cat, st, part, nparts = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); T0 = time.time()
l = np.load(os.path.join(C, "lens.npz")); NP = int(l["npatch"]); f = np.load(os.path.join(C, {"P": "points.npz", "G": "points_G.npz", "E": "points_E.npz"}[st])); n = len(f["ra"]); sl = slice(n * part // nparts, n * (part + 1) // nparts)
F = {k: f[k][sl] for k in f.files}; ra, dec = F["ra"], F["dec"]; z = l["z"][F["lens"]]; mb = l["mbin"][F["lens"]].astype(int); pt = F["patch"].astype(int); north = pt < int(l["npn"]); d = Src("D", light=True); kf = k_table(d.zb, d.w)
def cls(c, n_): return np.where((c >= 0) & (c < n_), np.clip(c, 0, n_ - 1) * NP + pt, -1)
if st == "P":
    N = count(d, ra, dec, z, 0.5, 3.0); th = np.degrees((1 + z) / chi_of(0.2793)(z)); a = np.pi * (9 - 0.25) * th ** 2
    np.save(os.path.join(C, f"ringden_{part}of{nparts}.npy"), (N / a).astype("f4")); nb = np.array([np.median((N / a)[(~north) & (F["dedge"] > 1)]), np.median((N / a)[north & (F["dedge"] > 1)])]); 
    rd = (N / a) / nb[north.astype(int)]; P2 = (rd >= 0.85) & (rd <= 1.15); P3 = F["mask"]; ro = 3 * th; P5 = P3 & (F["dedge"] > ro + 0.1); A = np.ones(len(ra), bool)
    print("ring density medians", nb, "shares P2 P3 P4 P5", P2.mean(), P3.mean(), (P2 & P3).mean(), P5.mean(), flush=True)
    ch = np.stack([A, P2, P3, P2 & P3, P5]); S = [np.where(c & (mb >= 0), np.maximum(mb, 0) * NP + pt, -1) for c in ch]
    e = np.digitize(F["dedge"] / ro, [0.5, 1.0, 2.0]); h = np.digitize(F["dhole"], [2.0, 4.0, 7.0]); t = np.digitize(F["dtile"], [0.25, 0.4, 0.55]); g = np.minimum(F["ng"], 3); dn = np.digitize(rd, [0.7, 0.85, 1.0, 1.15])
    names = ["P1", "P2", "P3", "P4", "P5"] + [f"{a_}_{b}" for a_ in ("edge", "hole", "tile", "ngal", "dens") for b in ("P1", "P3")]
    for c, k_ in ((e, 4), (h, 4), (t, 4), (g, 4), (dn, 5)):
        for q in (A, P3): S.append(cls(np.where(q, c, -1), k_))
else: names = [st] + (["G_P3"] if st == "G" else []); S = [np.where(mb >= 0, np.maximum(mb, 0) * NP + pt, -1)] + ([np.where((mb >= 0) & F["mask"], np.maximum(mb, 0) * NP + pt, -1)] if st == "G" else [])
if cat == "D": del d; s = Src("D", s2=-1.0)
else: del d; s = SrcMap()
print(f"{cat} {st} {part}: {len(ra):,} points [{time.time()-T0:.0f} s]", flush=True)
a, pp = stack(s, ra, dec, z, kf, S, per_point=(st == "P")); out = {}
for nme, q in zip(names, a): k_ = max(4, int(np.ceil(len(q) / NP))); b = np.zeros((k_ * NP,) + q.shape[1:]); b[:len(q)] = q; out[nme] = b.reshape(k_, NP, 15, 5, NQ)
np.savez_compressed(os.path.join(C, f"B_{cat}_{st}_{part}of{nparts}.npz"), **out)
if pp is not None and cat == "D": np.save(os.path.join(C, f"pp_{cat}_{part}of{nparts}.npy"), pp)
print(f"done [{time.time()-T0:.0f} s]", flush=True)
