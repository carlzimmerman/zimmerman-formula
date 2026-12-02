#!/usr/bin/env python3
"""DR4MWV1: (a) the stars beyond 34.5 kpc in the DR3 and DR4 disc samples; (b) why the 7.5-8.5 kpc bins differ between
linear covariance propagation and the script's Monte Carlo (own Monte Carlo, same recipe, own frame code).
  python3 -B mwv1_far_bin_and_cov.py CATALOGUE.fits PM.csv      Reads only; prints; no network."""
import math, sys, socket
socket.socket.connect = socket.create_connection = lambda *a, **k: (_ for _ in ()).throw(RuntimeError("no network"))
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from mwv1_independent_curve import load, with_dr4, galcen, disc_mask, lin_cov
cat, pm = sys.argv[1:3]
D3 = load(cat); D4 = with_dr4(D3, pm)
for tag, D in (("DR3", D3), ("DR4", D4)):
    R, phi, z, vR, vphi, vz = galcen(D["ra"], D["dec"], D["plx"], D["pmra"], D["pmdec"], D["rv"]); d = disc_mask(D, R, phi, z, vz)
    far = d & (R >= 34.5)
    print(f"{tag}: disc stars with R >= 34.5 kpc: {far.sum()}; disc R max {R[d].max():.2f}; stars in [27.5, 34.5): {(d & (R >= 27.5) & (R < 34.5)).sum()}")
    for i in np.where(far)[0]:
        print(f"   id {D['sid'][i]} R {R[i]:.2f} z {z[i]:+.2f} |z|/R {abs(z[i]) / R[i]:.4f} (tan 6 deg {math.tan(math.radians(6)):.4f}) vz {vz[i]:+.3f} vR {vR[i]:+.1f} vphi {vphi[i]:+.1f} plx {D['plx'][i]:.4f}+-{D['eplx'][i]:.4f}")
# (b) covariance in the bins near R0
R, phi, z, vR, vphi, vz = galcen(D4["ra"], D4["dec"], D4["plx"], D4["pmra"], D4["pmdec"], D4["rv"]); d = disc_mask(D4, R, phi, z, vz)
idx = np.where(d)[0]
CRR, Cpp = lin_cov(D4, d)
rng = np.random.default_rng(1); NMC = 50
S = {k: D4[k][idx] for k in D4 if isinstance(D4[k], np.ndarray) and D4[k].shape == D4["ra"].shape}
n = len(idx); e1 = rng.standard_normal((NMC, n)); e2 = rng.standard_normal((NMC, n))
pa = S["pmra"] + S["epmra"] * e1; pd = S["pmdec"] + S["epmdec"] * (S["rho"] * e1 + np.sqrt(np.clip(1 - S["rho"] ** 2, 0, None)) * e2)
pl = S["plx"] + S["eplx"] * rng.standard_normal((NMC, n)); pl = np.where(pl > 0.01, pl, 0.01); rv = S["rv"] + S["erv"] * rng.standard_normal((NMC, n))
t = lambda A: np.broadcast_to(A, (NMC, n)).ravel()
o = galcen(t(S["ra"]), t(S["dec"]), pl.ravel(), pa.ravel(), pd.ravel(), rv.ravel())
mR, mP = o[3].reshape(NMC, n), o[4].reshape(NMC, n)
CRRm, Cppm = mR.var(axis=0), mP.var(axis=0)
Rd = R[d]; dist = 1 / D4["plx"][d]
for a, b in ((6.0, 6.5), (7.5, 8.0), (8.0, 8.5), (15.0, 15.5), (20.0, 20.5)):
    k = (Rd >= a) & (Rd < b); fs = k & (dist > 8.178)
    print(f"bin [{a},{b}): N {k.sum()}, of which beyond the Galactic centre (d > R0) {fs.sum()}; mean C_phiphi linear {Cpp[k].mean():.1f}, own MC {Cppm[k].mean():.1f}; "
          f"mean C_RR linear {CRR[k].mean():.1f}, own MC {CRRm[k].mean():.1f} (km/s)^2; far-side stars' mean parallax S/N {np.mean(D4['plx'][d][fs] / D4['eplx'][d][fs]) if fs.any() else float('nan'):.1f}")
# (c) which stars carry the Monte Carlo variance in the 7.5-8.5 kpc bins
for a, b in ((7.5, 8.0), (8.0, 8.5)):
    k = np.where((Rd >= a) & (Rd < b))[0]; top = k[np.argsort(Cppm[k])[::-1][:5]]
    tot = Cppm[k].sum()
    print(f"bin [{a},{b}): five largest MC C_phiphi carry {Cppm[top].sum() / tot:.1%} of the bin's sum")
    for j in top:
        print(f"   C_phiphi MC {Cppm[j]:.0f}, linear {Cpp[j]:.1f}; distance {dist[j]:.3f} kpc, parallax {S['plx'][j]:.3f} +- {S['eplx'][j]:.3f} mas (S/N {S['plx'][j] / S['eplx'][j]:.1f})")
