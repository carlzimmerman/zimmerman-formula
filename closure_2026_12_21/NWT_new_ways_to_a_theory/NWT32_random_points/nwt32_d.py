#!/usr/bin/env python3
"""NWT32 addendum, step 2 (after WORDS.md, before part C): why NWT30's footprint points showed a signal. Its own points stacked with this lane's code and split; the same rule applied to this lane's points; the true noise of the sum.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from nwt32_lib import *
import healpy as hp, time
from scipy.spatial import cKDTree
from astropy.io import fits
P = Out("nwt32_d"); P(__doc__.split("\n")[0]); T0 = time.time(); l = np.load(os.path.join(C, "lens.npz")); NP, NN = int(l["npatch"]), int(l["npn"]); f = np.load(os.path.join(C, "points.npz")); q = np.load(os.path.join(C, "n30.npz"))
b = fits.open(os.path.join(DD, "KiDS_DR4_brightsample.fits"))[1].data; z_ = np.array(b["zphot_ANNz2"]); g = (np.array(b["masked"]) == 0) & (z_ > 0) & (z_ < 0.5); gt = cKDTree(unit(np.array(b["RAJ2000"], float)[g], np.array(b["DECJ2000"], float)[g])); am = lambda x: 2 * np.sin(np.radians(x / 60) / 2)
ptree = cKDTree(unit(f["ra"][:600000], f["dec"][:600000])); ngal = lambda r, d: np.concatenate([gt.query_ball_point(unit(r[i:i+500000], d[i:i+500000]), am(1.0), return_length=True) for i in range(0, len(r), 500000)])
s = Src("D", s2=-1.0); SE2 = float(np.average((s.e[:, 0] ** 2 + s.e[:, 1] ** 2) / 2, weights=s.w ** 2)); kf = k_table(s.zb, s.w); kp = k_table(s.zb, s.w, om=0.3, point=True)
F = lambda v: f"{v[0]:+.3f} +- {v[1]:.3f} ({v[0]/v[1]:+.1f})"
def S(a, col="t", r=slice(12, 15)): x = a[:, r]; r_, e, _ = jack(x[..., Q[col]].sum((1, 2)), x[..., 0].sum((1, 2))); return float(r_), float(e)
def pn(a, r=slice(12, 15)): x = a[:, r].sum((0, 1, 2)); return float(np.sqrt(x[1] * SE2) / x[0])
def do(name, ra, dec, z, k, om):
    pt = f["patch"][:600000][ptree.query(unit(ra, dec))[1]].astype(int); n = ngal(ra, dec); c = np.minimum(n, 3); a, _ = stack(s, ra, dec, z, k, [pt, c * NP + pt], om=om); A = a[0]; B = a[1].reshape(4, NP, 15, 5, NQ)
    P(f"{name}: {len(ra):,} points; S {F(S(A))}, pair noise {pn(A):.3f}; rings 1.89 {F(S(A,r=slice(13,14)))} (pair {pn(A,slice(13,14)):.3f}), 2.57 {F(S(A,r=slice(14,15)))} (pair {pn(A,slice(14,15)):.3f}); north {F(S(A[:NN]))} south {F(S(A[NN:]))}"); P(f"     bright galaxies within 1 arcmin: mean {n.mean():.3f}, shares of 0, 1, 2, 3+ {np.round(np.bincount(c)/len(c),3)}; S by class " + " | ".join(F(S(x)) for x in B)); return n.mean(), S(A)
base = ngal(f["ra"][:2000000], f["dec"][:2000000]).mean(); P(f"this lane's P1 points: bright galaxies within 1 arcmin {base:.4f}")
do("NWT30's own WrU points, its estimator (point Z_B, Omega_m 0.3)", q["WrU_ra"], q["WrU_dec"], q["WrU_z"], kp, 0.3); do("NWT30's own WrU points, this lane's estimator", q["WrU_ra"], q["WrU_dec"], q["WrU_z"], kf, 0.2793); do("NWT30's own VrU points, this lane's estimator", q["VrU_ra"], q["VrU_dec"], q["VrU_z"], kf, 0.2793)
rng = np.random.default_rng(9); n = len(q["X_ra"]); do("4 million points by NWT30's rule, other seed", q["X_ra"], q["X_dec"], l["z"][rng.integers(0, len(l["z"]), n)], kf, 0.2793)
# the first million and a half of this lane's points thinned to one million: how far does one such set scatter?
pp = np.concatenate([np.load(os.path.join(C, f"pp_D_{i}of4.npy")) for i in range(4)]); ix = rng.permutation(len(pp))[:10_000_000].reshape(10, -1); v = [pp[i, 3].sum(dtype="f8") / pp[i, 0].sum(dtype="f8") for i in ix]; P(f"ten separate sets of one million of this lane's points: S = {np.round(v,3)}, scatter {np.std(v,ddof=1):.3f}")
# true noise of the sum: four fresh rotations of every ellipticity
f1 = np.random.default_rng(77).uniform(0, 2 * np.pi, (4, s.n)); e0 = s.e[:, :2].copy()
for i in range(4): s.e[:, 2 * i] = e0[:, 0] * np.cos(f1[i]) - e0[:, 1] * np.sin(f1[i]); s.e[:, 2 * i + 1] = e0[:, 0] * np.sin(f1[i]) + e0[:, 1] * np.cos(f1[i])
del f1; n = 5_183_320; mk = f["mask"][:n]; pt = f["patch"][:n].astype(int); a, _ = stack(s, f["ra"][:n], f["dec"][:n], l["z"][f["lens"][:n]], kf, [pt, np.where(mk, pt, -1)])
for nm, A in zip(("P1", "P3"), a):
    for t, r in (("1.2 to 3 Mpc", slice(12, 15)), ("1.89", slice(13, 14)), ("2.57", slice(14, 15))): x = A[:, r].sum((0, 1, 2)); d = x[5:13] / x[0]; P(f"  {nm}, half the points, rotated ellipticities, {t}: eight draws {np.round(d,3)}; rms {np.sqrt(np.mean(d**2)):.4f}, patch error {np.mean([S(A, c_, r)[1] for c_ in ('t','ct','rt','pt')]):.4f}, pair noise {pn(A, r):.4f}")
P(f"[{time.time()-T0:.0f} s]"); P.save()
