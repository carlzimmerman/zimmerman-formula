#!/usr/bin/env python3
"""NWT32 controls: C0 sign of e2, C1 counter against a slow direct sum, C2 planted shear, C3 rotated ellipticities.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from nwt32_lib import *
import time
P = Out("nwt32_ctrl"); P(__doc__.split("\n")[0]); T0 = time.time(); ok = True
s = Src("D"); kf = k_table(s.zb, s.w); kp = k_table(s.zb, s.w, point=True); P(f"sources {s.n:,}; 1/k at z 0.1 0.2 0.3 0.4: {np.round(1/kf(np.array([.1,.2,.3,.4])),0)}; point Z_B {np.round(1/kp(np.array([.1,.2,.3,.4])),0)} Msun/pc^2 [{time.time()-T0:.0f} s]")
l = np.load(os.path.join(C, "lens.npz")); rng = np.random.default_rng(1); n = len(l["ra"])
# C0: sign of e2 from the inner rings of 40,000 lenses
q = rng.choice(np.flatnonzero(l["mbin"] >= 2), 40000, False); a, _ = stack(s, l["ra"][q], l["dec"][q], l["z"][q], kf, [np.zeros(len(q), int)]); a = a[0][0].sum(1); D = a[:12, 0].sum()
e2 = s.e[:, 1].copy(); s.e[:, 1] *= -1; b, _ = stack(s, l["ra"][q], l["dec"][q], l["z"][q], kf, [np.zeros(len(q), int)]); b = b[0][0].sum(1); s.e[:, 1] = e2
P(f"C0 mean signal 0.03 to 0.76 Mpc: e2 as in the file {a[:12,5].sum()/D:+.3f}, e2 reversed {b[:12,5].sum()/D:+.3f} Msun/pc^2 (cross {a[:12,6].sum()/D:+.3f}, {b[:12,6].sum()/D:+.3f})")
sg = 1.0 if a[:12, 5].sum() > b[:12, 5].sum() else -1.0; P(f"   sign used: {sg:+.0f}")
# C1
q = rng.choice(n, 300, False); a, _ = stack(s, l["ra"][q], l["dec"][q], l["z"][q], kf, [np.arange(300)]); a = a[0]; w = np.zeros_like(a); chi = chi_of(0.2793); sph = np.zeros((300, 15, 2)); us = None
for i, j in enumerate(q):
    r0, d0, z = shift(l["ra"][j]) * D2R, l["dec"][j] * D2R, l["z"][j]; th = (1 + z) / chi(z); m = np.flatnonzero((np.abs(s.dec - d0) < 3.01 * th) & (np.abs(s.ra - r0) < 4 * th / np.cos(d0)) & (s.zb > np.float32(z + 0.2 + 1e-6)))
    dy = s.dec[m] - d0; dx = (s.ra[m] - r0) * 0.5 * (np.cos(d0) + np.cos(s.dec[m])); r = np.hypot(dx, dy); f = np.arctan2(dy, dx); R = np.digitize(r / th, EDGE) - 1; g = (R >= 0) & (R < 15); m, f, R = m[g], f[g], R[g]; W = s.w[m].astype(float); k = kf(z)
    A = [W * k * k, W * W * k * k, np.ones(len(m)), -W * k * np.cos(2 * f), -W * k * np.sin(2 * f)]
    for v in range(4): e = s.e[m][:, 2 * v:2 * v + 2].astype(float); A += [-W * k * (e[:, 0] * np.cos(2 * f) + e[:, 1] * np.sin(2 * f)), W * k * (e[:, 0] * np.sin(2 * f) - e[:, 1] * np.cos(2 * f))]
    for c, v in enumerate(A): np.add.at(w[i, :, :, c], (R, s.tb[m]), v)
    # the same on the sphere: true separation, position angle at the source
    dr = s.ra[m] - r0; sd, cd = np.sin(s.dec[m]), np.cos(s.dec[m]); x = -np.sin(dr) * np.cos(d0); y = np.sin(d0) * cd - np.cos(d0) * sd * np.cos(dr); f2 = np.arctan2(-y, -x); e = s.e[m][:, :2].astype(float)
    np.add.at(sph[i], (R, 0), -W * k * (e[:, 0] * np.cos(2 * f2) + e[:, 1] * np.sin(2 * f2))); np.add.at(sph[i], (R, 1), W * k * (e[:, 0] * np.sin(2 * f2) - e[:, 1] * np.cos(2 * f2)))
sc = np.abs(w).sum((0, 1, 2)); rel = np.abs(a - w).max((0, 1, 2)) / np.abs(w).max((0, 1, 2)); c = rel.max() < 1e-6; ok &= c; P(f"C1 counter against direct sum, 300 lenses, {int(w[...,2].sum()):,} pairs: largest relative difference {rel.max():.1e}, pair counts equal {np.array_equal(a[...,2], w[...,2])} -> {'PASS' if c else 'FAIL'}")
P(f"   flat midpoint formula against the sphere: change of the summed signal at most {np.max(np.abs(sph[...,0].sum(0)-w[...,5].sum((0,2)))/np.sqrt((w[...,5].sum(2)**2).sum(0))):.1e} of its scatter")
# C2 planted 1/R shear, 10 Msun/pc^2 at 1 Mpc ... painted on rotated ellipticities
q = rng.choice(n, 20000, False); s.e[:, :2] = s.e[:, 4:6]; sv = s.e[:, :2].copy(); paint(s, l["ra"][q], l["dec"][q], l["z"][q], kf, 10.0, 3.2); pg = l["patch"][q].astype(int); a, _ = stack(s, l["ra"][q], l["dec"][q], l["z"][q], kf, [pg]); a = a[0].sum(2)
# expectation: the neighbours' painted shear also enters, so the plant is stacked alone (no noise) and compared with 1/R; then with noise
cl = s.e[:, :2] - sv; s.e[:, 2:4] = cl; b, _ = stack(s, l["ra"][q], l["dec"][q], l["z"][q], kf, [np.zeros(len(q), int)]); b = b[0][0].sum(1); pl = b[:, 7] / b[:, 0]; r, er, _ = jack(a[..., 5], a[..., 0]); mR = 2 * (EDGE[1:] - EDGE[:-1]) / (EDGE[1:] ** 2 - EDGE[:-1] ** 2) * 10
z_ = (r - mR) / er; c = abs(np.sum((r - mR) / er ** 2) / np.sqrt(np.sum(1 / er ** 2))) < 2.5; ok &= c; P(f"C2 planted 10/R: ratio of the noise-free stack to the plant, by ring: {np.round(pl/mR,3)}"); P(f"   with noise: chi2 {np.sum(z_**2):.1f} on 15, amplitude {np.sum(r*mR/er**2)/np.sum(mR**2/er**2):.4f} +- {1/np.sqrt(np.sum(mR**2/er**2)):.4f} -> {'PASS' if c else 'FAIL'}")
del s; P(f"controls C0 to C2: {'all pass' if ok else 'FAILED'} [{time.time()-T0:.0f} s]"); P.save(); sys.exit(0 if ok else 1)
