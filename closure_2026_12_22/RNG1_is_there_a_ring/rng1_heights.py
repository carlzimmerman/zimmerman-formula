#!/usr/bin/env python3
"""RNG1, a look taken AFTER the frozen fit: Horta's column at several heights against form B with and without the ring. python3 -B rng1_heights.py -> rng1_heights.json / .out
A thin ring must show close to the plane; a round or thick one only higher up. Information only. Adopts nothing; kappa = 1/2 FITTED."""
import rng1 as X, numpy as np, math
say, R = X.Out(), {}; Z = [0.2, 0.3, 0.4, 0.6, 0.8, 1.1]
H = {9: [25.0, 33.0, 38.4, 43.5, 48.7, 55.6], 10: [16.7, 22.8, 27.6, 33.7, 38.4, 43.3], 11: [11.0, 15.6, 19.1, 25.2, 30.1, 35.3], 12: [8.6, 12.5, 15.7, 22.2, 27.3, 34.8]}   # figure 8 right, pixel columns at these heights
say("RNG1 after the fit (post hoc): column inside |z| at guiding radius 9 to 12 kpc, Horta et al. figure 8 (read off, about 10 per cent), against K_z / 2 pi G of form B (RM-v, census discs), Msun/pc^2"); say("  their term for the falling curve is taken out, as in rng1.py"); c = lambda r, z: (229.0 - 1.7 * (r - 8.122)) / (math.pi * X.G * r) * (-1.7) * z / X.U
for ft in X.FT:
    D = {n: X.ring(*X.RINGS[n][ft]) for n in ("main", "narrow")}; t = X.RINGS["main"][ft]; T = X.ring(*t); TH = X.Disc(T.sig, 0.9, "exp"); cl, rc = X.cloud(ft), X.ring_cloud(ft, T); say(f"[{ft}]  height (kpc)            " + " ".join(f"{z:6.1f}" for z in Z)); R[ft] = {}
    for r in (9, 10, 11, 12):
        m = [s + c(r, z) for s, z in zip(H[r], Z)]; b = [float(X.discs_kz([r], z)[0] + X.cloud_kz(cl, [r], z)[0]) for z in Z]; a = [float(T.kz([r], z)[0] + X.cloud_kz(rc, [r], z)[0]) for z in Z]; h = [float(TH.kz([r], z)[0] + X.cloud_kz(rc, [r], z)[0]) for z in Z]; R[ft][r] = dict(measured=m, noring=b, ring=a, thick_ring=h)
        for nm, v in (("measured", m), ("form B, no ring", b), ("measured minus that", [x - y for x, y in zip(m, b)]), ("the ring, 0.3 kpc thick", a), ("the ring, 0.9 kpc thick", h)): say(f"   R {r:2d}  {nm:24s}" + " ".join(f"{x:6.1f}" for x in v))
say("\nThe same fit as rng1.py with the scale held (k = 1 +- 0.02: the speeds inside 11 kpc fix the census mass to a few per cent), z = 1.1 / 1.0 kpc")
for ft in X.FT:
    for nm, (z, r, S, C) in X.table().items(): a, b, c_, d = X.predict(ft, r, z, X.RINGS["main"]); q = X.solve(S, C, a + b, c_ + d, 0.02); R[ft]["held " + nm] = dict(f=q[1], err=q[2], chi2=q[3], chi2_noring=q[4]); say(f"  [{ft}] {nm:12s} f = {q[1]:+.2f} +- {q[2]:.2f} ({X.word(q[1], q[2])}); chi^2 {q[3]:.1f}, without a ring {q[4]:.1f}, {len(r)} numbers")
X.save(R, say, "rng1_heights")
