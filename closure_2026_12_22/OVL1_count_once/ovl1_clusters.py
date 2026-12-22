#!/usr/bin/env python3
"""OVL1, two small star clusters in the Milky Way's outskirts (asked for by the NWT31 review: does a small system compare its own pulls or the total?).   nice -n 5 python3 -W ignore -B ovl1_clusters.py [threshold] -> ovl1_clusters[_threshold].out
The field equation decides it: the lock reads the total fluxes, outside field included. Solver of ovl1_static.py with the two outside fluxes of the Milky Way (6e10 Msun, counted halo) let in through the boundary; no cold matter of the cluster's own; no small-scale screen (SYN11A carries one of about 30 pc by hand, which would lower the extra pull here).
Speed along the outside field, which is the line of sight at 100 kpc: tensor virial theorem over a Plummer sphere, sigma_z^2 = - <z (g_z - <g_z>)>. Inputs: Baumgardt catalogue as listed in MBF's hosted addendum. Information only, no word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__)); _s = open(os.path.join(HERE, "ovl1_static.py")).read(); sys.path.insert(0, HERE); import ovl1_s; sys.argv = sys.argv[:1]; exec(compile(_s[:_s.index('f0 = "canonical"')], "ovl1_static.py", "exec"), globals()); OUT, BAD = [], []
P(f"OVL1{f', threshold s = {S:.5f} a0' if S else ''}, Pal 4 and Pal 3 in the Milky Way's outside field. Information only; no screen; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
m = Mesh(2e-4, 3.0, 110, np.linspace(0, math.pi, 41)); m.outer = np.array([(m.nr - 1) * m.nt + m.nt // 2]); m.free = np.setdiff1d(np.arange(m.N), m.outer); MWB = 6e10
def speed(f, M, a, Pe, Ce, law_on=True):
    """km/s along the outside field and across it; Pe, Ce: outside Newton pulls of baryons and cold, units a0"""
    q = QM[f]; pl = Plummer(M, a, q); kms = A0SI[f] * KPC / 1e6
    if law_on: pb = pl.phi(m.R, m.z) - Pe * m.z; pc = -Ce * m.z; Y, E, o = solve(m, pb, pc, bcY=(pb + pc)[m.outer], bcE=0.0); T = Y + E
    else: T, o = pl.phi(m.R, m.z), dict(dec=0, u=0 * m.grad(pl.phi(m.R, m.z)))
    g = m.grad(T); w = m.mass(pl); w = w / w.sum(); R, z = m.x.mean(1), m.y.mean(1); az, aR = -g[1], -g[0]; A = (w * az).sum(); un = np.sqrt((o["u"] ** 2).sum(0)); r = np.sqrt(R * R + z * z); op = [float(v) for v in np.geomspace(1e-3, 2, 120) if np.median(un[np.abs(np.log(r / v)) < 0.06]) > 3e-3]
    return math.sqrt(max(-(w * z * (az - A)).sum(), 0) * kms), math.sqrt(max(-(w * R * aR).sum() / 2, 0) * kms), (max(op) * 1e3 if op else 0.0), o["dec"], A
sN = speed("canonical", 1e4, 0.016, 0, 0, False)[0]; an = math.sqrt(math.pi / 32 * GN * MS * 1e4 / (0.016 * KPC)) / 1e3; check("newton_plummer", abs(sN / an - 1) < 0.02, f"virial speed of a Plummer sphere {sN:.4f} against {an:.4f} km/s")
q = QM["canonical"]; far = speed("canonical", 1e4, 0.016, 0, 0); pl = Plummer(1e4, 0.016, q); rr = np.geomspace(1e-5, 30, 6000); b = q * 1e4 * rr / (rr ** 2 + 0.016 ** 2) ** 1.5; rho = rr ** 3 * (rr ** 2 + 0.016 ** 2) ** -2.5; lone = math.sqrt((rho * rr * felt(b, 0 * b)).sum() / rho.sum() / 3 * A0SI["canonical"] * KPC / 1e6); check("alone_is_the_law", abs(far[0] / lone - 1) < 0.02, f"no outside field, no cold: {far[0]:.3f} against the law's {lone:.3f} km/s")
for f in ("canonical", "alt"):
    P(f"\n[{f}]")
    for nm, D, M, a, meas in (("Pal 4", 104.1, 1.53e4, 0.0159, "0.88 +0.20 -0.17"), ("Pal 4, star count", 104.1, 2.98e4, 0.0159, "0.88 +0.20 -0.17"), ("Pal 3", 98.2, 1.85e4, 0.0202, "1.70 +- 0.34")):
        q = QM[f]; m2, c, R2 = halo(MWB); Pe = q * MWB / D ** 2; n0 = speed(f, M, a, 0, 0, False)[0]; al = speed(f, M, a, 0, 0)[0]; row = []
        for k in (0.63, 1.0, 1.6): Ce = k * q * m2 * 5.41 / 6.41 * mn(D * c / R2) / mn(c) / D ** 2; s = speed(f, M, a, Pe, Ce); lk = (Pe + Ce) / max(float(lawt(np.array(Pe))), 1e-9); row.append(f"halo x {k}: outside field {'locked' if lk >= 1 else 'open'} (Newton over law {min(lk, 99):.2f}), {s[0]:.2f} along / {s[1]:.2f} across" + (f", lock open inside about {s[2]:.0f} pc" if lk >= 1 else "") + ("" if s[3] < 1e-7 else " [not settled]"))
        P(f"   {nm} ({M:.2e} Msun, a {1e3 * a:.1f} pc, {D} kpc): Newton {n0:.2f}, the law alone in space {al:.2f}, measured {meas} km/s | " + "; ".join(row))
P(f"\nchecks failed: {BAD}"); open(os.path.join(HERE, f"ovl1_clusters{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
