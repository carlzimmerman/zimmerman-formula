"""OCL3: counts and quoted errors only, no motion opened"""
from ocl3_lib import *
c, m = load(); print("matched open clusters with old mass", len(c), "of which read in OCL1", int(c.seen.sum()))
for e in (.05, .1, .15):
    for D in (1000, 1500, 2000, 3000):
        s, U = pick(c, m, emax=e, dmax=D); f = ~U.seen & (U.NJ <= 250); k = s.id.isin(U.id[f]); print(f"errors < {e} km/s, nearer than {D} pc: {len(U)} clusters | fresh and small {int(f.sum())}, stars {int(k.sum())}, middle distance {U.distance_50[f].median():.0f}, mass {U.M[f].median():.0f}, size {U.R[f].median():.1f}, error {s.e[k].median():.3f}, G {s.phot_g_mean_mag[k].median():.1f} | seen and small {int((U.seen & (U.NJ <= 250)).sum())}")
s, U = pick(c, m); f = ~U.seen & (U.NJ <= 250); M, R = U.M[f], U.R[f]; print("fresh small, middle speeds: Newton %.3f, law %.3f / %.3f km/s" % tuple(np.median(spread(M, R, a)) for a in (None, A0["canonical"], A0["alt"]))); print("own pull over a0 at the half-star radius, middle: %.4f" % np.median(L1.GN * M / 2 / (1.305 * R) ** 2 * L1.UN / A0["canonical"]))
