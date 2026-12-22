"""WFI4 rehearsal, continued: the repaired program on the old sky and on DESI's own galaxies (both read before by WFI2), one change at a time. No speed of the fresh sky is touched. kappa = 1/2, 5.41 and L* FITTED"""
from wfi4_run import *
def one(z):
    t, nm, o, o2 = z; S, den, share = skyside(nm, dict(BASE, **o)); B = pool_draws([boxside((den, share, dict(BASE, **o, **o2), s, False, (0, 1, 2))) for s in (1, 2)]); return t, S, B
if __name__ == "__main__":
    D = dict(col=0., got=1.); J = [("old sky, first scale and numbers", "old", dict(first=True, meas=.98), {}), ("old sky, new scale and numbers", "old", {}, {}), ("DESI's own galaxies, redshift 0.02 to 0.11", "desi", dict(col=0.), dict(got=1., meas=.80)), ("DESI's own galaxies, companions beyond 55 arcsec", "desi", dict(col=55.), dict(meas=.80))]; out = []
    with mp.get_context("spawn").Pool(3) as p:
        for t, S, B in p.imap(one, [(a, b, c, {k: v for k, v in d.items() if k not in c}) for a, b, c, d in J], 1):
            m, e, c, n, y, ey, w = mean(S["all"], B["all"]); r0 = ratio(S, B, 0.); s = f"{t}: all {X(2 * m, 2 * e)}, chi-square {c:.1f} for {n}; classes " + " ".join(f"{np.exp(2 * a):.2f}+-{2 * np.exp(2 * a) * b:.2f}" for a, b in zip(y, ey)) + f"; pairs {S['all']['pairs'].sum():.0f}; blue over red (link 0) {X(*r0[:2])}, raw {X(*r0[2:])}\n   km/s sky " + " ".join(f"{np.exp(x):.0f}" for x in S["all"]["y"]) + " | box " + " ".join(f"{np.exp(x):.0f}" for x in B["all"]["y"]) + " | net company sky " + " ".join(f"{x:.2f}" for x in S["all"]["net"] / S["all"]["hosts"]) + " | box " + " ".join(f"{x:.2f}" for x in B["all"]["net"] / B["all"]["hosts"]); print(s, flush=True); out.append(s)
    open(os.path.join(HERE, "wfi4_why2.out"), "w").write("\n".join(out) + "\n")
