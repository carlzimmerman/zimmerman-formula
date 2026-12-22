"""WFI4 rehearsal, the program against WFI2's: DESI's own galaxies, after the losses were measured. DESI and the old sky only. kappa = 1/2, 5.41 and L* FITTED"""
from wfi4_run import *
from wfi4_why2 import one
if __name__ == "__main__":
    old = (dict(near=(.02, .09), mid=(.09, .15), far=(.15, .20)), dict(near=9.5, mid=10., far=10.3)); a8 = dict(col=0., shells=old); b8 = dict(got=1., meas=.80, verr=0., h=.678); d8 = dict(got=1., meas=.80, drop=True); J = [("DESI's own galaxies, WFI2's shells and settings, box hosts dropped as the sky's are", a8, dict(d8, verr=0., h=.678)), ("the same, one distance scale and redshift errors", a8, dict(d8, verr=15.)), ("DESI's own galaxies, our shells", dict(col=0.), dict(d8, verr=15.)), ("SDSS, old sky, amendment A1", {}, {})]; out = []
    with mp.get_context("spawn").Pool(3) as p:
        for t, S, B in p.imap(one, [(a, "old" if a.startswith("SDSS") else "desi", b, c) for a, b, c in J], 1):
            m, e, c, n, y, ey, w = mean(S["all"], B["all"]); s = f"{t}: all {X(2 * m, 2 * e)}, chi-square {c:.1f} for {n}; classes " + " ".join(f"{np.exp(2 * a):.2f}+-{2 * np.exp(2 * a) * b:.2f}" for a, b in zip(y, ey)) + f"; pairs {S['all']['pairs'].astype(int).tolist()}\n   km/s sky " + " ".join(f"{np.exp(x):.0f}" for x in S["all"]["y"]) + " | box " + " ".join(f"{np.exp(x):.0f}" for x in B["all"]["y"]) + " | net company sky " + " ".join(f"{x:.2f}" for x in S["all"]["net"] / S["all"]["hosts"]) + " | box " + " ".join(f"{x:.2f}" for x in B["all"]["net"] / B["all"]["hosts"]); print(s, flush=True); out.append(s)
    open(os.path.join(HERE, "wfi4_why4.out"), "w").write("\n".join(out) + "\n")
