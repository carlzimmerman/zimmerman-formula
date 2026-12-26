"""WBM18: plain tables for the second program, one a set, in `_external_data/wbm18/second/`: no result, no fitted number. Written only when the rules are committed.
s [thousand au], d [pc], M, M1, M2 [Msun], v [km/s] = motion of star 2 against star 1 (east, north; the spread of directions over the sky taken out), u = unit vector from star 1 to star 2, cov = Gaia's error covariance of v [(km/s)^2] without any factor, th [arcsec], ruwe (larger of both), group (0 near, 1 far), wide (from the wide list), id1, id2."""
from wbm18_read import *
f = HERE / "FROZEN_CRITERIA.md"; assert subprocess.run(["git", "-C", str(HERE), "log", "--oneline", "-1", "--", str(f)], capture_output=True, text=True).stdout.strip(), "rules not committed"
(OUT / "second").mkdir(exist_ok=True)
for s in ("old", "solved", "new"):
    D = sample(s); v = motions(s); L = np.stack(D["L"], 1); k = D["kd"][:, None]; a, b, c = (L * k).T; cov = np.stack([np.stack([a * a, a * b], 1), np.stack([a * b, b * b + c * c], 1)], 1)
    np.savez(OUT / "second" / ("pairs_%s.npz" % s), v=v, cov=cov, u=D["u"], ruwe=ruwes(s, D), group=D["grp"], wide=D["s"] > 2, **{q: D[q] for q in ("s", "d", "M", "M1", "M2", "th", "id1", "id2")}); e = np.sqrt((cov[:, 0, 0] + cov[:, 1, 1]) / 2) / D["vc"]; print(s, len(v), "pairs; error over circular speed, middle %.4f (the list's own: %.4f)" % (np.median(e), np.median(D["err"])))
