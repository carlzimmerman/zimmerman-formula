"""TID2, after the reading, no vote: how long do made-up Newton clusters that start round need to become flat? stars heavier than half a sun, inside the tidal radius, seen from three sides; no real data.
python3 -B -W ignore tid2_howlong.py -> tid2_howlong.out"""
from tid2_lib import *
OUT = []; say = lambda s: (print(s, flush=True), OUT.append(s))
for lab, d in (("near the Sun (0.1 suns per cubic parsec)", .1), ("where the disc is thin (0.034)", .0342)):
    L = Made("gx_[sm]*.npz", dens=d, tmin=0.); say(lab)
    for t in np.unique(L.t.round(1))[:15]:
        q = np.array([[shape(x[m > .5] @ np.array(u), x[m > .5][:, 2])[0] for u in ((1., 0, 0), (0, 1., 0), (.7071, .7071, 0))] for x, m, a in zip(L.X, L.m, L.t) if abs(a - t) < 1]); a = q.mean(1); say("  %4.0f million years, %3d clusters: Q %.3f +- %.3f ; from the side %.3f, end on %.3f" % (t, len(q), np.nanmean(a), np.nanstd(a) / len(a) ** .5, np.nanmean(q[:, 0]), np.nanmean(q[:, 1])))
open(os.path.join(HERE, "tid2_howlong.out"), "w").write("\n".join(OUT) + "\n")
