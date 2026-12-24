"""Step 1: systems of galaxies from positions and redshifts alone. No mass, no light is opened here."""
from common2 import *
from scipy.spatial import cKDTree
import sys, time

t0 = time.time()
a = np.load(SDSS)
a = a[np.isfinite(a).all(1)]
a = a[(a[:, 2] > 0.008) & (a[:, 2] < 0.17)]
n_in = len(a)
u = unit(a[:, 0], a[:, 1])
tree = cKDTree(u)
# doubles: same place within 3 arcsec and same redshift within 300 km/s: keep the first
pairs = tree.query_pairs(3 / 206264.8, output_type="ndarray")
same = np.abs(a[pairs[:, 0], 2] - a[pairs[:, 1], 2]) * C < 300
drop = np.unique(pairs[same].max(1))
keep = np.ones(len(a), bool)
keep[drop] = False
a = a[keep]
u = u[keep]
tree = cKDTree(u)
z = a[:, 2]
print("rows with 0.008 < z < 0.17: %d; after doubles: %d" % (n_in, len(a)))

# neighbours within 0.7 Mpc on the sky and 1000 km/s
da = DA(z)
cnt = np.zeros(len(a), int)
for s in range(0, len(a), 20000):
    e = min(s + 20000, len(a))
    lst = tree.query_ball_point(u[s:e], 0.7 / da[s:e])
    ln = np.array([len(x) for x in lst])
    j = np.concatenate([np.asarray(x) for x in lst]).astype(int)
    i = np.repeat(np.arange(s, e), ln)
    ok = np.abs(z[j] - z[i]) * C / (1 + z[i]) < 1000
    cnt[s:e] = np.bincount(i[ok] - s, minlength=e - s)
print("counts done, largest %d, %.0f s" % (cnt.max(), time.time() - t0))


def members(c, zc, rkpc, dv):
    th = rkpc / 1e3 / DA(zc)
    j = np.asarray(tree.query_ball_point(c, 2 * np.sin(min(th, 0.5) / 2)), int)
    if len(j) == 0:
        return j, j, j
    v = C * (z[j] - zc) / (1 + zc)
    ok = np.abs(v) < dv
    j, v = j[ok], v[ok]
    r = 2 * np.arcsin(np.clip(np.linalg.norm(u[j] - c, axis=1) / 2, 0, 1)) * DA(zc) * 1e3
    return j, v, r


def spread(c, zc, rkpc, w):
    """gapper spread inside +-w km/s, freed of an even background read from w to 2w on both sides"""
    j, v, r = members(c, zc, rkpc, 2 * w)
    inn = np.abs(v) < w
    n = inn.sum()
    if n < 5:
        return j[inn], np.nan, 0.0
    s = gapper(v[inn])
    nb = min(1.0 * (~inn).sum(), 0.6 * n)
    s2 = (n * s * s - nb * w * w / 3.0) / (n - nb)
    return j[inn], np.sqrt(max(s2, 100.0 ** 2)), nb


def grow(seed):
    c, zc = u[seed], z[seed]
    for _ in range(2):                                   # start: 0.7 Mpc, 1000 km/s, median redshift
        j, v, r = members(c, zc, 700, 1000)
        if len(j) < 4:
            return None
        zc = np.median(z[j])
    _, sig, _ = spread(c, zc, 700, 1500)                 # first guess of the spread, then small steps
    if not np.isfinite(sig):
        return None
    sig = min(max(sig, 250.0), 900.0)
    calmed = 0
    for it in range(150):
        r2 = r200_of(sig)
        w = max(3 * sig, 700.0)
        j, v, r = members(c, zc, max(0.3 * r2, 300.0), w)   # centre: mean place inside 0.3 r200
        if len(j) < 3:
            return None
        c = u[j].mean(0)
        c /= np.linalg.norm(c)
        j, v, r = members(c, zc, r2, w)
        if len(j) < 5:
            return None
        zc = zc + 0.5 * np.median(v) / C * (1 + zc)
        j, s, nb = spread(c, zc, r2, w)
        if not np.isfinite(s):
            return None
        step = s - sig
        sig = sig + 0.3 * step
        calmed = calmed + 1 if abs(step) < 0.02 * sig else 0
        if calmed >= 4 or sig > 1600:
            break
    if sig > 1600 or sig < 120:
        return None
    dens = len(members(c, zc, 500, max(3 * sig, 700.0))[0])          # how dense the middle is: 0.5 Mpc
    return c, zc, sig, r200_of(sig), len(j) - nb, j, nb, dens


used = np.zeros(len(a), bool)
order = np.argsort(-cnt, kind="stable")
order = order[cnt[order] >= 5]
sysl = []
for s in order:
    if used[s]:
        continue
    used[s] = True
    g = grow(s)
    if g is None:
        continue
    c, zc, sig, r2, n, j, nb, dens = g
    used[j] = True
    if n < 10 or sig < 200:
        continue
    sysl.append((c, zc, sig, r2, n, nb, dens, j))
print("raw systems (10 members, 200 km/s): %d, %.0f s" % (len(sysl), time.time() - t0))

# doubles merged: the one with the denser middle stays if the other centre lies inside its r200 and 2 sigma
c = np.array([s[0] for s in sysl])
zc = np.array([s[1] for s in sysl])
sg = np.array([s[2] for s in sysl])
r2 = np.array([s[3] for s in sysl])
nn = np.array([s[4] for s in sysl])
bb = np.array([s[5] for s in sysl])
dd = np.array([s[6] for s in sysl])
o = np.argsort(-dd, kind="stable")
c, zc, sg, r2, nn, bb = c[o], zc[o], sg[o], r2[o], nn[o], bb[o]
mem = [sysl[k][7] for k in o]
live = np.ones(len(o), bool)
taken = np.zeros(len(a), bool)
for i in range(len(o)):
    if not live[i]:
        continue
    if taken[mem[i]].mean() > 0.5:                       # more than half its members live in a denser system
        live[i] = False
        continue
    taken[mem[i]] = True
    d = 2 * np.arcsin(np.clip(np.linalg.norm(c - c[i], axis=1) / 2, 0, 1)) * DA(zc[i]) * 1e3
    dv = np.abs(zc - zc[i]) * C / (1 + zc[i])
    lim = np.maximum(r2[i], np.minimum(r2, 1.5 * r2[i]))
    bad = live & (d < lim) & (dv < 2 * np.maximum(sg[i], np.minimum(sg, 1.5 * sg[i])))
    bad[: i + 1] = False
    live &= ~bad
c, zc, sg, r2, nn, bb = c[live], zc[live], sg[live], r2[live], nn[live], bb[live]
ra = np.degrees(np.arctan2(c[:, 1], c[:, 0])) % 360
dec = np.degrees(np.arcsin(c[:, 2]))
np.save(os.path.join(OUT, "systems.npy"), np.c_[ra, dec, zc, sg, r2, nn, bb])
cl = (sg >= 500) & (nn >= 30)
print("systems after merging: %d; sigma>=300: %d; clusters (500 km/s, 30 members): %d; %.0f s"
      % (len(zc), (sg >= 300).sum(), cl.sum(), time.time() - t0))
print("cluster sigma quartiles", np.percentile(sg[cl], [0, 25, 50, 75, 100]).round(0), " z", np.percentile(zc[cl], [0, 25, 50, 75, 100]).round(3))

print('share of even background among the members of clusters, quartiles', np.percentile(bb[cl] / (bb + nn)[cl], [0, 25, 50, 75, 100]).round(2))
# known clusters; places, redshifts and spreads written down from memory before this list was made
known = [("Coma", 194.953, 27.981, 0.0231, 1000), ("A2199", 247.159, 39.551, 0.0302, 780),
         ("A2142", 239.583, 27.233, 0.0909, 1090), ("A85", 10.460, -9.303, 0.0551, 980),
         ("A2029", 227.734, 5.745, 0.0773, 1000), ("A119", 14.067, -1.255, 0.0442, 800),
         ("A1367", 176.152, 19.760, 0.0220, 800), ("A1795", 207.219, 26.593, 0.0625, 800),
         ("A2255", 258.120, 64.060, 0.0806, 1100), ("A2063", 230.772, 8.609, 0.0349, 700),
         ("A2670", 358.557, -10.419, 0.0762, 900), ("A1650", 194.673, -1.762, 0.0838, 780)]
nbad = 0
for nme, r, d, zz, s in known:
    sep = np.degrees(2 * np.arcsin(np.clip(np.linalg.norm(c - unit(np.array([r]), np.array([d])), axis=1) / 2, 0, 1)))
    k = np.where((np.abs(zc - zz) < 0.004) & cl)[0]
    k = k[np.argmin(sep[k])]
    good = sep[k] < 0.3 and abs(sg[k] / s - 1) < 0.25
    nbad += not good
    print("%-6s away %.2f deg  z %.4f (%.4f)  sigma %5.0f (%4d) ratio %.2f  members %4d  %s"
          % (nme, sep[k], zc[k], zz, sg[k], s, sg[k] / s, nn[k], "ok" if good else "MISS"))
print("known clusters missed: %d of 12; %.0f s" % (nbad, time.time() - t0))
