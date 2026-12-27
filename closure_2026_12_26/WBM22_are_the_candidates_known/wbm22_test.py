"""WBM22 test "known ones come back": stars of WBM20 (not the 338) that a table holds under their own Gaia number are looked for by place alone, the way the 338 are. All on this computer; nothing is sent. Tables with one star per row; pair tables apart, where the place belongs to the first star only."""
from wbm22_place import *
from wbm22_numbered import N, near, done, match as _m
C = set(stars()["id"].tolist()); ids = np.array([i for i in G["id"].tolist() if i not in C]); I = set(map(str, ids.tolist())); rng = np.random.default_rng(3); tot = np.zeros(2); two = np.zeros(2); low = []; n = 0
for f in sorted(N.glob("*.json")):
    if not done(f): continue
    o = json.loads(f.read_text()); k = [(x, j, c) for c, v in o["numbers"].items() for j, x in enumerate(v) if x in I]; k = [q for q in k if o["ra"][q[1]] and o["dec"][q[1]]]
    if len(k) < 10: continue
    k = [k[j] for j in rng.choice(len(k), min(200, len(k)), replace=False)]; i = index(np.array([int(q[0]) for q in k])); g = np.array([bool(a and b) for a, b in zip(o["ra"], o["dec"])]); w = np.flatnonzero(g); p = SkyCoord(np.array(o["ra"])[g].astype(float), np.array(o["dec"])[g].astype(float), unit="deg"); v = lambda c: np.nan_to_num(deg(i, c).astype(float))
    found = {(a, int(w[b])) for a, b in near(v("ra"), v("dec"), v("pmra"), v("pmdec"), p)}; ok = np.array([(a, q[1]) in found for a, q in enumerate(k)]); n += 1; pair = len(o["numbers"]) > 1; (two if pair else tot)[:] += ok.sum(), len(ok)
    if ok.mean() < .9: low.append((o["table"], "pairs" if pair else "single", int(ok.sum()), len(ok)))
print("tables tested %d | one star a row: %d of %d come back by place = %.1f %% | tables of pairs: %d of %d = %.1f %%" % (n, *tot, 100 * tot[0] / tot[1], *two, 100 * two[0] / two[1])); print("below 9 of 10:"); [print("  ", *x) for x in low]
