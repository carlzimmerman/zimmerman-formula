"""The real slopes, both footings, then the rows fixed before reading."""
from s_4_slope import *
rng = np.random.default_rng(6); d = load(); B = json.load(open('sn_map.json'))['b']
d['Db'] = d.Dz * (d.Dm / d.Dz) ** B; out = {}
top = np.zeros(len(d), bool)
for s in SETS: o = d.set == s; top |= o & (d.y > d.y[o].quantile(0.9))
rows = [('W50 (no cf4)', dict(width='W50', sets=('one', 'edge')))]
rows += [('without ' + s, dict(sets=tuple(k for k in SETS if k != s))) for s in SETS]
rows += [('snr 15 up', dict(keep=d.snr >= 15)), ('beyond 60 Mpc', dict(keep=d.Dz > 60)), ('most crowded tenth out', dict(keep=~top)),
         ('masses at plain cz_cmb/70', dict(Dcol='Dz')), ('masses at the listed D', dict(Dcol='D')), ('own: map shift times b', dict(Dcol='Db'))]
for foot, a0 in FOOT.items():
    print('==', foot, flush=True)
    for tag, kw, lo in [('ALL', {}, 0), ('LONE', {}, 1), ('LINE SHAPE AND SIZE OUT', dict(bare=True), 0)] + [(t, k, l) for t, k in rows for l in (0, 1)]:
        P = prepare(d, a0, **kw); main = tag.isupper(); r = run(P, rng, bool(lo), 400 if main else 200, 300 if main else 100)
        t = tag if main else tag + (', lone' if lo else ''); print(show(t, r, P), flush=True)
        out[foot + '|' + t] = dict(joint=r['joint'], ejoint=r['ejoint'], ecube=r['ecube'], eshuf=r['eshuf'], q=r['q'].tolist(), e=r['e'].tolist(), n=[int(i) for i in r['n']])
json.dump(out, open('s_6_discs.json', 'w'), indent=1)
