"""asked for afterwards, 1: two more splits, real sky and the four made-up tide skies"""
from core import *
cl, _, _ = places(); z = np.load(EXT+'/real.npz'); assert (z['id'] == cl.id.values).all()
fl = pd.read_csv(EXT+'/flags.csv', dtype={'id': 'int64'}); assert fl.id.is_unique
q = cl[['id']].astype({'id': 'int64'}).merge(fl, on='id', how='left', validate='one_to_one'); m = cl.main.values; A, H = loadask(cl, 'all'); A, H, q = A[m], H[m], q[m]
print('MAIN', m.sum(), 'without a flag', q.read_before.isna().sum(), 'without stands_out', q.stands_out.isna().sum())
rb, so = q.read_before.values, q.stands_out.values
S = {'real sky': (z['base_Y'][m], z['base_C'][m])}
for k in (1, 2, 3, 4): t = np.load(EXT+'/sky_tide_%d.npz' % k); S['tide sky %d' % k] = (t['Y'], t['C'])
for name, (Y, C) in S.items():
    for a, b, na, nb in ((rb == 1, rb == 0, 'read before', 'not read before'), (so >= 15, so < 15, 'stands out 15+', 'stands out <15')):
        r = []
        for o, n in ((a, na), (b, nb)):
            o = np.where(o)[0]; c, _, _, t = FH(Y[o], C[o], A[o], H[o]); d = boot(lambda i: FH(Y[o][i], C[o][i], A[o][i], H[o][i], tau=t)[0], len(o), 200).std(0); r.append((c, d))
            x = ''
            if name == 'real sky': x = ' | F/error %.1f, from main 1.304: %.1f errors' % (c[0]/d[0], abs(c[0]-1.304)/d[0])
            print('%-10s %-16s %4d  F %+.2f +- %.2f  H %+.2f +- %.2f  growth %+.2f +- %.2f%s' % (name, n, len(o), c[0], d[0], c[1], d[1], c[2], d[2], x))
        e = np.hypot(r[0][1], r[1][1]); g = r[0][0]-r[1][0]; print('%-10s     halves differ: F %+.2f +- %.2f, H %+.2f +- %.2f' % (name, g[0], e[0], g[1], e[1]), flush=True)
