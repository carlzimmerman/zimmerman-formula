"""asked for afterwards, 2: speeds of the made-up clusters over Newton's plain formula. usage: free part of | read"""
import sys, glob, ctypes
from nb import *
SEL = lambda: [i for _, i in sorted((float(z['rh']), i) for i in range(96) for z in [np.load('%s/lib1_%03d.npz' % (EXT, i))] if len(z['m']) < 600)][1::3][:14]
SZ, MS = [.15, .22, .30, .40, .60], [60, 120, 240, 480, 1000]
def look(x, m, suns, tide, rng, nv=3):
    """one snapshot -> list of (size, mass in suns, log ratio), nv lines of sight near the plane"""
    c = np.average(x, axis=0, weights=m*np.exp(-(x[:, :3]**2).sum(1)/2)+1e-300)
    for h in (.6, .4, .3, .3, .3): c = np.average(x, axis=0, weights=m*np.exp(-((x[:, :3]-c[:3])**2).sum(1)/2/h**2)+1e-300)
    y = x-c; r = np.linalg.norm(y[:, :3], axis=1); o = np.argsort(r); Mc = np.cumsum(m[o]); ok = np.where(Mc >= r[o]**3)[0]
    if len(ok) == 0: return []
    rj = Mc[ok[-1]]**(1/3); out = []
    if tide: y[:, 3] -= W*y[:, 1]; y[:, 4] += W*y[:, 0]
    y, mm, ss = y[r < 3*rj], m[r < 3*rj], suns[r < 3*rj]
    for _ in range(nv):
        a, b = 2*np.pi*rng.random(), rng.normal()*.1
        e1 = np.array([-np.sin(a), np.cos(a), 0]); e2 = np.array([-np.sin(b)*np.cos(a), -np.sin(b)*np.sin(a), np.cos(b)])
        p = np.hypot(y[:, :3]@e1, y[:, :3]@e2); i = p < rj; k = i & (ss > .6)
        if k.sum() < 15: continue
        R = np.median(p[i & (ss > .3)]); M = mm[i].sum(); d = np.r_[y[k, 3:]@e1-np.median(y[k, 3:]@e1), y[k, 3:]@e2-np.median(y[k, 3:]@e2)]
        out.append((R/rj, ss[i].sum(), np.log10(1.4826*np.median(abs(d))/np.sqrt(np.pi*M/32/R))))
    return [tuple(np.median(out, 0))] if out else []
if sys.argv[1] == 'free':
    p = np.eye(6); p[0, 3] = p[1, 4] = p[2, 5] = 1/1024; ptr = lambda q: q.ctypes.data_as(ctypes.c_void_p)
    for i in SEL()[int(sys.argv[2])::int(sys.argv[3])]:
        z = np.load('%s/lib1_%03d.npz' % (EXT, i)); rng = np.random.default_rng(1000+i); lu = lambda a, b: np.exp(rng.uniform(np.log(a), np.log(b)))
        n = int(lu(200, 1300)); rh = lu(.12, .5); q = rng.uniform(.95, 1.35); X, m, mm = birth(rng, n, rh, q, i % 2); assert np.allclose(m, z['m'])
        X[:, 3] -= W*X[:, 1]; X[:, 4] += W*X[:, 0]; X = np.ascontiguousarray(X); e0 = jacobi(X, m)-.5*(m*(-X[:, 0]**2+NU2*X[:, 2]**2)).sum()
        ns = 768*16; o = np.zeros((16, n, 6)); mf = m.astype(np.float32)
        lib.run(ctypes.c_int(n), ptr(X), ptr(mf), ctypes.c_double(.01), ctypes.c_double(1/1024), ctypes.c_long(ns), ctypes.c_int(768), ptr(p), ctypes.c_double(0.), ptr(o))
        e1 = jacobi(o[-1], m)-.5*(m*(-o[-1][:, 0]**2+NU2*o[-1][:, 2]**2)).sum()
        np.savez_compressed('%s/free_%03d.npz' % (EXT, i), x=o.astype(np.float32), m=m, Ms=n*mm); print('free', i, n, 'half mass %.2f q %.2f energy %.5f -> %.5f' % (rh, q, e0, e1), flush=True)
elif sys.argv[1] == 'read':
    kind, a, b = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); T = []; rng = np.random.default_rng(3)
    for fn in sorted(glob.glob('%s/%s_*.npz' % (EXT, kind)))[a::b]:
        z = np.load(fn); m = z['m']; run_ = int(fn[-7:-4])
        for k, x in enumerate(z['x']):
            t = (k+1)*.75*TMYR
            if 100 <= t <= 600: T += [(run_, t)+v for v in look(x.astype(float), m, m*float(z['Ms']), kind != 'free', rng)]
    np.save('%s/speeds_%s_%d.npy' % (EXT, kind, a), np.array(T))
else:
    T, F = [np.concatenate([np.load(f) for f in glob.glob('%s/speeds_%s_*.npy' % (EXT, k))]) for k in ('lib1', 'free')]
    def table(T, title):
        print('\n'+title+'\n| size R/rJ | '+' | '.join('%d to %d suns' % q for q in zip(MS, MS[1:]))+' | all |'); print('|---'*6+'|')
        for a, b in zip(SZ, SZ[1:]):
            c = []
            for lo, hi in list(zip(MS, MS[1:]))+[(60, 1000)]:
                o = (T[:, 2] >= a) & (T[:, 2] < b) & (T[:, 3] >= lo) & (T[:, 3] < hi); c.append('%+.3f (%d, %d births)' % (np.median(T[o, 4]), o.sum(), len(set(T[o, 0]))) if o.sum() else 'none')
            print('| %.2f to %.2f | ' % (a, b)+' | '.join(c)+' |')
    table(T, 'WITH THE TIDE, 100 to 600 Myr, log10(speed spread / plain Newton); (clusters-at-an-age, births)'); table(F, 'WITHOUT TIDE, 100 to 300 Myr')
    s = np.isin(T[:, 0], F[:, 0]) & (T[:, 1] <= 300); table(T[s], 'THE SAME BIRTHS WITH THE TIDE, 100 to 300 Myr')
    d = {(r[0], round(r[1])): r for r in T}; D = np.array([(r[0], d[(r[0], round(r[1]))][4]-r[4], d[(r[0], round(r[1]))][2], r[2], d[(r[0], round(r[1]))][4], r[4]) for r in F if (r[0], round(r[1])) in d])
    B = np.array([np.median(D[D[:, 0] == i], 0) for i in np.unique(D[:, 0])]); print('\nsame birth, same age: tide less no tide, middle %+.3f over %d births (16 to 84 in 100: %+.3f to %+.3f)' % (np.median(B[:, 1]), len(B), *np.percentile(B[:, 1], [16, 84])))
    print('birth  size with, without   log ratio with, without'); [print('%5d  %.2f %.2f   %+.3f %+.3f' % (b[0], b[2], b[3], b[4], b[5])) for b in B]
