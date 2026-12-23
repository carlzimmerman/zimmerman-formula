"""The main reading: both footings, four errors, the frozen words."""
from s_1_tools import *
rng = np.random.default_rng(31); d, M = load(); d = put_speed(d, M); out = {}
for foot, a0 in FOOT.items():
    P = prepare(d, a0); b, E, tu = errors(P, xy, M, rng, 400, 200, 400); w = word(b[0], E.max()); p = lambda v: 100 * (10 ** v - 1)
    print('== %s: %d discs' % (foot, sum(len(q['e']) for q in P)))
    print('b = %+.4f   beta = %+.1f per cent   (crowding beside it %+.4f)' % (b[0], p(b[0]), b[1]))
    print('errors: cubes of 40 %.4f, cubes of 80 %.4f, misses dealt again %.4f, map turned %.4f (mean of turned maps %+.4f)' % (*E[:, 0], tu.mean()))
    print('e_s %.4f, e %.4f, b/e %.2f; limits (b +- 2e)/0.8: %+.1f to %+.1f per cent' % (E.max(), w[1], b[0] / w[1], w[2], w[3]))
    print('WORD:', w[0], '| clock window: (b + 3e)/0.8 = %+.1f per cent, %s' % (w[4], w[5]), flush=True)
    out[foot] = dict(b=b[0], q=b[1], errors=E[:, 0].tolist(), e=w[1], word=w[0], window=w[5], lo=w[2], hi=w[3], hi3=w[4])
json.dump(out, open('s_3_main.json', 'w'), indent=1)
