"""Controls with shuffled misses only. No real slope is made or printed."""
from s_4_slope import *
rng = np.random.default_rng(5); d = load()
print('discs with cz_cmb/70 in 20 to 120 Mpc', len(d), 'lone', int(d.lone.sum()), ' median map error (log) %.3f' % d.wid.median())
print('log(map / plain) spread %.4f; its slope on y %.4f' % (np.log10(d.Dm / d.Dz).std(), np.polyfit(d.y, np.log10(d.Dm / d.Dz), 1)[0]))
for foot, a0 in FOOT.items():
    for tag, kw, lo in (('all', {}, False), ('lone', {}, True), ('line shape and size out', dict(bare=True), False)):
        P = prepare(d, a0, **kw); res = {0.: [], -.1: [], .1: []}
        if foot == 'canonical' and tag == 'all': print({k: (len(p['e']), int(p['lone'].sum()), 'S %.2f' % np.median(p['S'])) for k, p in P.items()})
        pre = {}
        for k, p in P.items():
            u, sp, r = clean(p, p['e']); sel = p['lone'] if lo else None
            pre[k] = (u, sp, p['e'] - r, sel)
        w = None
        for t in range(100):
            sh = {k: shuffle(pre[k][0], P[k]['g'], rng) for k in P}
            for q0 in res:
                v = []
                for k, p in P.items():
                    u, sp, fit, sel = pre[k]; e = fit + sh[k] * sp + q0 * p['S'] * p['y']
                    u2, sp2, _ = clean(p, e); v.append(fitq(p, u2, sp2, sel))
                res[q0].append(v)
        R = {q: np.array(v) for q, v in res.items()}; w = 1 / R[0.].var(0); w /= w.sum(); J = {q: v @ w for q, v in R.items()}
        z = J[0.]; print('%-9s %-24s shuffled %+.4f +- %.4f (%.1f errors); planted -0.10 back %+.4f, +0.10 back %+.4f; each set %s' % (
            foot, tag, z.mean(), z.std() / 10, z.mean() / z.std() * 10, (J[-.1] - z).mean(), (J[.1] - z).mean(), (R[.1] - R[0.]).mean(0).round(3)), flush=True)
