"""After G3 failed: the rules ask for shapes fitted to these pairs in place of WBM8's (word LEANS at most).
Written after the first reading was seen; read.out stays as it is. Same fit, gates and seeds; only the shapes change."""
from common import *
import sky, fit, skies, read
from multiprocessing import Pool
from scipy.stats import chi2 as CH

def one(a):
    p, c, V, foot, beta, h, seed = a; rng = np.random.default_rng(seed)
    sh = {'alpha': np.r_[sky.SHAPE_C[0], np.clip(rng.multivariate_normal(c, V), -.8, 4)], 'x': sky.SIZE_X + sky.SIZE_E*rng.standard_normal(3)}
    return sky.pick(p, sh, foot, beta, h, rng)

def meanq(a):
    """expected cos 2 psi of each pair for given shapes (Newton), a share h with a further star"""
    p, c, h = a; n = len(p['sep']); rng = np.random.default_rng(31); sh = {'alpha': np.r_[sky.SHAPE_C[0], c], 'x': sky.SIZE_X}; t = np.zeros((2, n)); u = np.zeros((2, n))
    for _ in range(6):
        o = sky.orbits(p, 200, sh, rng)
        for k in (0, 1):
            x, q, W = sky.observe(p, o, 'canonical', [0.], rng, np.ones(o['s'].shape, bool) if k else None)[0]
            t[k] += (q*W).sum(1); u[k] += W.sum(1)
    m = t/u; return (1 - h)*m[0] + h*m[1]

def main():
    P0 = sky.load(); M = P0['main']; p = sky.sub(P0, M); mo = np.load(BIG + '/motions.npz'); xa, qa = read.xq(P0, mo['rel']); x, qq = xa[M], qa[M]
    near = p['d'] < 250; lab = np.digitize(p['sep'], read.SEP) - 1 + 5*(~near); nb = np.bincount(lab, minlength=10)
    mean = lambda q: np.bincount(lab, q, 10)/nb; D = mean(qq); E = np.sqrt((mean(qq**2) - D**2)/nb)
    H0 = np.load(BIG + '/table_main.npy'); out = {}
    for fi, foot in enumerate(A0):
        st = fit.step(fit.pull(p, foot)); h = float(round(skies.fits(fit.stack(H0[fi], st), st, [x])[0][2], 3)); c = sky.SHAPE_C[1:].copy()
        with Pool(3) as P:
            for it in range(4):
                R = [mean(q) for q in P.map(meanq, [(p, c, h)] + [(p, c + .4*e, h) for e in np.eye(3)])]
                J = np.array([(r - R[0])/.4 for r in R[1:]]).T/E[:, None]; V = np.linalg.inv(J.T@J)
                c = np.clip(c + V@J.T@((D - R[0])/E), -.8, 4)
            r = mean(P.map(meanq, [(p, c, h)])[0]); mis = (((D - r)/E)**2).sum()
            print('%-9s shapes at 2.5, 8, 20 kAU: %s +- %s (WBM8 %s) | misfit %.1f for 7, chance %.3f' % (foot, np.round(c, 2), np.round(np.sqrt(np.diag(V)), 2), np.round(sky.SHAPE_C[1:], 2), mis, CH.sf(mis, 7)), flush=True)
            sk = {}; print('   data ', np.round(D, 3), '\n   shapes', np.round(r, 3))
            for t in (0, 1):
                f = BIG + '/sky_own_%s_%d.npz' % (foot, t)
                if not os.path.exists(f):
                    S = P.map(one, [(p, c, V, foot, t, h, [5000 + t, i]) for i in range(100)], chunksize=2)
                    np.savez(f, x=np.array([a[0] for a in S]), q=np.array([a[1] for a in S]))
                sk[t] = np.load(f)['x']
        H = skies.tables('own_' + foot, p, {'alpha': np.r_[sky.SHAPE_C[0], c], 'x': sky.SIZE_X})
        CT = fit.stack(H[fi], st); b, sc, hh, L = skies.fits(CT, st, [x])[0]; z = []; F = {}
        for t in (0, 1):
            F[t] = skies.fits(CT, st, sk[t]); e = np.hypot(skies.span(F[t][:, 0]), .1); z.append((b - F[t][:, 0].mean())/e)
            print('   %-6s skies: beta %+.2f +- %.2f, distance %+.2f; data misfit above %.0f of 100' % (('Newton', 'law')[t], F[t][:, 0].mean(), e, z[-1], 100*(F[t][:, 3] < L).mean()))
        t = int(abs(z[1]) < abs(z[0])); s = fit.pull(p, foot) > 4; md = np.median(p['err'][s]); a, d = s & (p['err'] < md), s & (p['err'] >= md)
        dd = lambda x: np.log(np.median(x[..., a], -1)) - np.log(np.median(x[..., d], -1)); S = dd(sk[t])
        print('   data: beta %+.2f, h %.3f, ln scale %+.3f | G4: %+.3f against %+.3f +- %.3f: %+.2f errors' % (b, hh, sc, dd(x), S.mean(), S.std(), (dd(x) - S.mean())/S.std()), flush=True)
        out[foot] = z
    z = np.array([out[f] for f in A0]); print('word by distances (LEANS at most):', read.word(z[:, 0], z[:, 1]).replace('FAVOURS THE', 'LEANS TO THE').replace('FAVOURS', 'LEANS'), '| before the gates')

if __name__ == '__main__': main()
