"""Step 3. Known answers on made-up skies only."""
from common import *
import sky, fit, skies
def main():
    p = sky.load(); p = sky.sub(p, p['main']); n = 40
    H = skies.tables('main', p, sky.OUR)
    def run(name, shape, h, foot, beta, errf=1., tag='k'):
        fi = list(A0).index(foot); y = fit.pull(p, foot); st = fit.step(y); CT = fit.stack(H[fi], st)
        x, _ = skies.make('known_%s' % tag, p, shape, foot, beta, h, n, 100 + int(10*beta), errf)
        r = skies.fits(CT, st, x); b = r[:, 0]
        G = np.array([fit.gamma_reg(x[i], y, foot)[0] for i in range(n)])
        print('%-34s %-9s beta %+.2f +- %.2f | half span %.2f | h %.3f +- %.3f | ln scale %+.3f +- %.3f | registered gamma %.4f +- %.4f' % (
            name, foot, b.mean(), b.std()/n**.5, skies.span(b), r[:, 2].mean(), r[:, 2].std(), r[:, 1].mean(), r[:, 1].std(), G.mean(), skies.span(G)), flush=True)
    print('pairs', len(p['sep']), 'per step of pull, canonical', np.bincount(fit.step(fit.pull(p, 'canonical')), minlength=7), 'alt', np.bincount(fit.step(fit.pull(p, 'alt')), minlength=7))
    for foot in A0:
        for beta in (0, 1): run('beta planted %d, h 0.12' % beta, sky.OUR, .12, foot, beta)
    for foot in A0:
        for h in (0., .25):
            for beta in (0, 1): run('beta planted %d, h %.2f' % (beta, h), sky.OUR, h, foot, beta, tag='h%g' % h)
        for beta in (0, 1):
            run('beta %d, truth: published shapes' % beta, sky.PUB, .12, foot, beta, tag='pub')
            run('beta %d, solved errors 1.4 larger' % beta, sky.OUR, .12, foot, beta, 1.4, tag='e14')
if __name__ == '__main__': main()
