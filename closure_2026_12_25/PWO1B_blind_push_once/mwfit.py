"""PWO1B: MWF1's fit with the cold charge as the run leaves it. python3 -B mwfit.py -> mwfit.out
Prediction = pull of the ordinary matter at p (free, as in MWF1) + the run's cold pull, mean of the last billion years. Information only; footings never pooled."""
import glob, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); D = os.path.abspath(os.path.join(H, '..', '..', 'closure_2026_12_24', 'MWF1_milky_way_with_free_ordinary_matter')); W = os.path.abspath(os.path.join(H, '..', '..', '_external_data', 'pwo1b', 'mw'))
exec(open(D + '/mwf1.py').read().split('if __name__ == "__main__":')[0].replace('os.path.abspath(__file__)', '"' + D + '/mwf1.py"'))
pred0, COLD = pred, {}
def pred(kind, foot, p, q=None, eps=.003): return newton(p) + COLD[foot] if kind == 'run' else pred0(kind, foot, p, q, eps)
def cold(fn, t0=12.79):
    L = np.loadtxt(fn, ndmin=2); k = L[:, 0] > t0 + 1e-6; n = L[k, 33]; c = n @ L[k, 1:15] / n.sum(); return np.r_[c[11:14], np.zeros(11), c[:11]] / 1.022712 ** 2  # kpc/Gyr^2 to (km/s)^2/kpc
if __name__ == '__main__':
    lg = open(H + ('/mwfit.out' if len(sys.argv) < 2 else '/mwfit_known.out'), 'w')
    def say(x): print(x, flush=True); lg.write(x + '\n')
    say('known: ordinary halo %.1f (39.4)' % fit('halo')['chi2']); [say('known: round %s %.1f (%s)' % (f, fit('round', f)['chi2'], z)) for f, z in (('canonical', 43.8), ('alt', 41.4))]
    for fn in sorted(glob.glob((sys.argv[1] if len(sys.argv) > 1 else W + '/*') + '.log')):
        nm = os.path.basename(fn)[:-4]; L = np.loadtxt(fn, ndmin=2)
        if L[-1, 0] < 13.78: continue
        COLD[nm] = cold(fn); o = fit('run', nm); p = np.array(PRI[0]); v0 = np.sqrt((newton(p) + COLD[nm])[:3] * RIN)
        say('%-26s %s | cold speeds alone %.0f %.0f %.0f | at the centre of the priors %.1f %.1f %.1f' % (nm, line(o), *np.sqrt(np.maximum(COLD[nm][:3], 0) * RIN), *v0))
