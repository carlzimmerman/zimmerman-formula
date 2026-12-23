"""GWP2B: known answers on whole clusters, coarse runs, history 0.4. python3 known_c.py -> known_c.out"""
from grid import *
import sys
OLD = os.path.join(HERE, '..', '..', '_external_data', 'gwp1b'); out = open('known_c.out', 'w'); bad = 0
def say(x): print(x); out.write(x + '\n')
def k(fn, f=1.): d = np.load(fn); return np.log((d['K'] * f / Klaw(d['b'] * f)).mean(0))
for f in A0:
    for q in KIND:
        q0 = A0['canonical'] / A0[f]; a, b, c, t = k(name('c', q, f, .4, 'huge')), k(name('c', q, f, .4, 'everywhere')), k(name('c', q, 'canonical', .4, 'ctrl'), q0), k(name('c', q, f, .4, 'tiny'))
        for nm, x, y, tol in (('s_c 1e7 against loss everywhere (the rate without F)', a, b, .001), ('s_c 1e7 against the settled law', a, 0 * a, .1), ('s_c 0.001 against no push, no loss', t, c, .02)):
            ok = abs(x[1] - y[1]) <= tol; bad += not ok; say(f'{"PASS" if ok else "FAIL"} {f} {q} {nm}: ln K/K_law at 100 kpc {x[1]:.4f} for {y[1]:.4f} (allowed {tol}); largest gap at 50 to 300 kpc {np.abs(x - y)[:5].max():.4f}')
        for e in (.4, .25):
            o = os.path.join(OLD, f'probe_loss_where_s_below_s_c,_push_on_or_not_{q}_{f}_{e}.npz')
            if os.path.exists(o) and os.path.exists(name('c', q, f, e, 'hard')):
                x, y = k(name('c', q, f, e, 'hard')), k(o); say(f'compare {f} {q} e {e}: hard switch, this program against GWP1B\'s stored run: {np.round(x[:5], 3)} for {np.round(y[:5], 3)}')
say(f'KNOWN ANSWERS: {bad} FAIL')
