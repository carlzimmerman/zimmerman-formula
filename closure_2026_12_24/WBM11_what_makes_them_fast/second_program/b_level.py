"""Part B: real level against hidden stars, six lists, split into motion and mass, variations."""
import sys, time
from hidden2 import *
from dirs2 import newton_speeds
nsky = int(sys.argv[1]); part = sys.argv[2]
rng = np.random.default_rng(21); resp = Resp(); base = newton_speeds()
def lists(rl=1.4):
    o = {}
    for L in LISTS:
        P = load(L); o[L] = cut(P, P['strong'] & (P['ruwe1'] < rl) & (P['ruwe2'] < rl))
    return o
def med(P, B, **k):
    r = [world(P, B, rng=rng, resp=resp, **k) for _ in range(nsky)]
    return np.median(np.concatenate([x[0] for x in r])), np.mean([np.nanmean(x[1]) for x in r])
C = CENTRAL
if part == 'main':
    todo = [('central', C, 1.4)]
elif part == 'more':
    todo = [(n, CORNERS[n], 1.4) for n in ('more (record)', 'fewer (record)')]
elif part == 'pop':
    todo = [('sf 0.7', dict(C, sf=.7), 1.4), ('sf 1.3', dict(C, sf=1.3), 1.4), ('logP 4.5', dict(C, muP=4.5), 1.4), ('logP 5.5', dict(C, muP=5.5), 1.4), ('logP width 1.8', dict(C, sdP=1.8), 1.4)]
else:
    todo = [('RUWE<1.2', C, 1.2), ('RUWE<1.1', C, 1.1), ('RUWE<1.05', C, 1.05)]
for name, pop, rl in todo:
    PP = lists(rl); D = []
    print('##', name, flush=True)
    for L in LISTS:
        P = PP[L]; B = base['close' if L[0] == 'c' else 'wide']
        m0, _ = med(P, B, pop=pop, mode='none')
        real = np.median(P['vt']) / m0 - 1
        b = rng.integers(0, len(P['vt']), (300, len(P['vt']))); er = np.std(np.median(P['vt'][b], 1)) / m0
        mb, f = med(P, B, pop=pop, mode='both', rlim=rl)
        s = '%-3s n %5d real %.3f +- %.3f predicted %.3f  has companion %.2f' % (L, len(P['vt']), real, er, mb / m0 - 1, f)
        if part in ('main', 'more'):
            s += '  motion %.3f mass %.3f' % (med(P, B, pop=pop, mode='motion', rlim=rl)[0] / m0 - 1, med(P, B, pop=pop, mode='mass', rlim=rl)[0] / m0 - 1)
        if part == 'main':
            red = np.nanmax(np.stack([P['bp_rp1'], P['bp_rp2']]), 0) > 2.3
            for nm, g in (('red', red), ('not red', ~red)):
                Q = cut(P, g); a = med(Q, B, pop=pop, mode='none')[0]; s += '  | %s real %.3f pred %.3f' % (nm, np.median(Q['vt']) / a - 1, med(Q, B, pop=pop, mode='both')[0] / a - 1)
        D.append(real - (mb / m0 - 1)); print(s, flush=True)
    print('mean real minus predicted %.3f, largest %.3f' % (np.mean(D), max(D)))
