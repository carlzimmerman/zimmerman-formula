"""Part A, speeds: k^2 from the rise of the middle speed with the ratio, a free level for each list."""
import sys
from hidden2 import *
from dirs2 import newton_speeds
ns = int(sys.argv[1])
rng = np.random.default_rng(31)
resp = Resp()
base = newton_speeds()
E = np.array([0, .03, .05, .07, .09, .11, .13, .15, .175, .2])
KS = np.array([.5, 1, 1.5, 2, 2.5, 3, 4.])
X = np.linspace(-.5, 6, 651)


def fit(real, err, co, level=True):
    c = []
    for k in X:
        m = co[0] * k * k + co[1] * k + co[2]
        w = 1 / err ** 2
        l = (w * m * real).sum() / (w * m * m).sum() if level else 1.
        c.append((((real - l * m) / err) ** 2).sum())
    return np.array(c)


def say(c):
    i = c.argmin()
    h = X[c < c.min() + 1]
    return 'k2 %.2f (%.2f to %.2f)' % (X[i], h[0], h[-1])


for mode in sys.argv[2:]:
    tot, tl = 0, 0
    for L in ('N', 'cN'):
        P = load(L)
        P = cut(P, P['strong'])
        B = base['close' if L[0] == 'c' else 'wide']
        b = np.digitize(P['s'], E) - 1
        J = [j for j in range(len(E) - 1) if (b == j).sum() > 150]
        real = np.array([np.median(P['vt'][b == j]) for j in J])
        err = np.array([np.std([np.median(rng.choice(P['vt'][b == j], (b == j).sum())) for _ in range(150)]) for j in J])
        M = []
        for k in KS:
            w = [world(P, B, CENTRAL, rng, resp, mode, k2=k)[0] for _ in range(ns)]
            M.append([np.median(np.concatenate([a[b == j] for a in w])) for j in J])
        M = np.array(M)
        co = np.stack([np.polyfit(KS, M[:, j], 2) for j in range(len(J))], 1)
        c, c1 = fit(real, err, co), fit(real, err, co, False)
        tot, tl = tot + c, tl + c1
        print('hidden', mode, L, 'level free', say(c), 'misfit %.1f of %d' % (c.min(), len(J) - 2), '| level held at 1', say(c1), 'misfit %.1f' % c1.min())
        print('   real', np.round(real, 3))
        print('   k2=1', np.round(M[1], 3))
        print('   err ', np.round(err, 3), flush=True)
    print('hidden', mode, 'BOTH level free', say(tot), '| level held', say(tl), flush=True)
