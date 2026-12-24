"""Part A, speeds: planted k^2 and what comes back; rows of the real pairs; other populations of hidden stars."""
import sys
sys.argv = [sys.argv[0], '1']
from a_speeds import *
ns = 5


def bins(P, y, J=None):
    b = np.digitize(P['s'], E) - 1
    if J is None:
        J = [j for j in range(len(E) - 1) if (b == j).sum() > 150]
    return np.array([np.median(y[b == j]) for j in J]), J


def model(P, B, pop, rl=1.4):
    J = bins(P, P['vt'])[1]
    M = [[np.median(np.concatenate(z)) for z in zip(*[[w[np.digitize(P['s'], E) - 1 == j] for j in J] for w in [world(P, B, pop, rng, resp, 'both', rlim=rl, k2=k)[0] for _ in range(ns)]])] for k in KS]
    M = np.array(M)
    return np.stack([np.polyfit(KS, M[:, j], 2) for j in range(len(J))], 1), J


def err_of(P, J):
    b = np.digitize(P['s'], E) - 1
    return np.array([np.std([np.median(rng.choice(P['vt'][b == j], (b == j).sum())) for _ in range(150)]) for j in J])


def run(name, f, pop=CENTRAL, rl=1.4, plant=()):
    tot, S = 0, {}
    for L in ('N', 'cN'):
        P = load(L)
        P = cut(P, P['strong'])
        P = cut(P, f(P))
        B = base['close' if L[0] == 'c' else 'wide']
        co, J = model(P, B, pop, rl)
        er = err_of(P, J)
        c = fit(bins(P, P['vt'], J)[0], er, co)
        tot = tot + c
        S[L] = (P, B, co, J, er, say(c))
    print('%-22s N %s | cN %s | both %s, misfit %.1f' % (name, S['N'][5], S['cN'][5], say(tot), tot.min()), flush=True)
    for k in plant:
        r = []
        for i in range(12):
            t = 0
            for L in S:
                P, B, co, J, er, _ = S[L]
                t = t + fit(bins(P, world(P, B, pop, rng, resp, 'both', k2=k)[0], J)[0], er, co)
            r.append(X[t.argmin()])
        print('   planted %.2f back %.2f sd %.2f' % (k, np.mean(r), np.std(r, ddof=1)), flush=True)


red = lambda P: np.nanmax(np.stack([P['bp_rp1'], P['bp_rp2']]), 0) > 2.3
al = lambda P: P['s'] > 0
run('all', al, plant=(1, 1.56, 2.25, 4))
run('not red', lambda P: ~red(P))
run('red', red)
run('both RUWE < 1.05', lambda P: np.maximum(P['ruwe1'], P['ruwe2']) < 1.05, rl=1.05)
run('ratio > .07', lambda P: P['s'] > .07)
run('fewer hidden (record)', al, CORNERS['fewer (record)'])
run('more hidden (record)', al, CORNERS['more (record)'])
