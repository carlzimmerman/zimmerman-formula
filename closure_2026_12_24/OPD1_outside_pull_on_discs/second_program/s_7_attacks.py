"""AFTER THE FACT: what could hide an outside pull of the claimed size, what could fake one? Canonical footing."""
from s_4_fit import *
a0 = FOOT['canonical']; d, A, B = load(); W = range(4); R0 = Run(d, A, B, a0); m = R0.value(which=W)
def say(t, v): print('%-64s full %+.2f  far %+.2f  fingerprint %+.2f  A20 %+.2f' % (t, *v), flush=True)
say('main', m)
c = R0.V[:, 0] * R0.J.S; f = R0.V[:, 1] * R0.J.S; say('1. M21 full planted in the real misses, the change', R0.value(R0.J.e + c, W) - m); say('1. M21 far planted, the change', R0.value(R0.J.e + f, W) - m)
lp = [np.log10(A['p'][i] / np.median(A['p'][i])) for i in (0, 2)]; g = [np.polyfit(np.log10(A['p'][i][R0.row] / np.median(A['p'][i])), x, 1)[0] for i, x in ((0, c), (2, f))]
print('   the claim: log speed changes by %.4f (full) and %.4f (far) for each tenfold pull' % tuple(g))
for t, col, k in (('distance', 'Dq', .02), ('star mass', 'lms', .05), ('gas mass', 'lmhi', .05)):
    v = []
    for i in (0, 1):
        D = d.copy(); D['Dq'] = d.Dm
        if col == 'Dq': D['Dq'] = d.Dm * 10 ** (k * lp[i])
        else: D[col] = d[col] + k * lp[i]
        v.append((Run(D, A, B, a0, Dcol='Dq').value(which=(i,))[0] - m[i]) / k)
    print('2. %s: +0.01 dex per tenfold pull moves A by %+.3f (full), %+.3f (far); to hide the claim (0.56, 0.68) it would have to be %+.3f, %+.3f dex per tenfold pull' % (t, v[0] / 100, v[1] / 100, (.56 - m[0]) / v[0], (.68 - m[1]) / v[1]), flush=True)
print('2. width: to hide it, %+.4f and %+.4f dex per tenfold pull' % ((.56 - m[0]) * g[0] * -1 / NUM['p1'], (.68 - m[1]) * g[1] * -1 / NUM['p1']))
q = d.copy(); q['y4'], q['y16'] = d.y4, d.y16; say('3. crowding within 4, 8 and 16 Mpc held', Run(q, A, B, a0, ex=('y4', 'y16')).value(which=W)); say('3. sky directions held', Run(d, A, B, a0, ex=('nx', 'ny', 'nz')).value(which=W)); say('3. map density held too', Run(d, A, B, a0, ex=('V',)).value(which=W))
no = Run(d, A, B, a0).J.q; b = np.quantile(A['p'][0], [.2, .4, .6, .8]); b2 = np.quantile(A['p'][2], [.2, .4, .6, .8])
J = R0.J
for n, i, bb, col in (('full', 0, b, c), ('far', 2, b2, f)):
    pp = A['p'][i][R0.row]; k = np.searchsorted(bb, pp); st = np.c_[[(k == j) * 1. for j in range(1, 5)]].T; val = J.fit(np.c_[st / J.S[:, None], J.q.y])[0][:4]; print('4. steps of %s pull, log speed over the weakest fifth: %s; the claim asks %s' % (n, val.round(4), np.array([np.mean(col[k == j]) - np.mean(col[k == 0]) for j in range(1, 5)]).round(4)))
for t, s in (('stars 0.1 dex heavier, all', .1), ('stars 0.1 dex lighter, all', -.1)): D = d.copy(); D['lms'] = d.lms + s; say('5. ' + t, Run(D, A, B, a0).value(which=W))
P = dict(A, p=A['p'] * 1.5); say('6. our pull 1.5 times stronger', Run(d, P, B, a0).value(which=W)); P = dict(A, p=A['p'] / 1.5); say('6. our pull 1.5 times weaker', Run(d, P, B, a0).value(which=W))
no = np.abs(d.b) > 20 if 'b' in d else None
say('7. disc pairs out: no full pull above 1.5 times the far one', Run(d, A, B, a0, keep=A['p'][0] < 1.5 * A['p'][2]).value(which=W))
ids, cn = np.unique(d.c80, return_counts=True); v = np.array([Run(d, A, B, a0, keep=d.c80 != i).value(which=(0, 1)) for i in ids[cn > 200]]); print('8. one 80 Mpc cube out: full %+.2f to %+.2f, far %+.2f to %+.2f' % (v[:, 0].min(), v[:, 0].max(), v[:, 1].min(), v[:, 1].max()))
