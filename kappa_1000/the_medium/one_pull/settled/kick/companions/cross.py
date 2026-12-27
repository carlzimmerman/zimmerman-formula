"""Each program's number on the other's list, and the second program's number ring by ring. After the reading, no vote. python3 -W ignore cross.py"""
import companions as A, second_companions as B, numpy as np
S = A.sky(); z = np.load(A.O / 'second_sky.npz'); P = A.curves(np.load(A.O / 'tables_main.npz')['t'][1, 0]); h = '; hosts 9-10.2, 10.2-10.7, 10.7-11.1'
S2 = dict(mb=z['m'], x=z['x'], dv=z['dv'], i=z['h']); print('level (canonical tables)' + h + ': own list ' + ' '.join(f'{v:.2f}' for v in np.exp(A.grade(P, S))) + '; second list ' + ' '.join(f'{v:.2f}' for v in np.exp(A.grade(P, S2)))); print('spread, km/s' + h + ': first list ' + ' '.join(f'{v:.0f}' for v in np.exp(B.number(S['mb'], S['x'], S['dv']))) + '; own list ' + ' '.join(f'{v:.0f}' for v in np.exp(B.number(z['m'], z['x'], z['dv']))))
for n, m, x, dv in (('first list', S['mb'], S['x'], S['dv']), ('second list', z['m'], z['x'], z['dv'])):
    k = (m >= 9) & (m < 10.2); print(n + ', hosts 9-10.2, companions per 50 km/s of speed, rings .1-.4, .4-.7, .7-1: ' + ' | '.join(' '.join(str(c) for c in np.histogram(np.abs(dv[k & (x >= a) & (x < b)]), np.arange(0, 1001, 50))[0]) for a, b in ((.1, .4), (.4, .7), (.7, 1.))))
for lim in (250, 300, 400):      # the second number with narrower windows
    o = []
    for m, x, dv in ((S['mb'], S['x'], S['dv']), (z['m'], z['x'], z['dv'])):
        v = []
        for a, b in ((.1, .4), (.4, .7), (.7, 1.)): k = (m >= 9) & (m < 10.2) & (x >= a) & (x < b); u = np.abs(dv[k]); s = 10**((m[k] - 10) / 4); c = (u > 600).sum() * lim / 400; i = u < lim; v.append((((dv[k][i]**2 - 625) / s[i]**2).sum() - c * lim**2 / 3 / np.mean(s[i]**2)) / (i.sum() - c))
        o.append(' '.join(f'{np.sqrt(max(q, 0)):.0f}' for q in v))
    print(f'spread inside {lim} km/s by ring: first list {o[0]}; second list {o[1]}')
