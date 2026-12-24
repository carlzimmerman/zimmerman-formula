"""LGR2B grade by section 4 of LGR2's page and PLAN 8, 9. python3 grade.py -> grade.out"""
from law import *
out = open(os.path.join(HERE, 'grade.out'), 'w'); SE = (122, 131)
def say(x): print(x); out.write(x + '\n')
def load(p): return np.load(p) if os.path.exists(p) else None
new = lambda s, st, foot, d=1, v='vote': load(fnew(s, st, foot, d, v)); ctl = lambda s, st, foot: load(fold('full', s, st, 'nopush', 1, 'main'))
agree = lambda a, b: min(a, b) <= .1 and max(a, b) >= -.1
side = lambda a, b: 'agrees' if agree(a, b) else 'too light' if min(a, b) > .1 else 'too heavy'
def word(M):
    a = M.mean(0); S = [side(*m) for m in M]; w = side(*a)
    if w == 'agrees': return 'AGREE' + (', WEAK' if abs(a[0] - a[1]) > .3 or abs(a.mean()) > .1 else '') if 'agrees' in S else 'CANNOT TELL'
    return f'MISS, {w}' if S.count(w) == 2 else 'CANNOT TELL'
kind = lambda w: w.split(',')[0]
def table(tag, get, foot, key='body', last=41, less=1.):
    M = np.array([[miss(foot, qratio(get(s, st, foot), foot, key, last), st, less) for st in (1, 2)] for s in SE]); a = M.mean(0)
    say(f"  {tag}: " + '; '.join(f"{s}: {m[0]:+.3f}, {m[1]:+.3f} {side(*m)}" for s, m in zip(SE, M)) + f" | average {a[0]:+.3f}, {a[1]:+.3f}, middle {a.mean():+.3f}, apart {abs(a[0] - a[1]):.3f} | {word(M)}"); return M
def about(o, foot, st, n):
    a = o['body']; fr = (a[:, 1] / a[:, :2].sum(1)).mean(0); c = o['cnt'].sum(0); hv = (a[:, 3] / a[:, :2].sum(1)).mean(0); g = o['cnt']
    say(f"  {n}: miss {miss(foot, qratio(o, foot), st):+.3f} | ln K/K_law at 50 100 150 200 300 500 700 1000: {' '.join('%+.2f' % z for z in np.log(qratio(o, foot)))} | free share at 100 200 500: {fr[1]:.2f} {fr[3]:.2f} {fr[5]:.2f} | body {o['share']:.2f} | galaxies at z 2, 1, 0.5: {o['n2']} {o['n1']} {o['n05']} | touches {o['led'][0]:.0f}, breakings {o['led'][1]:.0f}, on a free one {o['led'][2]:.0f} | meetings drawn over asked: {c[1] / c[0]:.4f}, over the separate count: {c[1] / c[2]:.4f} (light {g[0, 1] / g[0, 2]:.4f}) | heavy points at 100, 500: {hv[1]:.3f} {hv[5]:.3f} | densest place {o['off'].mean():.0f} kpc off | net push {o['net'].mean():.3f}")
for foot in A0:
    say(f'{foot}: measured over model, dex, plus too light, gas alone and gas doubled (the law alone {miss(foot, np.ones(8), 1):+.3f}, {miss(foot, np.ones(8), 2):+.3f})')
    C0 = table('no push, the control', ctl, foot)
    if any(new(s, st, foot) is None for s in SE for st in (1, 2)):
        say('  the vote is not complete'); [about(new(s, st, foot), foot, st, f'seed {s} body {st}') for s in SE for st in (1, 2) if new(s, st, foot) is not None]; continue
    M = table('THE VOTE', new, foot); w0 = word(M); turn = []
    def row(n, w, extra=False):
        if extra or {kind(w), kind(w0)} == {'AGREE', 'MISS'}: turn.append(n)
    row('c', word(table('(c) round the densest cold place', new, foot, 'dens'))); row('d', word(table('(d) last 1 Gyr', new, foot, 'body', 21))); row('e', word(table('(e) groups 20 per cent lighter', new, foot, 'body', 41, .8)))
    for n, d, v in (('a', 2, 'vote'), ('b', 1, 'half'), ('f', 1, 'allmeet')):
        o = [new(122, st, foot, d, v) for st in (1, 2)]
        if None in [None if z is None else 1 for z in o]: say(f'  ({n}) not run'); continue
        r = np.array([miss(foot, qratio(z, foot), st) for z, st in zip(o, (1, 2))]); N = M.copy(); N[0] = r; flip = (side(*r) == 'agrees') != (side(*M[0]) == 'agrees'); say(f"  ({n}) seed 122 {v} draw {d}: {r[0]:+.3f}, {r[1]:+.3f} {side(*r)}; put into the vote: average {N.mean(0)[0]:+.3f}, {N.mean(0)[1]:+.3f} {word(N)}"); row(n, word(N), flip)
        for z, st in zip(o, (1, 2)): about(z, foot, st, f'    ({n}) body {st}')
    say(f"  WORD {foot}: GROUPS FROM GALAXIES {w0}" + (f" | FRAGILE: {', '.join(turn)}" if turn else ' | no row run turns it') + ('' if word(C0).startswith('AGREE') else ' | CONTROL FAILS'))
    for s in SE:
        for st in (1, 2): about(new(s, st, foot), foot, st, f'seed {s} body {st}')
    o = [new(0, st, foot) for st in (1, 2)]
    if all(z is not None for z in o):
        say('  round start, history 0.4, no vote'); [about(z, foot, st, f'    round body {st}') for z, st in zip(o, (1, 2))]
say(END)
