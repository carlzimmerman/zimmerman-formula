"""LGR1B grade by section 4 of the page. python3 score.py SEED ... -> score.out"""
from run import *
seeds = [int(q) for q in sys.argv[1:]]; out = open(os.path.join(HERE, 'score.out'), 'w')
def say(x): print(x); out.write(x + '\n')
def q(o, foot, key='body', last=41):
    a = o[key][-last:]; u = G / (A0[foot] * RAD ** 2); return (a[:, :2].sum(1) * u / Klaw(a[:, 2] * u)).mean(0)
def load(s, st, foot, draw=1, var='main'):
    p = fn('full', s, st, foot, draw, var); return np.load(p) if os.path.exists(p) else None
agree = lambda a, b: min(a, b) <= .1 and max(a, b) >= -.1
side = lambda a, b: 'agrees' if agree(a, b) else 'too light' if min(a, b) > .1 else 'too heavy'
def word(M):
    """M: seeds x 2 bodies. Two seeds: PLAN 9. Three: the page"""
    a = M.mean(0); n = len(M); S = [side(*m) for m in M]; w = side(*a); need = 2 if n >= 3 else 1
    if w == 'agrees': return 'GROUPS FROM GALAXIES AGREE' + (', WEAK' if abs(a[0] - a[1]) > .3 or abs(a.mean()) > .1 else '') if S.count('agrees') >= need else 'CANNOT TELL'
    return f'GROUPS FROM GALAXIES MISS, {w}' if S.count(w) >= 2 else 'CANNOT TELL'
def table(tag, kind, foot, get):
    S = [s for s in seeds if all(load(s, st, kind) is not None for st in (1, 2))]
    if not S: return
    M = np.array([[get(load(s, st, kind), st) for st in (1, 2)] for s in S]); a = M.mean(0)
    say(f"  {tag}: " + '; '.join(f"{s}: {m[0]:+.3f}, {m[1]:+.3f} {side(*m)}" for s, m in zip(S, M)) + f" | average {a[0]:+.3f}, {a[1]:+.3f}, middle {a.mean():+.3f}, apart {abs(a[0] - a[1]):.3f} | {word(M) if len(S) > 1 else 'one seed'}")
for foot in A0:
    say(f'{foot}: measured over model, dex, gas alone and gas doubled (the law alone {miss(foot, np.ones(8), 1):+.3f}, {miss(foot, np.ones(8), 2):+.3f})')
    for kind in (foot, 'nopush'):
        n = 'push' if kind == foot else 'no push, the control'
        table(n, kind, foot, lambda o, st: miss(foot, q(o, foot), st))
        table(n + ', round the densest cold place', kind, foot, lambda o, st: miss(foot, q(o, foot, 'dens'), st))
        table(n + ', last 1 Gyr', kind, foot, lambda o, st: miss(foot, q(o, foot, 'body', 21), st))
        table(n + ', groups 20 per cent lighter', kind, foot, lambda o, st: miss(foot, q(o, foot), st, .8))
    for s in seeds:
        for st in (1, 2):
            for d, v in ((1, 'main'), (2, 'main'), (1, 'nomesh'), (1, 'wide'), (1, 'k140'), (1, 'k280'), (1, 'w750'), (1, 'w850')):
                o = load(s, st, foot, d, v)
                if o is None: continue
                a = o['body']; b = o['brk']; fr = (a[:, 1] / a[:, :2].sum(1)).mean(0); say(f"  seed {s} body {st} draw {d} {v}: miss {miss(foot, q(o, foot), st):+.3f} | ln K/K_law at 50 100 150 200 300 500 700 1000: {' '.join('%+.2f' % z for z in np.log(q(o, foot)))} | free share at 100 200 500: {fr[1]:.2f} {fr[3]:.2f} {fr[5]:.2f} | body {o['share']:.2f} | galaxies at z 2, 1, 0.5: {o['n2']} {o['n1']} {o['n05']} | soft {o['led'][0]:.0f}, breaking {o['led'][1]:.0f}, on a free one {o['led'][2]:.0f} | median depth given {np.sqrt(np.median(b[:, 2])) / VK if len(b) else 0:.0f} km/s squared | heavy points at 100, 500: {(a[:, 3] / a[:, :2].sum(1)).mean(0)[[1, 5]].round(3)} | densest place {o['off'].mean():.0f} kpc off | net push over its sum {o['net'].mean():.3f}")
for foot in A0:
    R = [load(0, st, foot) for st in (1, 2)]
    if all(o is not None for o in R):
        a = [miss(foot, q(o, foot), st) for o, st in zip(R, (1, 2))]; say(f"round start, history 0.4, no lumps, {foot}, no vote: {a[0]:+.3f}, {a[1]:+.3f} {side(*a)}")
        for o in R: b = o['body']; fr = (b[:, 1] / b[:, :2].sum(1)).mean(0); say(f"  ln K/K_law {' '.join('%+.2f' % z for z in np.log(q(o, foot)))} | free share at 100 200 500: {fr[1]:.2f} {fr[3]:.2f} {fr[5]:.2f} | body {o['share']:.2f} | soft {o['led'][0]:.0f}, breaking {o['led'][1]:.0f}")
say('controls')
for s in seeds:
    for st in (1, 2):
        o = load(s, st, 'nopush')
        if o is not None: say(f"  seed {s} body {st}: body {o['share']:.2f}; galaxies at z 2, 1, 0.5: {o['n2']} {o['n1']} {o['n05']}, at z 1: {np.round(o['z1'], 1)}; ln K/K_law canonical {' '.join('%+.2f' % z for z in np.log(q(o, 'canonical')))}; heavy at 100, 500: {(o['body'][:, 3] / o['body'][:, :2].sum(1)).mean(0)[[1, 5]].round(3)}; densest place {o['off'].mean():.0f} kpc off")
say(END)
