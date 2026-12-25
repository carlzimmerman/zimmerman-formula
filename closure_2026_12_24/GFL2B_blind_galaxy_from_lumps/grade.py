"""GFL2B grade by sections 4 and 5 of GFL2's page. grade.py -> grade.out"""
from run import *
LG = []; SE = [int(q) for q in open(os.path.join(HERE, 'starts.txt')).read().split()]; ld = lambda *a: np.load(fn(*a)) if os.path.exists(fn(*a)) else None
def say(x): print(x); LG.append(x)
def dd(o, f): v = vote_r(f); i = np.searchsorted(RAD, v - 1e-6); return dmiss(f, v, o['M'][-21:, :2].sum(1)[:, i])       # 21 readings x radii
def D(o, f): v = vote_r(f); i = np.searchsorted(RAD, v - 1e-6); M = o['M'][-21:, :2].sum(1)[:, i]; return dmiss(f, v, M.mean(0))       # the mean pull of the last Gyr over the law's
on = lambda d: bool((np.abs(d) <= .1).all())
def side(d): w = d[np.abs(d).argmax()]; return 'on the law' if on(d) else 'too heavy' if w > 0 else 'too light'
def word(V, K):
    a = [side(d) for d in V]; k = sum(on(d) for d in K)
    if k >= 2: return 'NO TEST'
    if a.count('on the law') >= 2 and on(V.mean(0)): return 'LUMPS SETTLE ON THE LAW WHERE ORDINARY HALOS DO NOT'
    for s in ('too heavy', 'too light'):
        if a.count(s) >= 2: return f'LUMPS DO NOT SETTLE, {s}'
    return 'CANNOT TELL'
fm = lambda d: ' '.join('%+.3f' % q for q in d); KN = {k: 'ALL PASS' in open(p).read() if os.path.exists(p) else None for k in ('gas', 'field', 'halo_canonical', 'halo_alt', 'round') for p in [os.path.join(HERE, f'known_{k}.out')]}; SB = {k: '\nREFUSED' in open(p).read() if os.path.exists(p) else None for k in ('field', 'halo_canonical', 'gas') for p in [os.path.join(HERE, f'known_{k}_sabotage.out')]}
say(f'known answers: {KN}; sabotages refused: {SB}; starts {SE}'); drop = 0
for f in A0:                                                                       # (g)
    for s in SE:
        a, b = ld(s, 'main', 'none', 1), ld(s, 'half', 'none', 1)
        if b is not None: e = D(b, f) - D(a, f); bad = np.where(np.abs(e) > .05)[0]; say(f"(g) {f} {s}: half the weight less full weight {fm(e)} | {'PASS' if not len(bad) else 'MISS at ' + ', '.join('%.0f' % vote_r(f)[k] for k in bad)}")
        else: say(f'(g) {f} {s}: not there')
for f in A0:
    v = vote_r(f); say(f"\n{f}: d (dex) at {' '.join('%.0f' % r for r in v)} kpc; plus is too heavy"); K = np.array([D(ld(s, 'main', 'none', 1), f) for s in SE]); O = [ld(s, 'main', f, 1) for s in SE]
    for s, d in zip(SE, K): say(f'  control {s}: {fm(d)} | {side(d)}')
    say(f'  control mean: {fm(K.mean(0))}')
    if any(o is None for o in O): say('  the vote is not complete'); continue
    V = np.array([D(o, f) for o in O])
    for s, d, o in zip(SE, V, O): say(f'  vote    {s}: {fm(d)} | {side(d)}, worst {d[np.abs(d).argmax()]:+.3f} at {v[np.abs(d).argmax()]:.0f} kpc')
    say(f'  vote    mean: {fm(V.mean(0))} | {side(V.mean(0))}'); w = word(V, K); say(f'  WORD {f}: {w}'); say(f'  beside, up to R/2 only: {word(V[:, :-1], K[:, :-1])}')
    def about(o, n):
        r = np.sqrt(((o['x'] - o['xe']) ** 2).sum(1)); R = REDGE[f]; q = r < R; c = o['cnt']; T = o['x'][q] - o['xe']; I = (o['m'][q, None, None] * T[:, :, None] * T[:, None, :]).sum(0) / o['m'][q].sum(); e = np.sqrt(np.linalg.eigvalsh(I)); hv = o['M'][-1, 2, np.searchsorted(RAD, 200.)] / o['M'][-1, :2, np.searchsorted(RAD, 200.)].sum(); b = o['book']; l = b[b[:, 0] > TE - 1]; lost = 1 - c[1] / c[2]
        z = dmiss(f, v, o['M'][:, :2].sum(1)[:, np.searchsorted(RAD, v - 1e-6)]); ok = (np.abs(z) <= .1).all(1); k = np.where(~ok)[0]; last = 'inside the line at every reading of the last 3 Gyr' if not len(k) else 'not inside at the end' if k[-1] == len(ok) - 1 else 'inside since %.2f Gyr ago' % (TE - o['t'][k[-1] + 1])
        say(f"    {n}: calm inside R {(o['m'][q] * o['calm'][q]).sum() / o['m'][q].sum():.3f}, of all light points {o['calm'][:int(o['nl'])].mean():.3f} | touches {o['led'][0]:.0f}, breakings {o['led'][1]:.0f} ({o['led'][2]:.0f} on a free one) | meetings lost {lost:+.4f}{'' if lost <= .03 else ' MISS (f)'}, drawn over odds {c[1] / c[0]:.4f} | shape inside R: axes {e[0] / e[2]:.2f} {e[1] / e[2]:.2f} | field equation adds {l[:, 3].mean():.3f} of the push (last Gyr), {b[:, 3].mean():.3f} (all times); body's push on itself, stand-in {l[:, 1].mean():.4f}, field {l[:, 2].mean():.4f} | M200 {o['m200'][-1][0] * 10:.1f} | ball moved {np.sqrt((o['xe'] ** 2).sum()):.0f} kpc | heavy points inside 200 kpc {hv:.4f} | {last}")
    for s, o in zip(SE, O): about(o, s)
    fr = []; ran = []
    for t, (k, dr) in dict(a=('main', 2), b=('half', 1), c=('standin', 1), d=('soft3', 1)).items():
        o = ld(SE[0], k, f, dr)
        if o is None: say(f'  row ({t}) not there'); continue
        d = D(o, f); ran.append(t); turn = on(d) != on(V[0]); fr += [t] * turn; say(f"  row ({t}) {k} draw {dr}, start {SE[0]}: {fm(d)} | {side(d)}, worst {d[np.abs(d).argmax()]:+.3f}{' | TURNS IT' if turn else ''}"); about(o, f'({t})')
    say(f"  WORD {f}: {w}" + (f", FRAGILE ({', '.join(fr)})" if fr else '') + f" | rows run: {', '.join(ran) or 'none'}")
say(END); open(os.path.join(HERE, 'grade.out'), 'w').write('\n'.join(LG) + '\n')
