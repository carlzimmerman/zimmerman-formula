"""GFL2C grade by the frozen page. grade2c.py -> grade2c.out"""
import json, os, sys
sys.dont_write_bytecode = True
from go2c import *
sys.path.insert(0, B2); import numpy as np; from run import RAD, dmiss, vote_r, TE
LG = []
def say(x): print(x); LG.append(x)
def D(o, f): v = vote_r(f); i = np.searchsorted(RAD, v - 1e-6); return dmiss(f, v, o['M'][-21:, :2].sum(1)[:, i].mean(0))
def G(o, f): v = vote_r(f); i = np.searchsorted(RAD, v - 1e-6); return dmiss(f, v, o['M'][-21:, :2].sum(1)[:, i]).mean(0)      # as known.py reads (e)
fm = lambda d: ' '.join('%+.3f' % q for q in d); on = lambda d: bool((np.abs(d) <= .1).all()); nb = lambda o, t=99.: int((o['brk'][:, 0] <= t).sum()); ld = lambda r, f: np.load(out(r, f)) if os.path.exists(out(r, f)) else None
def adds(o): b = o['book']; return 'field adds: most from 1.5 Gyr to the switch %.2f, most from there to 3 Gyr %.2f' % (b[(b[:, 0] > 1.5) & (b[:, 0] < 1.83), 3].max(), b[(b[:, 0] > 1.83) & (b[:, 0] < 3), 3].max())
def end(o): return 'breakings %d, by 3 Gyr %d | calm of light points %.3f | %s' % (nb(o), nb(o, 3.), o['calm'][:int(o['nl'])].mean(), adds(o))
for f in ('canonical', 'alt'):
    v = vote_r(f); say(f"\n{f}: d (dex) at {' '.join('%.0f' % r for r in v)} kpc; plus is too heavy"); g = json.load(open(os.path.join(REPO, '_external_data', 'gwp14', 'gal', f'{f}_1e+11_7_main.json'))); w = np.interp(np.log(v), np.log(g['rr']), g['d']); line = np.r_[np.full(len(v) - 1, .06), .1]
    for n, p in (('the vote', '1008_main_%s_1.npz'), ('row (d)', '1008_soft3_%s_1.npz')): o = np.load(os.path.join(OLD, p % f)); say(f'  {n:9s}{fm(D(o, f))} | {"on" if on(D(o, f)) else "off"} | {end(o)}')
    dd = np.load(os.path.join(OLD, '1008_soft3_%s_1.npz' % f)); R = {}
    for r in ('C1', 'C2'):
        o = ld(r, f)
        if o is None: say(f'  {r} not there'); continue
        e = G(o, f); R[r] = bool((np.abs(e - w) <= line).all()) and abs(o['t'][-1] - TE) < 1e-6; say(f'  {r}       {fm(e)} | less GWP14 {fm(e - w)} | {"PASS" if R[r] else "MISS"} | {end(o)}')
    o = ld('B', f)
    if o is not None: R['B'] = nb(o, 3.) >= 2000 and float(o['t'][-1]) >= 3 - 1e-6; say(f"  B, to {float(o['t'][-1]):.2f} Gyr | {end(o)} | {'breaks again' if R['B'] else 'does not break again'}")
    else: say('  B not there')
    for r in ('A', 'D'):
        o = ld(r, f)
        if o is None: say(f'  {r} not there'); continue
        assert abs(o['t'][-1] - TE) < 1e-6; d = D(o, f); R[r] = on(d); R[r + 'n'] = nb(o); say(f'  {r}        {fm(d)} | {"on" if on(d) else "off"}, worst {d[np.abs(d).argmax()]:+.3f} | {end(o)}')
        if r == 'A': k = o['book'][:, 0] < 1.83; say('           up to the switch, less row (d): what the field adds differs by %.4f at most, breakings %d against %d' % (np.abs(o['book'][k, 3] - dd['book'][k, 3]).max(), nb(o, 1.83), nb(dd, 1.83)))
    if not {'A', 'B', 'C2'} <= set(R): say(f'  WORD {f}: not ready'); continue
    say(f"  WORD {f}: " + ('THE SWITCH DID IT' if R['A'] and R['An'] < 2000 and R['C2'] and R['B'] else 'NOT THE SWITCH' if R['C2'] and not R['A'] else 'CANNOT TELL')); say('  beside: the vote with the flux held at all times ' + ('is not there yet' if 'D' not in R else 'stays on the law' if R['D'] else 'LEAVES THE LAW: the vote hangs on the switch'))
say('\nGFL2C; after the fact, not blind; information only; adopts nothing; FRAGILE stays; kappa = 1/2, 5.41 FITTED; footings never pooled'); open(os.path.join(HERE, 'grade2c.out'), 'w').write('\n'.join(LG) + '\n')
