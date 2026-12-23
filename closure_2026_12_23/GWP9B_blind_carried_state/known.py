"""GWP9B known answers. python3 -B known.py -> known.out; exit 1 when the sabotage is refused and all else passes, 2 otherwise"""
import re, subprocess, sys
import numpy as np
from model import *
out = open(os.path.join(HERE, 'known.out'), 'w'); bad = 0; loose = 0
def say(x): print(x, flush=True); out.write(x + '\n')
GAL = os.path.join(EXT, 'gal')
def gb(sc, tl, cap=4e-4, np_=0):
    o = subprocess.run([GAL] + f'test=6 cm=1e12 rb=200 sc={sc} tl={tl} tend=8 cap={cap} n=2000 tr=1 nopay={np_}'.split(), capture_output=True, text=True).stdout
    c = [float(x) for x in re.findall(r'calm share (\S+)', o)]; return float(re.search(r'stray (\S+) of', o)[1]), c
def sb(foot, M, Rb, sc, tau, eta=.05, dt=.02, np_=0):
    e, l = ball(foot, M, Rb, sc, tau, nopay=np_, eta=eta, dt=dt); t = e[:, :4].sum(1); return np.abs(t - t[0]).max() / (e[:, 2].max() + e[-1, 4]), e[::25, 5]
def ck(tag, fun, *a, fine=None):
    global bad, loose
    for np_ in (0, 1):
        x, c = fun(*a, np_=np_); h = ''
        if not np_ and x > .02 and fine: x0 = x; x, c = fun(*a, np_=0, **fine); h = f' (step halved; {x0:.4f} before)'
        ok = x <= .02
        if np_: loose += ok; w = 'NOT REFUSED' if ok else 'refused'
        else: bad += not ok; w = 'PASS' if ok else 'FAIL'
        say(f'{w}  {"SABOTAGE, changes of state not paid" if np_ else "books"}: {tag}: stray {x:.4f} of largest field energy plus handed over (0.02 allowed){h}; calm share every 0.5 Gyr ' + ' '.join(f'{q:.2f}' for q in c))
for sc in (40, 60):
    for tl in ('1e30', '2'): ck(f'galaxy program, ball 1e12 Msun, 200 kpc, s_c {sc} km/s, ' + ('no loss' if tl != '2' else 'loss, tau 2 Gyr'), gb, sc, tl, fine=dict(cap=2e-4))
for sc in (300, 400):   # 1500 kpc (first run, known_first_balls.out) never stirred; radius picked by the calm share alone
    for tau in (0., 2.): ck(f'cluster program, ball 1e14 Msun, 700 kpc, s_c {sc} km/s, ' + ('no loss' if not tau else 'loss, tau 2 Gyr'), sb, 'canonical', 100., 700., sc, tau, fine=dict(eta=.025, dt=.01))
old = dict(((q[1], q[2], q[5]), re.search(r' lm=(\S+)', q[6])[1]) for q in (s.rstrip().split('|') for s in open(os.path.join(EXT, '..', 'gwp4b', 'gal_vote.txt'))))
for f in A0:
    h = 'rat=20 aa=1 tg=3 tau=1.5'; o = subprocess.run([GAL] + f'a0={"9.3603e-11" if f == "canonical" else "1.1312e-10"} mb=1e11 tl=2 sc={SET["own"](f):.12g} fall=1 n=4000 free=1 nothrow=1 {h}'.split(), capture_output=True, text=True).stdout
    a, b = (np.array([float(x) for x in s.split(',')]) for s in (old[(f, '1e11', h)], re.search(r' lm=(\S+)', o)[1])); g = np.abs(a - b).max(); ok = g <= .02; bad += not ok
    say(f'{"PASS" if ok else "FAIL"}  state free and at once, no throws, 1e11 Msun {f}, {h}: largest gap to GWP4B at any read radius {g:.3f} dex (0.02 allowed)')
say(f'KNOWN ANSWERS: {bad} FAIL; SABOTAGE ' + ('refused every time' if not loose else f'NOT REFUSED {loose} times')); out.close(); sys.exit(1 if not bad and not loose else 2)
