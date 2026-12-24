"""GWP13B known answers. python3 -B known.py -> known.out; exit 1 when the sabotage is refused and all else passes, 2 otherwise"""
import re, subprocess, sys
import model as M
from model import *
out = open(os.path.join(HERE, 'known.out'), 'w'); bad = 0; loose = 0; OLD = os.path.join(HERE, '..', 'GWP9B_blind_carried_state')
def say(x): print(x, flush=True); out.write(x + '\n')
def ok(c, x): global bad; bad += not c; say(('PASS  ' if c else 'FAIL  ') + x)
def sh(p, a): return subprocess.run([os.path.join(EXT, p)] + a.split(), capture_output=True, text=True).stdout
CC = ['/usr/bin/clang', '-O3', '-mcpu=native', '-w']
subprocess.check_call(CC + ['-o', os.path.join(EXT, 'gal'), os.path.join(HERE, 'gal.c')])
# (a) gas at rest
for wb, fi in (('1e27', 1), ('250', 1), ('400', 1), ('1e27', .5), ('250', .5)):
    s = sh('gal', f'test=7 n=20000 k=200 cm=1e13 s=100 trials=40000 wb={wb} fi={fi}')
    ra, wa, br, th, so, fa, off = (float(re.search(w + r' (\S+)', s)[1]) for w in ('rate', 'warmth', 'share', 'textbook', 'softrate', 'fastrate', 'off'))
    fast = wb != '1e27'; ok(abs(ra - 1) < .02 and (fast or abs(wa - 1) < .02) and abs(br - th) <= .03 * th and abs(so - 1) < .03 and abs(fa - 1) < .03 and off == 0,
       f'gas at rest, s 100 km/s, w_b {wb}, calm share {fi}: meetings between calm charges over k rho 200 km/s h {ra:.4f}; ' + (f'share at w_b or faster {br:.4f}, textbook {th:.4f}; ' if fast else f'warmth per soft meeting over 1.5 s^2 {wa:.4f}; ') + f'slow ones between calm charges over textbook {so:.4f}' + (f', fast ones of calm charge with all charge {fa:.4f}' if fast else '') + f'; steps whose books are off {off:.0f}')
# (b) lone balls
def gb(a):
    s = sh('gal', 'test=6 cm=1e12 rb=200 tend=8 n=3000 ' + a); return float(re.search(r'stray (\S+) of', s)[1]), re.search(r'soft (\d+) breaking (\d+); calm at the end (\S+)', s).groups()
def sb(a):
    e, l = ball(Rb=2000., T=15., **a); x = e[:, :4].sum(1); return np.abs(x - x[0]).max() / (e[:, 2].max() + e[-1, 3] + e[-1, 4]), (int(l[2]), int(l[3]), round(1 - e[-1, 7], 3))
for tag, f, C_ in (('galaxy program, 1e12 Msun', gb, ('k=0', 'k=200', 'k=200 wb=150', 'k=200 wb=150 cap=2e-4 wid=.025', 'k=800 wb=150', 'k=200 wb=150 nohand=1')),
                   ('cluster program, 1e14 Msun', sb, (dict(k=0.), dict(k=200.), dict(k=200., wb=300.), dict(k=200., wb=300., eta=.025, dt=.01, wid=.025), dict(k=800., wb=300.), dict(k=200., wb=300., nohand=1)))):
    for a in C_:
        x, c = f(a); t = f'lone ball, {tag}, {a}: stray {x:.5f} (0.01 allowed); soft {c[0]}, breaking {c[1]}, calm at the end {c[2]}'
        if 'nohand' in str(a): loose += x <= .01; say(('NOT REFUSED' if x <= .01 else 'refused') + "  SABOTAGE, the push's energy vanishes: " + t)
        else: ok(x <= .01, t)
# (c) the two lines changed back: GWP12B's stored voting runs
A = {'canonical': 'a0=9.3603e-11 k=50 wb=800', 'alt': 'a0=1.1312e-10 k=50 wb=900'}; G12 = os.path.join(EXT, '..', 'gwp12b')
for f, m, n, h, i in (('canonical', '3e11', 16000, 'rat=60 aa=0.5 tg=3 tau=1.5', '7'), ('alt', '1e9', 6000, 'rat=20 aa=1 tg=1.5 tau=0.3', '3')):
    old = [s.split('|')[4] for s in open(os.path.join(G12, 'gal_vote.txt')) if s.split('|')[1:4] == [f, m, i]][0]; new = sh('gal', f'law=0 mb={m} n={n} {A[f]} {h}')
    a, b = (np.array([float(x) for x in re.search(r' lm=(\S+)', s)[1].split(',')]) for s in (old, new)); ok(np.abs(a - b).max() < 1e-8, f'the two lines changed back, galaxy {m} Msun {f}, history {i}: largest gap to GWP12B {np.abs(a - b).max():.1e} dex')
for kind, f, e, wb in (('XCOP', 'canonical', .4, 800.), ('CLASH', 'alt', .25, 900.)):
    a = np.load(os.path.join(G12, f'cl_vote_{kind}_{f}_{e}.npz')); b = cluster(kind, f, e, law=0, k=50., wb=wb); x = np.abs(np.log10(a['K'] / b[0])).max(); ok(x < 1e-9, f'the two lines changed back, {kind}-like cluster {f}, history {e}: largest gap to GWP12B {x:.1e} dex')
say(f'KNOWN ANSWERS: {bad} FAIL; SABOTAGE ' + ('refused every time' if not loose else f'NOT REFUSED {loose} times')); out.close(); sys.exit(1 if not bad and not loose else 2)
