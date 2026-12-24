"""GWP14B known answers. python3 -B known.py -> known.out; exit 1 when the sabotage is refused and all else passes, 2 otherwise"""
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
    s = sh('gal', f'test=7 n=20000 k=500 cm=4e12 s=100 trials=20000 wb={wb} fi={fi}')
    ra, wa, br, th, so, fa, off = (float(re.search(w + r' (\S+)', s[s.index('GAS13'):])[1]) for w in ('rate', 'warmth', 'share', 'textbook', 'softrate', 'fastrate', 'off'))
    he = float(re.search(r'ratio (\S+)', s)[1]); fast = wb != '1e27'
    ok(abs(ra - 1) < .02 and (fast or abs(wa - 1) < .03) and abs(br - th) <= .03 * th and abs(so - 1) < .03 and abs(fa - 1) < .03 and off == 0 and abs(he - 1) < 1e-3,
       f'gas at rest, s 100 km/s, w_b {wb}, calm share {fi}: meetings between calm charges over K rho 200 km/s h {ra:.4f}; ' + (f'share at w_b or faster {br:.4f}, textbook {th:.4f}; ' if fast else f'warmth per touch over 1.5 s^2 q(2-q) {wa:.4f}; ') + f'slow ones between calm charges over textbook {so:.4f}' + (f', fast ones of calm charge with all charge {fa:.4f}; warmth of the breakings over the field energy that was lost {he:.6f}' if fast else '') + f'; steps in which motion and warmth do not add up {off:.0f}')
# (b) the drag
for q in (.2, .1):
    s = sh('gal', f'test=8 n=20000 k=500 cm=1e13 q={q} trials=60'); x = float(re.search(r'exp\(-1/2\) (\S+)', s)[1]); ok(abs(x - 1) < .02, f'drag, q {q}: speed kept by a cold stream over exp(-1/2) {x:.4f}')
# (c) lone balls
def gb(a):
    s = sh('gal', 'test=6 cm=1e12 rb=200 tend=8 n=3000 eps=.5 ad=.03 ' + a); return float(re.search(r'stray (\S+) of', s)[1]), re.search(r'soft (\d+) breaking (\d+); calm at the end (\S+)', s).groups()
def sb(a):
    e, l = ball(Rb=2000., T=15., **a); x = e[:, :4].sum(1); return np.abs(x - x[0]).max() / (e[:, 2].max() + e[-1, 3]), (int(l[2]), int(l[3]), round(1 - e[-1, 7], 3))
for tag, f, C_ in (('galaxy program, 1e12 Msun', gb, ('k=0', 'k=500', 'k=500 wb=150', 'k=500 wb=150 cap=2e-4 ad=.015 wid=.025 n=6000', 'k=2000 wb=150', 'k=500 wb=150 nohand=1')),
                   ('cluster program, 1e14 Msun', sb, (dict(k=0.), dict(k=500.), dict(k=500., wb=300.), dict(k=500., wb=300., eta=.025, dt=.01, wid=.025, n=8000), dict(k=2000., wb=300.), dict(k=500., wb=300., nohand=1)))):
    for a in C_:
        x, c = f(a); t = f'lone ball, {tag}, {a}: stray {x:.5f} (0.01 allowed); touches {c[0]}, breakings {c[1]}, calm at the end {c[2]}'
        if 'nohand' in str(a): loose += x <= .01; say(('NOT REFUSED' if x <= .01 else 'refused') + '  SABOTAGE, warmth of a breaking left off the books: ' + t)
        else: ok(x <= .01, t)
# (d) GWP13's law put back: GWP13B's stored voting runs
A = {'canonical': 'a0=9.3603e-11 k=200 wb=800', 'alt': 'a0=1.1312e-10 k=200 wb=800'}; G13 = os.path.join(EXT, '..', 'gwp13b')
for f, m, n, h_, i in (('canonical', '3e11', 16000, 'rat=60 aa=0.5 tg=3 tau=1.5', '7'), ('alt', '1e9', 6000, 'rat=20 aa=1 tg=1.5 tau=0.3', '3')):
    old = [s.split('|')[4] for s in open(os.path.join(G13, 'gal_vote.txt')) if s.split('|')[1:4] == [f, m, i]][0]; new = sh('gal', f'law=1 ad=0 mb={m} n={n} {A[f]} {h_}')
    a, b = (np.array([float(x) for x in re.search(r' lm=(\S+)', s)[1].split(',')]) for s in (old, new)); ok(np.abs(a - b).max() < 1e-8, f"GWP13's law put back, galaxy {m} Msun {f}, history {i}: largest gap to GWP13B {np.abs(a - b).max():.1e} dex")
a = np.load(os.path.join(G13, 'cl_vote_CLASH_alt_0.25.npz')); b = cluster('CLASH', 'alt', .25, law=1, k=200., wb=800.); x = np.abs(np.log10(a['K'] / b[0])).max(); ok(x < 1e-9, f"GWP13's law put back, CLASH-like cluster alt, history 0.25: largest gap to GWP13B {x:.1e} dex")
# (e) sideways motion: 2e11 Msun, a cluster of 3e14 Msun: neither votes
for c in (0, 1):
    s = sh('gal', f'mb=2e11 n=12000 a0=9.3603e-11 k=500 wb=900 rat=60 aa=1 tg=6 tau=2.5 cancel={c}'); x = float(re.search(r'got=(\S+)', s)[1])
    cluster('CLASH', 'canonical', .45, k=500., wb=900., Mt=100., cancel=c, both0=c); y = call.led[6]; t = f'share of the fallen charge that got its sideways motion: galaxy {x:.5f}, cluster {y:.5f}'
    if c: loose += min(x, y) > .999; say(('NOT REFUSED' if min(x, y) > .999 else 'refused') + '  SABOTAGE, a meeting before the first turn cancels the sideways motion: ' + t)
    else: ok(min(x, y) > .999, t)
# (f) all charge free from the start = no push at all (GWP13B's ordinary halos)
for kind in KIND:
    a = np.load(os.path.join(G13, f'cl_ctrl_{kind}_canonical_0.4.npz')); b = cluster(kind, 'canonical', .4, allfree=1, k=500., wb=900.); x = np.log10(b[0].mean(0) / a['K'].mean(0))[[1, 4]]; ok(np.abs(x).max() < .05, f'all charge free from the start, {kind}-like cluster 0.4, against my ordinary halo without a push: {x[0]:+.4f}, {x[1]:+.4f} dex at 100, 300 kpc')
say(f'KNOWN ANSWERS: {bad} FAIL; SABOTAGE ' + ('refused every time' if not loose else f'NOT REFUSED {loose} times')); out.close(); sys.exit(1 if not bad and not loose else 2)
