"""GWP12B known answers. python3 -B known.py -> known.out; exit 1 when the sabotage is refused and all else passes, 2 otherwise"""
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
    s = sh('gal', f'test=7 n=20000 k=50 cm=1e14 s=100 trials=6000 wb={wb} fi={fi}')
    n, ra, wa, br, th, off = (float(re.search(p, s)[1]) for p in (r'meetings (\d+)', r'over textbook (\S+);', r'2 s\^2 m (\S+);', r'share breaking (\S+),', r'breaking \S+, textbook (\S+);', r'off (\d+)'))
    ok(abs(ra - 1) < .02 and (wb != '1e27' or abs(wa - 1) < .02) and abs(br - th) < .03 * max(th, .1) + .001 and off == 0, f'gas at rest, s 100 km/s, w_b {wb}, calm share {fi}: {n:.0f} meetings; rate over textbook {ra:.4f}' + (f'; warmth per soft meeting over 2 s^2 {wa:.4f}' if wb == '1e27' else f'; share breaking {br:.4f}, textbook {th:.4f}') + f'; steps whose books (motion, warmth, freed) are off: {off:.0f}')
# (b) lone balls
def gb(a):
    s = sh('gal', 'test=6 cm=1e12 rb=200 tend=8 n=3000 ' + a); return float(re.search(r'stray (\S+) of', s)[1]), re.search(r'soft (\d+) breaking (\d+); calm at the end (\S+)', s).groups()
def sb(a):
    e, l = ball(Rb=2000., T=15., **a); x = e[:, :4].sum(1); return np.abs(x - x[0]).max() / (e[:, 2].max() + e[-1, 3] + e[-1, 4]), (int(l[2]), int(l[3]), round(1 - e[-1, 7], 3))
for tag, f, C_ in (('galaxy program, 1e12 Msun', gb, ('k=0', 'k=50', 'k=50 wb=150', 'k=50 wb=150 cap=2e-4 wid=.025', 'k=200 wb=150', 'k=50 wb=150 nohand=1')),
                   ('cluster program, 1e14 Msun', sb, (dict(k=0.), dict(k=50.), dict(k=50., wb=300.), dict(k=50., wb=300., eta=.025, dt=.01, wid=.025), dict(k=200., wb=300.), dict(k=50., wb=300., nohand=1)))):
    for a in C_:
        x, c = f(a); t = f'lone ball, {tag}, {a}: stray {x:.5f} (0.01 allowed); soft {c[0]}, breaking {c[1]}, calm at the end {c[2]}'
        if 'nohand' in str(a): loose += x <= .01; say(('NOT REFUSED' if x <= .01 else 'refused') + "  SABOTAGE, the push's energy vanishes: " + t)
        else: ok(x <= .01, t)
# (c) k = 0 against GWP9B's programs with their switch, loss and throws beyond reach; both built without freedom to reorder sums
NF = CC + ['-ffp-contract=off']; p = os.path.join(EXT, 'gal9b')
src = open(os.path.join(OLD, 'gal.c')).read().replace('"%s%.3f",k?",":"",lm[k]', '"%s%.9g",k?",":"",lm[k]').replace('"xch.h"', '"%s"' % os.path.join(OLD, 'xch.h')); open(p + '.c', 'w').write(src)
subprocess.check_call(NF + ['-o', p, p + '.c']); subprocess.check_call(NF + ['-o', os.path.join(EXT, 'gal_nc'), os.path.join(HERE, 'gal.c')])
h = 'rat=20 aa=1 tg=3 tau=1.5 mb=1e11 n=4000 gr=1'
q = [np.array([float(x) for x in re.search(r' lm=(\S+)', sh(b, h + a))[1].split(',')]) for b, a in (('gal_nc', ' k=0 fi=.8'), ('gal9b', ' tl=1e30 sc=1e30'))]
ok(np.abs(q[0] - q[1]).max() < 1e-8, f'k = 0, galaxy 1e11 Msun: largest gap to GWP9B without switch, loss, throws {np.abs(q[0] - q[1]).max():.1e} dex (printed to 9 digits)')
s9 = open(os.path.join(OLD, 'model.py')).read().replace('os.path.dirname(os.path.abspath(__file__))', repr(OLD)).replace("os.path.join(EXT, 'shell.so')", repr(os.path.join(EXT, 'shell9b.so'))).replace("'-ffast-math'", "'-ffp-contract=off'")
N9 = {}; exec(s9, N9); N9['edges'] = edges
nc = os.path.join(EXT, 'shell_nc.so'); subprocess.check_call(NF + ['-shared', '-o', nc, os.path.join(HERE, 'shell.c')]); keep = M.lib; M.lib = C.CDLL(nc)
for kind in KIND:
    a = cluster(kind, 'canonical', .4, n=6000, no=1500, rawm=1); b = N9['cluster'](kind, 'canonical', 0., .35, .4, n=6000, no=1500, eta=.05, sc=1e30, fall=0)
    x = np.abs(np.log10(a[0].mean(0) / b[0].mean(0))).max(); ok(x < 1e-9, f'k = 0, {kind}-like cluster: largest gap to GWP9B without switch, loss, throws {x:.1e} dex (1e-9 allowed)')
M.lib = keep
say(f'KNOWN ANSWERS: {bad} FAIL; SABOTAGE ' + ('refused every time' if not loose else f'NOT REFUSED {loose} times')); out.close(); sys.exit(1 if not bad and not loose else 2)
