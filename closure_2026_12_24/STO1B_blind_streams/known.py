"""STO1B known answers (STO1's section 3). python3 -B known.py -> known.out; exit 0 when all pass. The sabotage is graded by grade.py"""
import re, subprocess, sys
from model import *
from grid import SETTING
from galrun import SET, H as HI, NS
out = open(os.path.join(HERE, 'known.out'), 'w'); bad = 0
def say(x): print(x, flush=True); out.write(x + '\n'); out.flush()
def ok(c, x): global bad; bad += not c; say(('PASS  ' if c else 'FAIL  ') + x)
def sh(a): return subprocess.run([os.path.join(EXT, 'gal')] + a.split(), capture_output=True, text=True).stdout
subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-w', '-o', os.path.join(EXT, 'gal'), os.path.join(HERE, 'gal.c')])
num = lambda s, w: float(re.search(w + r' (\S+)', s)[1])
# (2) a gas in a box, line for rest 30 km/s
B = 'test=9 n=20000 k=500 cm=4e12 trials=4000 '
s = sh(B + 'still=1 tr=0'); ok(num(s, 'touches') == 0 and num(s, 'passed over') > 1000, 'box, all at 10 km/s: ' + s.strip())
s = sh(B + 'still=1 tr=1'); ok(abs(num(s, 'ratio') - 1) < .03 and num(s, 'slow shells changed') == 0, 'box, half at 10, half at 100 km/s: ' + s.strip())
s = sh(B + 'tr=0'); ok(num(s, 'touches') > 1000, 'the same box, clause off (slow ones do touch): ' + s.strip())
# (3) half calm and at rest, struck at 1000 km/s
for fi in (1, 0):
    for st in (1, 0): s = sh(f'test=10 n=20000 k=500 cm=4e12 trials=4000 s=1000 wb=900 fi={fi} still={st}'); ok(abs(num(s, 'ratio') - 1) < .03 and num(s, 'set moving') == 0, f'struck at 1000 km/s by {"calm" if fi else "free"} charge, clause {"on" if st else "off"}: ' + s.strip())
s = sh('test=10 n=20000 k=500 cm=4e12 trials=400 s=800 wb=900 fi=1 still=1'); ok(num(s, 'broken') == 0 and num(s, 'set moving') == 0, 'struck at 800 km/s, below w_b: ' + s.strip())
# (1) clause off: GWP14B's stored runs
for tag, m, f, i, a in (('xboth0', '1e11', 'canonical', 3, 'both0=1'), ('vote', '1e9', 'alt', 5, '')):
    old = [s.rstrip('\n').split('|')[4] for s in open(os.path.join(OLD, f'gal_{tag}.txt')) if s.split('|')[1:4] == [f, m, str(i)]][0]
    new = sh(f'mb={m} n={NS[m]} {SET[f]} {HI[i]} {a}').strip(); ok(new.startswith(old), f'clause off, galaxy {m} Msun {f} history {i}, against stored {tag}: every printed number the same: {new.startswith(old)}'); say('      share that moves inside 0.1, 0.25, 0.5, 1, 2 R: ' + new.split('mov=')[1])
import groups as Q
for v, st, f, e, a in (('both0', 1, 'canonical', .4, dict(both0=1)), ('vote', 2, 'alt', .25, {})):
    d = np.load(os.path.join(OLD, f'grp_{v}_{st}_{f}_{e}.npz')); t, Mt = Q.body(st)[:2]; o = cluster('XCOP', f, e, table=t, Mt=Mt, Rb0=2000., R=Q.GRID, z=.02, **SETTING, **a)
    x = np.abs(o[0] - d['K']).max(), np.abs(o[1] - d['b']).max(), np.abs(call.led - d['led']).max(); ok(max(x) == 0, f'clause off, group body {st} {f} {e}, against stored {v}: largest gap in K, b, ledger {x}')
say(f'KNOWN ANSWERS: {bad} FAIL'); out.close(); sys.exit(bad > 0)
