# Lead's check of SYN3's firm rows, from the lanes' own printed numbers. No SYN3 code opened.  python3 -B check3.py [MUT]
import sys
mut = 'MUT' in sys.argv; bad = []
def ok(n, c): print(n, 'PASS' if c else 'FAIL'); bad.extend([] if c else [n])
# LIP4 (LIP4_RESULT.md, graded run): chi2 on 15 bins of the simulation's three lines; form B's from LIP1 as printed, and as corrected by NWT12R
line = dict(LM=49.0, LMv1=41.2, LMn=64.6)
old, new = dict(canonical=27.0, alt=19.7), dict(canonical=49.5, alt=38.7)
if mut: new = old
word = lambda fb: 'FORM B CLOSER' if all(v - fb >= 9 for v in line.values()) else ('SIMULATION CLOSER' if line['LM'] - fb <= -9 else 'NOT SEPARATED')
for f in old:
    print(f, 'printed', word(old[f]), '| corrected', word(new[f]), {k: round(v - new[f], 1) for k, v in line.items()})
    ok(f'{f}: printed word returned', word(old[f]) == 'FORM B CLOSER'); ok(f'{f}: word changes to NOT SEPARATED', word(new[f]) == 'NOT SEPARATED')
# MWA0: kappa 0.6125 +- 0.0556 (its own table) and a0 = 9.3603e-11 at kappa 1/2, so the error on a0 follows
a, e = 0.6125 / .5 * .93603, 0.0556 / .5 * .93603
print('MWA0 a0 %.4f +- %.3f e-10' % (a, e)); ok('MWA0 error is 0.104 and not 0.0104', abs(e - .104) < .002 and abs(a - 1.1466) < .001)
# NWT15: its own sum, ten passes of form B plus three; one of the ten, G12, now waits for data (decision 442a46739f)
ok('NWT15: 13 becomes 12', 10 + 3 == 13 and 9 + 3 == 12)
sys.exit(1 if bad else 0)
