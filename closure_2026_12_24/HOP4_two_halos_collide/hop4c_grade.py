"""Grades HOP4's addendum B by its page. python3 -B hop4c_grade.py -> hop4c_grade.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); SEEN = {'canonical': -.056, 'alt': -.084}
def read(n):
    L = [l.split() for l in open(n) if l.startswith('B ')]; t = np.array([float(l[1]) for l in L]); c = float(L[-1][3]); les = np.array([float(l[10]) for l in L]); e = np.array([[float(q) for q in l[12:16]] for l in L]); bk = np.array([float(l[17]) for l in L]); at = lambda a: (t - c >= a - .25 - 1e-6) & (t - c <= a + .25 + 1e-6)
    assert c > 0 and t[-1] - c >= 3.24, n
    return dict(crash=c, books=np.abs(bk[t - c <= 2.25]).max(), **{'e%d' % a: e[at(a)].mean() for a in (1, 2, 3)}, four=e[at(2)].mean(0), les=les[at(2)].mean())
if __name__ == '__main__':
    from hop4c_run import J, name
    O = []; say = lambda s: (print(s), O.append(s))
    for f in ('canonical', 'alt'):
        say('== %s ==' % f); n_ = {}; on = {}
        for one in (1, 0):
            on[one] = []; m = []
            for j in [j for j in J if j[0] == f and j[3] == one]:
                r = read(name(j)); w = ''
                if r['books'] > .03:
                    if os.path.exists(name(j, True)): r = read(name(j, True)); w = ' (half the step)'
                    else: w = ' (books: repeat owed)'
                ok = bool(abs(r['e2']) <= .1) if r['books'] <= .03 else None; on[one].append((j[1], j[2], ok)); m.append(r['e2'])
                say('  %-13s share %s history %-2d %s: 1, 2, 3 billion years after the crash %+.3f %+.3f %+.3f; at 15, 20, 27, 40 kpc %s; losing mark %.3f; crash at %.2f; books %.3f%s' % ('law on record' if one else 'the rule', j[1], j[2], {True: 'IN TIME', False: 'OFF', None: 'NO READING'}[ok], r['e1'], r['e2'], r['e3'], ' '.join('%+.3f' % q for q in r['four']), r['les'], r['crash'], r['books'], w))
            say('  %-13s mean of the four %+.3f; Andromeda is seen at %+.3f +- 0.12, so %+.1f errors apart' % ('law on record' if one else 'the rule', np.mean(m), SEEN[f], (np.mean(m) - SEEN[f]) / .12))
        bad = ['share %s history %d' % q[:2] for q in on[0] if q[2] is False]
        say('  THE WORD, %s: %s' % (f, 'NO WORD' if any(q[2] is not True for q in on[1]) or (any(q[2] is None for q in on[0]) and len(bad) < 2) else 'NOT IN TIME' if len(bad) > 1 else 'ALL BUT ONE (%s)' % bad[0] if bad else 'JOINED IN TIME'))
    say('HOP4 addendum B; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(H + '/hop4c_grade.out', 'w').write('\n'.join(O) + '\n')
