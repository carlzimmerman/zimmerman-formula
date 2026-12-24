"""HOP2 known answers (FROZEN_CRITERIA.md section 4): python3 -B hop2_check.py -> hop2_check.out. 1e10 Msun, canonical, history 0; the stored HOP1 run is read from _external_data/hop1/gal_vote.txt. Information only; adopts nothing"""
import subprocess, os, re
from multiprocessing.pool import ThreadPool
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/../../_external_data'; A = 'mb=1e10 n=6000 a0=9.3603e-11 k=500 q=.15 wb=900 rat=20 aa=0.5 tg=1.5 tau=0.3 loose=.5'.split()
f = lambda x: subprocess.run(['nice', '-n', '8', D + '/hop2/gal'] + A + x, capture_output=True, text=True).stdout; g = lambda s: dict(re.findall(r'(\S+?)=(\S+)', s))
with ThreadPool(3) as p: z, top, no = p.map(f, [['rest=0'], ['rest=9'], ['nojoin=1']])
old = g([s for s in open(D + '/hop1/gal_vote.txt') if s.startswith('vote|canonical|1e10|0|')][0]); a, t, n = g(z), g(top), g(no); new = ('loosec', 'still'); same = all(a[k] == v for k, v in old.items() if k not in new)
L = ['%s (1) clause at zero speed: a stored HOP1 run comes back, every printed digit: %s' % ('PASS' if same else 'FAULT', same), '%s (2) line above every speed: slow touches %s (0 needed); passed by %s' % ('PASS' if t['soft'] == '0' else 'FAULT', t['soft'], t['still']),
     '%s SABOTAGE, nobody goes over: on the law %s, worst %s at %s kpc, strangers inside R over ordinary matter %s: %s' % ('PASS' if n['OK'] != '1' else 'FAULT', n['OK'], n['worst'], n['at'], n['loose'], 'refused' if n['OK'] != '1' else 'NOT refused')]
L.append('ALL PASS' if all(s.startswith('PASS') for s in L) else 'FAULT'); L.append('HOP2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); print('\n'.join(L)); open(H + '/hop2_check.out', 'w').write('\n'.join(L) + '\n')
