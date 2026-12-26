"""PWO1, test 5: galaxies inside clusters (FROZEN_CRITERIA.md section 3.5). DHC1's own program and its own middle galaxy, read only: how much more mass a member would hold inside its half-light radius than a lone galaxy,
if fast charge could break its halo only while that was still calm. Members came in 3.2, 5.3 and 7.1 billion years ago. Measured: +0.011 +- 0.022 dex (0.009 and the stars' 0.02).
python3 -B pwo1_members.py -> pwo1_members.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import json, os, sys
import numpy as np
from concurrent.futures import ThreadPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); D = os.path.abspath(H + '/../../closure_2026_12_24/DHC1_denser_halos_in_clusters'); sys.path.insert(0, D); import dhc1_forecast as F
NOW, TT = 13.783, (1.65, 2.65, 3.75, 4.75, 7.25, 8.25, 10., 13.783); OUT = []; say = lambda x='': (print(x, flush=True), OUT.append(x)); MID = {'canonical': (9.12e10, .32), 'alt': (8.83e10, .36)}      # DHC1's middle galaxy inside a cluster (its dhc1_after.out)
DEL, ERR = .0105, float(np.hypot(.009, .02)); W = {}
def ask(f, kind, th):
    M, x = MID[f]; T = [max(0., th - (NOW - a)) for a in (F.TS if kind == 'main' else F.TS[:1])]; return F.IN[kind] * float(np.mean([F.case(f, M, x, kind, 4., t)[0] if t > .02 else 0. for t in T])), T
if __name__ == '__main__':
    say('PWO1, test 5: extra mass inside the half-light radius that cluster galaxies should show, dex; measured %+.3f +- %.3f' % (DEL, ERR))
    with ThreadPoolExecutor(5) as p: R = {(f, k, t): p.submit(ask, f, k, t) for f in MID for k in ('main', 'kind') for t in TT}
    for f in MID:
        for t in TT:
            (a, T), (b, _) = R[f, 'main', t].result(), R[f, 'kind', t].result(); s = (a - DEL) / ERR; ok = s < 3; W['%s|%g' % (f, t)] = bool(ok); say('  %-9s hand-over at %-6s time inside while calm %s billion years: asked %+.3f (kindest settings %+.3f); the measurement lies %.1f errors below: %s' % (f, 'never' if t > 13 else '%g' % t, ', '.join('%.2f' % x for x in T), a, b, s, 'PASS' if ok else 'no'))
        say('  %-9s known answer: never handed over gives DHC1\'s own forecast for its middle galaxy (0.395 and 0.183 canonical, 0.432 and 0.207 alt)' % f)
    say('  form G: every galaxy hands over a delay after it has gathered; at 1.65, 3.75, 7.25 plus the delay. A member that came in later than that asks for zero.'); json.dump(W, open(os.path.abspath(H + '/../../_external_data/pwo1') + '/members.json', 'w'))
    say('PWO1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(H + '/pwo1_members.out', 'w').write('\n'.join(OUT) + '\n')
