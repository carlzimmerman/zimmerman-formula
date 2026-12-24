"""OWH2 (FROZEN_CRITERIA.md): python3 -B owh2.py check | run TAG N [canonical,alt] | grade      TAG: vote control a_clause b_late c_quarter d_nokick e_ten. Runs go to _external_data/owh2/gal_TAG.txt, what is there is left out.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import subprocess, sys, os, re
from multiprocessing.pool import ThreadPool
HE = os.path.dirname(os.path.abspath(__file__)); D = HE + '/../../_external_data'; E = D + '/owh2'; SET = {'canonical': 'a0=9.3603e-11 k=500 q=.15 wb=900', 'alt': 'a0=1.1312e-10 k=500 q=.15 wb=900'}; NS = {'1e9': 6000, '1e10': 6000, '1e11': 6000, '3e11': 8000}
H = ['rat=%d aa=%g tg=%g tau=%g' % (q, a, g, t) for q in (20, 34, 60) for a in (.5, 1) for g, t in ((1.5, .3), (3, 1.5), (6, 2.5))]; HI = (4, 5, 1, 7, 10, 11, 2, 8); LAW = dict(loose=0, share=.5, tm=7, kick=1, own=2, help=1, late=1)
T = dict(vote={}, control=dict(share=0), a_clause=dict(own=0), b_late=dict(late=0), c_quarter=dict(share=.25), d_nokick=dict(kick=0), e_ten=dict(tm=10)); q = lambda k, s: float(re.search(r'\b%s=([-+.\de]+)' % k, s)[1])
def go(x, b=E + '/gal'): return subprocess.run(['nice', '-n', '2', b] + x, capture_output=True, text=True).stdout.strip().split('\n')[-1]
def args(tag, f, m, i, n=None): return ['mb=' + m, 'n=%d' % (n or NS[m])] + SET[f].split() + H[i].split() + ['%s=%g' % kv for kv in {**LAW, **T[tag]}.items()]
def runs(tag): fn = E + '/gal_%s.txt' % tag; return {tuple(s.split('|')[1:4]): s for s in open(fn)} if os.path.exists(fn) else {}
def masses(tag): return ('1e10', '1e11') + (('3e11', '1e9') if tag == 'vote' else ())
if sys.argv[1] == 'run':
    tag, n = sys.argv[2], int(sys.argv[3]); fs = sys.argv[4].split(',') if len(sys.argv) > 4 else list(SET); have = runs(tag); J = [(f, m, i) for i in HI for m in masses(tag) for f in fs if (f, m, str(i)) not in have]
    with ThreadPool(n) as p, open(E + '/gal_%s.txt' % tag, 'a') as g:
        for (f, m, i), o in p.imap_unordered(lambda j: (j, go(args(tag, *j))), J): g.write('|'.join([tag, f, m, str(i), o or 'STOP']) + '\n'); g.flush()
if sys.argv[1] == 'check':
    B = 'test=6 cm=1e12 rb=200 tend=8 n=3000 eps=2 ad=.03 j=.9 k=500 q=.15 wb=900 loose=0 share=.5 own=2 help=1'.split(); A = 'mb=1e10 n=1500 a0=9.3603e-11 k=500 q=.15 wb=900 rat=20 aa=1 tg=3 tau=1.5 loose=0 share=.5 tm=7 kick=1 own=2'.split()
    J = [(A + ['late=0'], E + '/gal'), (A, D + '/hop3/gal_own'), (B + ['a0=9.3603e-11'], E + '/gal'), (B + ['a0=1.1312e-10'], E + '/gal'), (A + ['late=1', 'help=1', 'nojoin=1'], E + '/gal')]
    with ThreadPool(5) as p: a, o, b1, b2, no = p.starmap(go, J)
    cut = lambda s: re.sub(r' came=\d+', '', s); L = ['%s (1) new rules off: HOP3\'s program comes back, every printed digit' % ('PASS' if cut(a) == o and 'RUN' in o else 'FAULT')]
    for nm, s in (('canonical', b1), ('alt', b2)): st, le = float(re.search(r'stray (\S+)', s)[1]), float(re.search(r'over paid (\S+)', s)[1]); L.append('%s (2) lone ball of two halos, %s: energy with purses and prices strays %.5f (0.01), least purse over all paid %.1e, went over %s times' % ('PASS' if abs(st) <= .01 and le >= -1e-9 else 'FAULT', nm, st, le, re.search(r'joins (\d+)', s)[1]))
    L.append('%s SABOTAGE, nobody may go over (1,500 shells): on the law %d, worst %.3f' % ('PASS' if q('OK', no) == 0 else 'FAULT', q('OK', no), q('worst', no))); L.append('OWH2; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); print('\n'.join(L)); open(HE + '/owh2_check.out', 'w').write('\n'.join(L) + '\n')
if sys.argv[1] == 'grade':
    L = ['OWH2: two equal halos that fall together, the pair pays. Worst miss in dex at kpc, history by history; line 0.10; a mass holds with 7 of 8']; ck = open(HE + '/owh2_check.out').read()
    for f in SET:
        W = {}
        for tag in T:
            R = runs(tag); hold = {}
            for m in ('1e9', '1e10', '1e11', '3e11') if tag == 'vote' else ('1e10', '1e11'):
                S = {i: R[f, m, str(i)] for i in sorted(HI) if (f, m, str(i)) in R}
                if not S: continue
                k = sum('RUN' in s and q('OK', s) == 1 for s in S.values()); hold[m] = (k, len(S)); L.append('%-9s %-9s %-4s %d of %d on the law  %s' % (f, tag, m, k, len(S), '  '.join('%d: %+.3f at %.0f%s' % (i, q('worst', s), q('at', s), '' if q('OK', s) else ' OFF') if 'RUN' in s else '%d: STOP' % i for i, s in S.items())))
            W[tag] = hold
        full = lambda t, n: len(W[t]) == n and all(b == 8 for a, b in W[t].values()); bad = [m for m, (a, b) in W['vote'].items() if a < 7]; w = 'NO WORD, runs are missing' if not full('vote', 4) or not full('control', 2) else 'NO WORD, a known answer fails' if 'FAULT' in ck or any(a < 7 for a, b in W['control'].values()) else 'THE TWO BECOME ONE' if not bad else 'ALL BUT ONE: %s Msun' % bad[0] if len(bad) == 1 else 'THEY DO NOT: ' + ', '.join(bad)
        fr = [t for t in T if t not in ('vote', 'control') and full(t, 2) and any((W[t][m][0] >= 7) != (W['vote'][m][0] >= 7) for m in W[t])]; L.append('WORD %s: %s%s; one program' % (f, w, ', FRAGILE (%s)' % ', '.join(fr) if fr else ''))
    L.append('OWH2; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); print('\n'.join(L)); open(HE + '/owh2.out', 'w').write('\n'.join(L) + '\n')
