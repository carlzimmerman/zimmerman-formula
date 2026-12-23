"""CLR1_closing_rule: turns the lanes' words into the page's words, exactly as FROZEN_CRITERIA.md section 3 and 4, AMENDMENT_A2.md and AMENDMENT_A3.md say.
  python3 clr1_rule.py test            every combination of words, before any lane reports
  python3 clr1_rule.py test MUTATE     wrong twin (NOT IN read as SHUT, a later test allowed to shut): must be caught, exit 1
  python3 clr1_rule.py close words.json   the page's words
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, json, itertools
MUT = 'MUTATE' in sys.argv
NI = 'NOT IN'
W = {
 'KTP1': ['FLOOR STANDS', 'FLOOR LOWERED', 'FLOOR GONE', 'UNSAFE', 'NOT EVALUABLE', NI],
 'OPR6': ['HEAVY GALAXIES SHUT IT', 'STRAINED', 'GAP LEFT', 'GAP LEFT [NO TEST THERE]', 'CANNOT TELL', 'NO POWER', NI],
 'OPR7': ['FAILS AT A GATE', 'FAILS AT G5 TO G8', 'SURVIVES EVERY GATE TRIED', 'NOT EVALUABLE', NI],   # G5 to G8 use the short halo, amendment A3
 'OPR8': ['RULED OUT TO 10', 'LEAVES SOME OF WHAT SURVIVES', 'LEAVES NONE OF WHAT SURVIVES', NI],
 'OPR7A1': ['FAILS AT A GATE', 'SURVIVES EVERY GATE TRIED', 'NOT EVALUABLE', NI],      # later history, amendment A2
 'CLF5': ['NOTHING LEFT', 'ONLY STRAINED LEFT', 'WINDOW', 'NOT EVALUABLE', NI],          # bound later, result on disk, unread
 'KWH1': ['OPEN AGAIN', 'OPEN AGAIN [ROTATION CURVES AGAINST]', 'ONLY STRAINED', 'STAYS SHUT', 'NOT EVALUABLE', NI],   # whole halo, amendment A3
 'OFC1': ['SHUT', 'WINDOW', 'CANNOT TELL', NI],
 'DOR1': ['NO DOOR REOPENS', 'A ROAD WITH AN EQUATION REOPENS', 'OTHER DOORS REOPEN', 'NOT COMPLETE', NI]}
WB = {
 'APF1': ['FORECAST REPEATS', 'FORECAST BREAKS', 'NOT DECIDED', NI],
 'LDR3': ['ONE CURVE OF THE LAW', "ORDINARY HALOS' LINE", 'NEITHER', 'CANNOT TELL', NI],
 'WFI4': ['THE LAW ON STARS', 'ORDINARY HALOS AGAIN', 'NEITHER', 'CANNOT TELL', NI]}
WC = {'SUP2': ['CLOSED AGAINST WHOLE-FIELD LAWS', 'CLOSED FOR A SHORTFALL', 'OPEN', NI],
      'RDS1': ['RULED OUT BY THE DISCS', 'STRAINED', 'SEEN', 'NO POWER', 'NOT DECIDED', NI]}

def pick(d, k, words):
    w = d[k]
    if w not in words: raise SystemExit('unknown word for %s: %r' % (k, w))
    return w
def a1(d, clf5=True):
    k, o = pick(d, 'KTP1', W['KTP1']), pick(d, 'OPR6', W['OPR6']); c = pick(d, 'CLF5', W['CLF5']) if clf5 else NI
    if MUT and NI in (k, o): return 'SHUT'
    shut = k == 'FLOOR STANDS' and (o == 'HEAVY GALAXIES SHUT IT' or c == 'NOTHING LEFT')
    window = o == 'GAP LEFT' or k in ('FLOOR LOWERED', 'FLOOR GONE') or c == 'WINDOW'
    if shut and window: return 'CANNOT TELL'
    if window: return 'WINDOW'
    if shut: return 'SHUT' if o != NI else NI          # OPR6 could still say GAP LEFT
    return NI if NI in (k, o) else 'CANNOT TELL'
def a2(d):
    s, f, h, k = pick(d, 'OPR7', W['OPR7']), pick(d, 'OPR8', W['OPR8']), pick(d, 'OPR7A1', W['OPR7A1']), pick(d, 'KWH1', W['KWH1'])
    if MUT and (h == 'FAILS AT A GATE' or k == 'STAYS SHUT'): return 'SHUT'
    if f == 'RULED OUT TO 10': return 'SHUT'
    softened = s == 'FAILS AT G5 TO G8' and k in ('OPEN AGAIN', 'OPEN AGAIN [ROTATION CURVES AGAINST]', 'ONLY STRAINED')
    if s in ('FAILS AT A GATE', 'FAILS AT G5 TO G8') and h != 'SURVIVES EVERY GATE TRIED' and not softened: return 'SHUT'
    if MUT and NI in (s, f): return 'SHUT'
    if NI in (s, f): return NI
    lives = 'SURVIVES EVERY GATE TRIED' in (s, h) or (s == 'FAILS AT G5 TO G8' and k == 'OPEN AGAIN')
    return 'WINDOW' if lives and f == 'LEAVES SOME OF WHAT SURVIVES' else 'CANNOT TELL'
def wordA(d, later=False):
    p1, p2, p3 = a1(d), a2(d), pick(d, 'OFC1', W['OFC1'])
    if later and d.get('OFC2') == 'SHUT': p1 = 'SHUT'          # second line of the page only (amendment A2, 4)
    if later and d.get('CXC1') == 'SHUT': p3 = 'SHUT'          # second line of the page only (amendment A3, 2)
    if MUT and p3 == NI: p3 = 'SHUT'
    gal = 'SHUT' if p1 == p2 == 'SHUT' else 'WINDOW' if 'WINDOW' in (p1, p2) else NI if NI in (p1, p2) else 'CANNOT TELL'
    if p3 == 'SHUT' or gal == 'SHUT': w = 'NO EQUATION'
    elif gal == 'WINDOW' and p3 != NI: w = 'ONE WINDOW LEFT'
    elif NI in (p3, gal): w = NI            # word A cannot be given yet: the missing lane could still change it
    else: w = 'CANNOT TELL'
    return w, dict(A1=p1, A2=p2, A3=p3, galaxies_alone=gal)
def wordB(d):
    b1 = {'FORECAST REPEATS': 'LAW', 'FORECAST BREAKS': 'NOT THE LAW'}.get(pick(d, 'APF1', WB['APF1']))
    l = {'ONE CURVE OF THE LAW': 'LAW', "ORDINARY HALOS' LINE": 'HALOS'}.get(pick(d, 'LDR3', WB['LDR3']))
    w = {'THE LAW ON STARS': 'LAW', 'ORDINARY HALOS AGAIN': 'HALOS'}.get(pick(d, 'WFI4', WB['WFI4']))
    b2, fr = (l, '') if l == w else (None, '') if l and w else (l or w, ' [FRAGILE]')
    if b1 == 'NOT THE LAW': return 'FAILS IN DISCS', b1, b2
    if b1 == 'LAW' and b2 == 'LAW': return 'HOLDS IN BOTH' + fr, b1, b2
    if b1 == 'LAW' and b2 == 'HALOS': return 'HOLDS IN DISCS ONLY' + fr, b1, b2
    if b1 or b2: return 'HALF DECIDED (%s)' % ('discs: ' + b1 if b1 else 'red and heavy: ' + b2 + fr), b1, b2
    return 'CANNOT TELL', b1, b2
def wordC(d):
    s, r = pick(d, 'SUP2', WC['SUP2']), pick(d, 'RDS1', WC['RDS1'])
    if s == 'CLOSED AGAINST WHOLE-FIELD LAWS' or r == 'RULED OUT BY THE DISCS': return 'STATIC FIELD OUT'
    if s == 'CLOSED FOR A SHORTFALL': return 'SHORTFALL SEEN'
    if r == 'STRAINED' and s == 'OPEN': return 'STRAINED'
    return 'NOT DECIDED'
def closing(d, later=False):
    A, parts = wordA(d, later); e = pick(d, 'DOR1', W['DOR1'])
    if A == NI or (A == 'NO EQUATION' and e == NI and not MUT): return 'NOT FINISHED', A, parts
    if A == 'NO EQUATION': return ('CLOSED BUT FOR ONE DOOR' if e == 'A ROAD WITH AN EQUATION REOPENS'
                                   else 'CLOSED: A LAW WITHOUT AN EQUATION FOR ITS HALOS'), A, parts
    if A == 'ONE WINDOW LEFT': return 'NOT CLOSED, ONE NAMED WINDOW', A, parts
    return 'CLOSED AS FAR AS THE DATA GO', A, parts

A1REP = [('FLOOR STANDS', 'HEAVY GALAXIES SHUT IT', NI), ('FLOOR GONE', 'CANNOT TELL', NI), ('FLOOR STANDS', 'CANNOT TELL', NI), (NI, NI, NI)]
def check(d, OLD, tally, old):
    bad = 0; w, A, parts = closing(d); tally[w] = tally.get(w, 0) + 1
    if w == 'CLOSED AS FAR AS THE DATA GO' and NI in (parts['A1'], parts['A2'], parts['A3']): bad += 1
    if A == 'NO EQUATION' and parts['A3'] != 'SHUT' and not (parts['A1'] == parts['A2'] == 'SHUT'): bad += 1
    # a word that hangs on a lane that is NOT IN must be NOT FINISHED, unless every word of that lane gives the same A
    for k in ('KTP1', 'OPR6', 'OPR7', 'OPR8', 'OFC1'):
        if d[k] == NI and w.startswith('CLOSED'):
            if len({wordA(dict(d, **{k: v}))[0] for v in W[k] if v != NI}) > 1: bad += 1
    # one more SHUT may never open anything
    for k, v in (('OFC1', 'SHUT'), ('OPR7', 'FAILS AT A GATE'), ('OPR8', 'RULED OUT TO 10')):
        if A == 'NO EQUATION' and wordA(dict(d, **{k: v}))[0] != 'NO EQUATION': bad += 1
    # amendments A2 and A3: a later test may never shut; with the new lanes out, nothing changes; a window never closes
    if parts['A2'] == 'SHUT' and d['OPR7A1'] != NI and a2(dict(d, OPR7A1=NI)) != 'SHUT': bad += 1
    if parts['A2'] == 'SHUT' and d['KWH1'] != NI and a2(dict(d, KWH1=NI)) != 'SHUT': bad += 1
    if parts['A2'] == 'WINDOW' and d['OPR8'] != 'LEAVES SOME OF WHAT SURVIVES': bad += 1
    if parts['A1'] == 'SHUT' and d['CLF5'] == 'WINDOW': bad += 1
    if parts['A1'] == 'SHUT' and d['KTP1'] != 'FLOOR STANDS': bad += 1
    # second line: CXC1 or OFC2 may shut there, never on the first line, and may open nothing on either
    for k in ('CXC1', 'OFC2'):
        if closing(dict(d, **{k: 'SHUT'}))[0] != w: bad += 1
        if A == 'NO EQUATION' and closing(dict(d, **{k: 'SHUT'}), later=True)[1] != 'NO EQUATION': bad += 1
    if wordA(dict(d, CXC1='SHUT'), later=True)[0] != 'NO EQUATION': bad += 1
    if OLD and d['KWH1'] == NI:
        o = dict(d, OPR7='FAILS AT A GATE') if d['OPR7'] == 'FAILS AT G5 TO G8' else d
        old[0] += 1
        if closing(d)[0] != OLD.closing(o)[0]: bad += 1; old[1] += 1
    return bad
def test():
    bad = 0; tally = {}; keys = list(W); old = [0, 0]; OLD = None
    if len(sys.argv) > 2 and sys.argv[2].endswith('.py'):
        import importlib.util as u; sp = u.spec_from_file_location('old', sys.argv[2]); OLD = u.module_from_spec(sp); sp.loader.exec_module(OLD)
    part = [a for a in sys.argv if a.startswith('part=')]; part = part[0][5:] if part else 'all'
    if part in ('all', '1'):
        for combo in itertools.product(*[[NI] if k == 'KWH1' else v for k, v in W.items()]): bad += check(dict(zip(keys, combo)), OLD, tally, old)
    if part in ('all', '2'):
        rest = ['OPR7', 'OPR8', 'OPR7A1', 'KWH1', 'OFC1', 'DOR1']
        for r in A1REP:
            for combo in itertools.product(*[W[k] for k in rest]):
                bad += check(dict(zip(rest, combo), KTP1=r[0], OPR6=r[1], CLF5=r[2]), OLD, tally, old)
    if OLD: print('compared with the program of amendment A2, KWH1 NOT IN: %d combinations, %d differ' % tuple(old))
    nb = sum(1 for c in itertools.product(*WB.values()) if wordB(dict(zip(WB, c)))[0])
    nc = sum(1 for c in itertools.product(*WC.values()) if wordC(dict(zip(WC, c))))
    print('A and closing word: %d combinations, each exactly one word' % sum(tally.values()))
    for w, n in sorted(tally.items(), key=lambda t: -t[1]): print('  %6d  %s' % (n, w))
    print('B: %d combinations, C: %d, each exactly one word' % (nb, nc)); print('faults:', bad)
    return 1 if bad else 0

if __name__ == '__main__':
    if sys.argv[1] == 'test': sys.exit(test())
    D = json.load(open(sys.argv[2]))
    for foot in ('canonical', 'alt'):
        d = D[foot]; w, A, parts = closing(d)
        print('== %s: %s' % (foot, w)); print('   A %s  %s' % (A, parts)); print('   B %s' % wordB(d)[0]); print('   C %s' % wordC(d))
        print('   D %s   E %s' % (d['VAC1'], d['DOR1']))
        print('   A1 without CLF5: %s   A2 without KWH1: %s' % (a1(d, clf5=False), a2(dict(d, KWH1=NI))))
        w2, A_2, p2 = closing(d, later=True); print('   if the later tests were allowed to vote (Carl\'s decision): %s   A %s  %s' % (w2, A_2, p2))
