"""TWA1 grader: reads twa1_d1..d8 json, writes twa1.json (or twa1_MUTATE.json) and prints the per-row and lane words.
--mutate: reads d2's MUTATE run (C3's key -> Kretschmann); K1 must FAIL and the lane must read NOT EVALUABLE (exit 1).
Words follow TWA1_CRITERIA.md (origin 457b7aad5d) and DEPARTURES.md (D1-D5). Adopts nothing. Changes no gate word.
kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = '--mutate' in sys.argv
J = lambda n: json.load(open(os.path.join(HERE, f'twa1_{n}.json')))
d1, d3, d4, d5, d6, d7, d8 = J('d1_keys'), J('d3_static'), J('d4_waves'), J('d5_numbers'), J('d6_c5'), J('d7_health'), J('d8_c4')
d2 = J('d2_frw_MUTATE' if MUT else 'd2_frw')
C = ['C1', 'C2', 'C3', 'C4', 'C5']
ctrl = dict(K0=d3['K0'], K1=d2['K1'], KN=d1['KN'])
rows = {c: {} for c in C}
for c in C:
    k1c = d2['K1_per_candidate'][c]
    rows[c]['controls'] = 'PASS' if (ctrl['K0'] and k1c and ctrl['KN']) else 'FAIL'
    g0i = 'HOLDS' if d3['G0a_i'] else 'FAILS'
    g0ii = d5['G0a_ii'][c]['word']
    rows[c]['G0a'] = 'PASSES' if (g0i == 'HOLDS' and g0ii == 'PASSES') else 'FAILS'
    rows[c]['G0a_detail'] = dict(static=g0i, radiation=g0ii, K_rad=d5['G0a_ii'][c]['K_rad'],
                                 key='physical tide (remap)' if c in ('C1', 'C2', 'C3') else 'Newtonian tide')
# G4
for c in ('C1', 'C2'):
    rows[c]['G4'] = 'FAILS LOCALLY' if (d4['C2_has_d0d0h'] and d4['C1_linear_in_wave']) else 'PASSES'
for c in ('C3', 'C5'):
    rows[c]['G4'] = d5['G4_word'][c]
rows['C4']['G4'] = 'NOT GRADED'
# G5
for c in ('C1', 'C2'):
    rows[c]['G5'] = 'SLIP IN THE SHELL' if d4['C1C2_key_depends_on_Psi'] else 'PHI = PSI HOLDS'
for c in ('C3', 'C5'):
    rows[c]['G5'] = 'PHI = PSI HOLDS' if d4['C3C5_no_Psi_at_OGM'] else 'SLIP IN THE SHELL'
rows['C4']['G5'] = 'NOT GRADED'
# G8
g8 = {
    'C1': dict(a='OSTROGRADSKY GHOST' if d4['ostrogradsky_residues_opposite'] else 'NO EXTRA DOF',
               b='GHOST' if d4['ostrogradsky_residues_opposite'] else 'NO GHOST', c='UNBOUNDED', d=d7['G8d_C1C3']),
    'C3': dict(a='NO EXTRA DOF' if d4['C3_no_time_derivative'] else 'OSTROGRADSKY GHOST', b='NO GHOST',
               c='UNBOUNDED' if d7['lemma']['sign_change'] else 'STABLE', d=d7['G8d_C1C3']),
    'C4': dict(a=d8['G8a'], b=d8['G8b'], c=d8['G8c'], d=d8['G8d']),
    'C5': dict(a=d6['G8a'], b=d6['G8b'], c=d6['G8c'], d=d7['G8d_C4C5']),
}
g8['C2'] = dict(g8['C1'])
PASSW = {'a': 'NO EXTRA DOF', 'b': 'NO GHOST', 'c': 'STABLE', 'd': 'ELLIPTIC'}     # D1: only STABLE passes G8c
for c in C:
    rows[c]['G8_sub'] = g8[c]
    rows[c]['G8'] = 'PASSES' if all(g8[c][s] == PASSW[s] for s in 'abcd') else 'FAILS'
    rows[c]['G8_failing_sub'] = [s for s in 'abcd' if g8[c][s] != PASSW[s]]
# G9, G14
for c in ('C1', 'C2', 'C3'):
    rows[c]['G9'] = 'PASSES (CARRIED)' if d5['G9_S_zero_at_planets'] else 'NEW TERM'
    rows[c]['G14'] = 'UNCHANGED' if d2['K1_per_candidate'][c] else 'CHANGED'
rows['C5']['G9'] = d6['G9'] if d5['G9_S_zero_at_planets'] else 'NEW TERM'
rows['C5']['G14'] = 'CARRIED' if d2['K1_per_candidate']['C5'] else 'CHANGED'
rows['C4']['G9'] = 'NOT GRADED'; rows['C4']['G14'] = 'NOT GRADED'
GOOD = {'G0a': ('PASSES',), 'G4': ('PASSES',), 'G5': ('PHI = PSI HOLDS',), 'G8': ('PASSES',),
        'G9': ('PASSES (CARRIED)',), 'G14': ('UNCHANGED', 'CARRIED')}
for c in C:
    rows[c]['failing'] = [r for r in GOOD if rows[c][r] not in GOOD[r] and rows[c][r] != 'NOT GRADED']
    rows[c]['not_graded'] = [r for r in GOOD if rows[c][r] == 'NOT GRADED']
    rows[c]['word'] = 'PASSES EVERY ROW' if not rows[c]['failing'] and not rows[c]['not_graded'] else 'ROWS FAIL'
# lane
if not (ctrl['K0'] and ctrl['K1'] and ctrl['KN']):
    lane = 'NOT EVALUABLE'; best = []
else:
    ok = [c for c in C if rows[c]['controls'] == 'PASS' and rows[c]['G0a'] == 'PASSES']
    full = [c for c in ok if rows[c]['word'] == 'PASSES EVERY ROW']
    if full:
        lane = 'ACTION FOUND'; best = full
    elif ok:
        lane = 'ACTION FOUND, ROWS FAIL'
        nmin = min(len(rows[c]['failing']) for c in ok); best = [c for c in ok if len(rows[c]['failing']) == nmin]
    else:
        lane = 'NO ACTION IN THE CLASSES TRIED'; best = []
shared = all('c' in rows[c]['G8_failing_sub'] for c in C)
res = dict(mutate=MUT, controls=ctrl, rows=rows, lane=lane, best=best,
           best_failing={c: rows[c]['failing'] for c in best},
           shared_G8_reason=('every candidate reads G8c UNBOUNDED from the S\'\' lemma: a screen that multiplies the law\'s '
                             'source through a second-derivative key leaves S\'\' terms of both signs in every shell') if shared else None,
           lemma=d7['lemma'], footings=['canonical', 'alt'])
json.dump(res, open(os.path.join(HERE, 'twa1_MUTATE.json' if MUT else 'twa1.json'), 'w'), indent=1)
print('controls', ctrl)
for c in C:
    r = rows[c]
    print(f"{c}: G0a {r['G0a']} ({r['G0a_detail']['static']}/{r['G0a_detail']['radiation']}) | G4 {r['G4']} | G5 {r['G5']} | "
          f"G8 {r['G8']} {r['G8_sub']} | G9 {r['G9']} | G14 {r['G14']} -> {r['word']} {r['failing']}")
print('LANE:', lane, '| best:', best, {c: rows[c]['failing'] for c in best})
if res['shared_G8_reason']:
    print('shared G8 reason:', res['shared_G8_reason'])
sys.exit(1 if lane == 'NOT EVALUABLE' else 0)
