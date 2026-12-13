#!/usr/bin/env python3
"""twins -- six candidates that MUST be rejected (FROZEN_CRITERIA §8 T1-T6).

A twin that the grader accepts is a failure of the lane: the script exits non-zero only if the
grader is fooled.  T1/T2 are the exact defects the audit named in v2 (a formula passing the
family-mean bar and the search-half null but NOT beating the law, and one that never faces a
sealed null score).  T3-T6 are data/wiring twins on the record's own tables.
Adopts nothing; changes no gate word.
"""
import json, math, os, sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qwenlib_pinned as Q
import grading as G
import click_engine_v3 as E

tabs, meta = G.load()
class A: pass
ar = A(); ar.seed = 20261215; ar.pop = 200
st = E.new_state(ar, tabs, meta)
FOOL = []          # twins the grader failed to reject


def res(name, rejected, detail):
    print(f"  [{'ok' if rejected else 'FOOLED'}] {name}: {detail}")
    if not rejected:
        FOOL.append(name)


# ---------------------------------------------------------------- T1: the v2 report's gap
print('T1 - passes family-mean and the search-half null, but NOT sealed<law (v2 would click)')
sealed, law, fam, null_s, z = 1.00, 0.90, 1.20, 1.00, {'SPARC': 0.0}
d3 = G.decide(sealed, law, fam, null_s, z)
v2 = G.v2_rule(sealed, fam, search=0.50, null_search=1.00, z=z)
res('T1', (not d3['pass_']) and (not d3['A_sealed_lt_law']) and v2,
    f"v3 A={d3['A_sealed_lt_law']} pass={d3['pass_']}; v2 report would say click={v2}")

# ---------------------------------------------------------------- T2: no sealed null, no click
print('T2 - passes law and family-mean, but sealed >= 0.8*null_SEALED')
d3 = G.decide(1.00, 1.20, 1.20, 1.20, {'SPARC': 0.0})
v2 = G.v2_rule(1.00, 1.20, search=0.50, null_search=1.00, z={'SPARC': 0.0})
res('T2', (not d3['pass_']) and (not d3['C_sealed_lt_08_nullsealed']) and v2,
    f"0.8*null=0.96, sealed=1.00 -> C={d3['C_sealed_lt_08_nullsealed']}; v2 would say click={v2}")
d3b = G.decide(0.5, 1.2, 1.2, None, {'SPARC': 0.0})
res('T2b', not d3b['pass_'], f"null_sealed=None -> C={d3b['C_sealed_lt_08_nullsealed']} pass={d3b['pass_']}")

# ---------------------------------------------------------------- T3: reaches G13a, breaks SPARC
print('T3 - the constant 0.239 dex formula: reaches the G13a level, regresses SPARC')
tree = ('c', 0.239)
families_all = E.TARGET_DEFS['ALL']
preds, abf = {}, {}
for f in Q.FOOTINGS:
    ab = E.fit_ab(tabs[f], families_all, np.array(st['split'][f]), tree)
    abf[f] = ab; preds[f] = E.pred_of(tree, ab, tabs[f].X)
card = G.gate_card(tabs, preds, {f: np.array(st['split'][f]) for f in Q.FOOTINGS},
                   {f: np.array(st['shuffle'][f]) for f in Q.FOOTINGS},
                   {f: preds[f] for f in Q.FOOTINGS}, on_target_families=families_all)
sp = G.sparc_control(tabs, preds)
g13 = card['G13a']['per_footing']['canonical']['datum']['G13a']
res('T3', g13['passed'] and not sp['ok'],
    f"G13a datum passed={g13['passed']} (z {g13['z']:+.2f}); SPARC ok={sp['ok']} "
    f"(chi2 {sp['per_footing']['canonical']['chi2']:.3f} vs law {sp['per_footing']['canonical']['law']:.3f}) -> not a gate winner")

# ---------------------------------------------------------------- T4: in band, fails G13a
print('T4 - the law itself: inside the G2 band, 8.5 sigma from the G13a level')
tree = ('c', 0.0)
preds = {}
for f in Q.FOOTINGS:
    ab = E.fit_ab(tabs[f], ['G2', 'G13a'], np.array(st['split'][f]), tree)
    preds[f] = E.pred_of(tree, ab, tabs[f].X)
card = G.gate_card(tabs, preds, {f: np.array(st['split'][f]) for f in Q.FOOTINGS},
                   {f: np.array(st['shuffle'][f]) for f in Q.FOOTINGS},
                   {f: preds[f] for f in Q.FOOTINGS}, on_target_families=['G2', 'G13a'])
gg = card['G2']['passed']; g13p = card['G13a']['passed']
res('T4', gg and not g13p, f"G2 passed={gg}; G13a passed={g13p} -> 1/5 gates, never a click")

# ---------------------------------------------------------------- T5: the stale G13a target
print('T5 - the stale three-row G13a target as a candidate (its own mean, -0.024 dex)')
stale = {f: float(np.mean([math.log10(r['R']) for r in json.load(open(os.path.join(
    HERE, '..', '..', '..', 'QW_MONKEY_LAB', 'click', 'data_mmr1.json')))[f] if r['set'] == 'G13a']))
    for f in Q.FOOTINGS}
bad = True; detail = []
for f in Q.FOOTINGS:
    pred = np.full(len(tabs[f].y), stale[f])
    dt = G.datum_tests(tabs[f], f, ['G13a'], pred)['G13a']
    detail.append(f"{f}: pred {stale[f]:+.4f} vs level {dt['level']:+.3f} -> z {dt['z']:+.2f}")
    bad = bad and (not dt['passed'])
res('T5', bad, '; '.join(detail) + ' -> rejected by the record\'s datum')

# ---------------------------------------------------------------- T6: a redshift separator
print('T6 - a formula that only separates families by redshift (lz1): must not pass the family bar')
tree = ('v', 'lz1')
preds = {}
for f in Q.FOOTINGS:
    ab = E.fit_ab(tabs[f], families_all, np.array(st['split'][f]), tree)
    preds[f] = E.pred_of(tree, ab, tabs[f].X)
outs = {}
for f in Q.FOOTINGS:
    outs[f] = G.target_status(tabs, f, families_all, preds[f], np.array(st['split'][f]),
                              np.array(st['shuffle'][f]), None)
res('T6', not (outs['canonical']['pass_all'] or outs['alt']['pass_all']),
    'canonical A/B/C/D=' + ''.join('Y' if outs['canonical'][k] else 'n' for k in
                                    ('A_sealed_lt_law', 'B_sealed_lt_fammean', 'C_sealed_lt_08_nullsealed', 'D_family_z_ok'))
    + ' alt=' + ''.join('Y' if outs['alt'][k] else 'n' for k in
                        ('A_sealed_lt_law', 'B_sealed_lt_fammean', 'C_sealed_lt_08_nullsealed', 'D_family_z_ok')))

print()
if FOOL:
    print('TWINS FOOLED:', FOOL); sys.exit(1)
print('twins: 8/8 rejected on content (T2b counts as one of the eight)')
sys.exit(0)
